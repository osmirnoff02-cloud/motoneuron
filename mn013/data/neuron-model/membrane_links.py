"""[codex] 2026-12-10. N04.3.2, optional common-host implementation of Claude B2/B2b/B5.
Concentrations in the host are uM, conductance in nS, voltage in mV, time in s.
Ligands are imposed openings. HCO3 is an explicit external charge reservoir.
"""
import math
import numpy as np

CONVERSION = 1e9 / 96485.33212
D_WATER = np.array([1330., 1960., 2030.])  # Na, K, Cl in um2/s
CHARGE = np.array([1., 1., -1.])


def ghk(z, voltage, inside, outside, rt):
    # Common Faraday factor cancels against reference slope. Stable at zero.
    u = z * voltage / rt
    if abs(u) < 1e-7:
        return z * (inside - outside + .5 * u * (inside + outside))
    if u < 0.:
        return z * u * (inside * math.exp(u) - outside) / math.expm1(u)
    return z * u * (inside - outside * math.exp(-u)) / -math.expm1(-u)


def slope(fn, voltage):
    h = 1e-4
    return (fn(voltage + h) - fn(voltage - h)) / (2. * h)


def reference_slopes(rt):
    def anion(ratio):
        return slope(lambda v: ghk(-1, v, 10., 130., rt)
                     + ratio * ghk(-1, v, 16.4, 26., rt), -70.)
    nmda = slope(lambda v: ghk(1, v, 10., 145., rt) + ghk(1, v, 140., 3., rt)
                 + 1.847 * ghk(2, v, .0001, 2., rt), -60.)
    return np.array([anion(.18), anion(.11), nmda])


def cotransport(na, k, cl, rt, capacity):
    ena = rt * math.log(na[1] / na[0])
    ek = rt * math.log(k[1] / k[0])
    ecl = rt * math.log(cl[0] / cl[1])
    drive = np.array([ecl - ek, .5 * (ena + ek) - ecl])
    return capacity * drive / (np.abs(drive) + 40.)


def take_options(kw):
    return {k: kw.pop(k) for k in ('cav12_factors', 'ghk_receptors', 'glycine_schedule',
                                   'cotransport_capacity_uM_s', 'soma_kcc2_fraction_schedule',
                                   'axial_nernst_planck', 'injected_current_carrier') if k in kw}


class Membrane:
    def __init__(self, params, sg, v, iv, base, cl, geometry, branched):
        self.record = {}
        self.cav = 1.
        self.ghk = params.get('ghk_receptors', False)
        self.axial = params.get('axial_nernst_planck', False)
        if type(self.ghk) is not bool or type(self.axial) is not bool:
            raise ValueError('ghk_receptors and axial_nernst_planck must be booleans')
        self.capacity = params.get('cotransport_capacity_uM_s')
        self.kcc2_schedule = None
        if params.get('soma_kcc2_fraction_schedule') is not None:
            schedule = np.array(params['soma_kcc2_fraction_schedule'], float)
            if (self.capacity is None or schedule.shape != (len(sg), 3)
                    or not np.array_equal(schedule[:, :2], sg[:, :2])
                    or not np.isfinite(schedule).all()
                    or np.any((schedule[:, 2] < 0.) | (schedule[:, 2] > 1.))):
                raise ValueError('Somatic KCC2 requires capacities and aligned [start_s, end_s, fraction in 0..1]')
            self.kcc2_schedule = schedule
        self.gly = params.get('glycine_schedule')
        self.ledgers = []
        self.electrode = params.get('injected_current_carrier')
        if self.electrode is not None:
            if self.electrode != 'K' or not iv[0]:
                raise ValueError("Only 'K' with active Na/K is supported for the electrode")
            self.record['injected_current_carrier'] = self.electrode
            self.electrode_scale = CONVERSION / np.array([geometry.soma_volume_um3, geometry.process_volume_um3])
            self.ledgers.extend(['soma_electrode_K_in_uM', 'process_electrode_K_in_uM'])
        if params.get('cav12_factors') is not None:
            f = np.array(params['cav12_factors'], float)
            if f.shape != (3,) or not np.isfinite(f).all() or np.any(f < 0.) or v is None:
                raise ValueError('Expected finite nonnegative CaV1.2 [N, a*gamma, Po] and RNA/calcium')
            self.cav = float(np.prod(f))
            if not np.isfinite(self.cav):
                raise ValueError('CaV1.2 product overflow')
            self.record['cav12_N_aGamma_Po'] = f.tolist()
        if self.gly is not None:
            a = np.array(self.gly, float)
            if (not self.ghk or a.shape != (len(sg), 3) or not np.isfinite(a).all()
                    or not np.array_equal(a[:, :2], sg[:, :2]) or np.any(a[:, 2] < 0.)):
                raise ValueError('GlyR requires GHK and aligned [start_s, end_s, open_nS]')
            self.gly = a
        if not (self.ghk or self.axial or self.capacity is not None):
            return
        if cl is None or v is None or not iv[0]:
            raise ValueError('Explicit Cl, active Na/K and RNA/calcium are required')
        self.cl = cl
        self.rt = iv[1]
        self.vol = np.array([geometry.soma_volume_um3, geometry.process_volume_um3])
        if self.ghk:
            self.slopes = reference_slopes(self.rt)
            self.record['ghk'] = dict(HCO3_i_o_mM=[16.4, 26.], anion_ratios=[.18, .11],
                                      nmda_Na_K_Ca=[1., 1., 1.847], slopes=self.slopes.tolist(),
                                      scope='Imposed openings. HCO3 reservoir clamped, no pH or Na correction.')
            self.ledgers.extend(['soma_HCO3_outward_pC', 'process_HCO3_outward_pC'])
        if self.capacity is not None:
            self.capacity = np.array(self.capacity, float)
            if self.capacity.shape != (2, 2) or not np.isfinite(self.capacity).all() or np.any(self.capacity < 0.):
                raise ValueError('Use nonnegative [soma, process] x [KCC2, NKCC1] capacities in uM/s')
            self.record['KCC2_NKCC1_uM_s'] = self.capacity.tolist()
            self.ledgers.extend([j + '_' + name for j in ('soma', 'process')
                                 for name in ('KCC2_out_uM', 'NKCC1_in_uM')])
        if self.axial:
            if branched:
                raise ValueError('Two-compartment Nernst-Planck conflicts with branched axial transport')
            # Match the legacy cable conductance at reference soma composition (B2b).
            # This fixes phi from resistivity, not by fitting an evoked response.
            conc = base[[199, 200, cl]]
            self.phi = (geometry.axial_conductance_nS * CONVERSION * self.rt
                        / (geometry.connection_factor_um * (D_WATER @ conc)))
            self.gd = self.phi * D_WATER * geometry.connection_factor_um
            self.record['axial_NP'] = dict(phi=self.phi, Gd_um3_s=self.gd.tolist())
            self.ledgers.append('axial_Cl_to_soma_uM_um3')

    def currents(self, z, ctx, iv, v, ligand, capacity, row):
        """Return GABA+Gly, NMDA Na/K/Ca, anion Cl and bicarbonate in pA."""
        gc, nc = capacity
        result = np.zeros((2, 6))
        gv = ctx[38]
        for j in range(2):
            b, k = 199 + 20*j, self.cl + 6*j
            vm = z[185 + 7*j]
            frac = gv[j] / (gv[0] + gv[1])
            g = v[13] * gc * ligand[0] / self.slopes[0]
            y = 0. if self.gly is None else self.gly[row, 2] / self.slopes[1]
            block = 1. / (1. + v[19] / 3.57 * math.exp(-.062 * np.clip(vm, -200., 100.)))
            n = v[17] * nc * ligand[1] * block / self.slopes[2]
            icl = (g + y) * ghk(-1, vm, z[k]/1000., z[k+1]/1000., self.rt)
            ih = (.18*g + .11*y) * ghk(-1, vm, 16.4, 26., self.rt)
            ina = n * ghk(1, vm, z[b]/1000., z[b+2]/1000., self.rt)
            ik = n * ghk(1, vm, z[b+1]/1000., z[b+3]/1000., self.rt)
            ca = max(0., ctx[41] + z[0 if j == 0 else 134])
            ica = 1.847 * n * ghk(2, vm, ca/1000., iv[4]/1000., self.rt)
            result[j] = np.array([icl + ih, ina, ik, ica, icl, ih]) * frac
        return result

    def replace_axial(self, z, out, ctx):
        # At this point out already contains BOTH the legacy cable and diffusion.
        # Remove them in their original units, then apply one signed NP flux.
        gv, cap = ctx[38], ctx[37][0]
        diff_v = z[192] - z[185]
        soma = z[[199, 200, self.cl]]
        process = z[[219, 220, self.cl + 6]]
        inward = self.gd * ((process - soma) + CHARGE * .5 * (soma + process) * diff_v/self.rt)
        old_cable = gv[2] * diff_v
        old_diff = (out[211] + out[212]) / CONVERSION - old_cable
        for j, sign in enumerate((1., -1.)):
            b = 199 + 20*j
            out[b:b+2] += (sign * inward[:2] - out[b+12:b+14]) / self.vol[j]
            out[b+12:b+14] = sign * inward[:2]
            c = cap * gv[j] / (gv[0] + gv[1])
            out[185 + 7*j] += sign * 1000. * (((CHARGE @ inward)/CONVERSION - old_cable)/c
                                               - old_diff/(gv[j]/100.))
        return inward[2]

    def electrode_flux(self, out, injection, dx):
        # Electrical input is already in dV. K comes from the pipette, not the bath.
        flux = self.electrode_scale * injection
        out[200] += flux[0]
        out[220] += flux[1]
        dx[:2] = flux

    def finish(self, z, out, iv, currents, axial_cl, dx, row=0, *, sodium=None):
        if self.electrode is not None:
            dx = dx[2:]
            if not len(dx):
                return
        if self.ghk:
            dx[:2] = currents[:, 5]
        if self.axial:
            dx[-1] = axial_cl
        for j in range(2):
            b, k = 199 + 20*j, self.cl + 6*j
            flux = currents[j, 4] * CONVERSION/self.vol[j] if self.ghk else 0.
            if self.capacity is not None:
                kcc, nkcc = cotransport(z[[b, b+2]], z[[b+1, b+3]], z[k:k+2], self.rt, self.capacity[j])
                if j == 0 and self.kcc2_schedule is not None:
                    kcc *= self.kcc2_schedule[row, 2]
                i = 2 * (int(self.ghk) + j)
                if hasattr(sodium,'ion_frame'):
                    from ion_balance import precise_routes
                    fraction=self.kcc2_schedule[row,2] if j==0 and self.kcc2_schedule is not None else 1.
                    kc,nc,flow=precise_routes(sodium,z,out,b,k,self.rt,self.capacity[j],fraction,iv[10],flux,kcc,nkcc)
                    dx[i:i+2]=kc,nc
                    out[k+2]+=max(flow,0.)
                    out[k+3]+=max(-flow,0.)
                    if self.axial:
                        out[k]+=(1. if j==0 else -1.)*axial_cl/self.vol[j]
                    continue
                dx[i:i+2] = kcc, nkcc
                # Electroneutral. Do not charge an extra pump or change channel counters.
                delta = np.array([nkcc, nkcc - kcc])
                if sodium is None:
                    out[b:b+2] += delta
                    out[b+2:b+4] -= delta / iv[10]
                else:
                    sodium.transport(out,b,nkcc,iv[10])
                    out[b+1] += delta[1]
                    out[b+3] -= delta[1] / iv[10]
                flux += 2.*nkcc - kcc
            out[k] += flux
            out[k+1] -= flux / iv[10]
            out[k+2] += max(flux, 0.)
            out[k+3] += max(-flux, 0.)
            if self.axial:
                out[k] += (1. if j == 0 else -1.) * axial_cl / self.vol[j]

    def ledger(self, states, j):
        # Signed cumulative inward flux, per reference volume as in the host.
        if self.electrode is not None:
            states = states[:, 2:]
        na = k = cl = 0.
        if self.capacity is not None:
            i = 2 * (int(self.ghk) + j)
            na = states[:, i+1]
            k = na - states[:, i]
        if self.axial:
            cl = states[:, -1] * (1. if j == 0 else -1.) / self.vol[j]
        return na, k, cl
