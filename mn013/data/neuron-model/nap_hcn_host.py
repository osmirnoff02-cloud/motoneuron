"""[codex] G7 2.6 integration R2, derived from [claude] 2026-12-16, Claude Opus 5.5. N04.3.3 (narrow part): optional NaP and HCN for the common host.

Off unless nap_hcn_parameters is given. No solver, no clock, no pool of its own except two HCN gates.
Units of the host: mV, s, uM, nS, pA, pF. Outward current is positive.

    I_NaP = g_NaP open_NaP m(V) (V - ENa),              m = 1 / (1 + exp(-(V - Vp)/kp)), instantaneous
    I_h   = g_h open_h q [f (V - ENa) + (1 - f)(V - EK)],  q' = (q_inf - q) / tau
            q_inf = 1 / (1 + exp((V - Vh)/(C/2))),  tau = tau_half / cosh((V - Vh)/C)   (Howells et al. 2012 form)

Rest. The resting part of both currents is taken from the passive leak of the same ion, it is not added to it:

    I_Na(added) = [g_NaP open_NaP m + g_h open_h q f - G0Na] (V - ENa),   G0Na = g_NaP m(V0) + g_h q(V0) f
    I_K (added) = [g_h open_h q (1 - f) - G0K] (V - EK),                  G0K  = g_h q(V0) (1 - f)

Both brackets are exactly zero at the construction origin, so the accepted origin of the host is not moved.
A block of the channels (open < 1) leaves G0 unchanged and therefore does shift the rest.

The block writes V, Na_i, K_i, Na_o, K_o and the channel counters b+5 and b+6. The pump pays for the Na through
the existing Na/K owner. It does not write Nav_inward (b+16), which stays the fast Na channel only.

The stored state is the CLOSED fraction 1 - q. The open fraction falls to about 1e-9 at a spike peak, below the
local error of the solver, and the host stops on any negative auxiliary pool.

Every number is a scenario. There is no human motor neuron calibration of NaP or Ih.
"""
from dataclasses import asdict, dataclass, fields
import math

import numpy as np

OPTIONS = ('nap_hcn_parameters', 'nap_open_schedule', 'h_open_schedule')
COLUMNS = ('NaP_HCN_soma_h_closed', 'NaP_HCN_process_h_closed')
SIDES = ('soma', 'process')


@dataclass(frozen=True)
class Parameters:
    g_nap_nS_pF: tuple = (0., 0.)    # [soma, process], per pF of the compartment
    g_h_nS_pF: tuple = (0., 0.)
    nap_half_mV: float = -47.
    nap_slope_mV: float = 5.
    h_half_mV: float = -90.
    h_rate_slope_mV: float = 12.2    # |C| of Howells 2012; q_inf has the width C/2
    h_tau_half_s: float = .3         # tau at Vh, the largest value
    h_na_fraction: float = .37       # Na share of the HCN conductance


def _real(x):
    return isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, (bool, np.bool_)) and math.isfinite(x)


def read_parameters(raw):
    if not isinstance(raw, dict):
        raise ValueError('nap_hcn_parameters must be a mapping')
    if set(raw) - {f.name for f in fields(Parameters)}:
        raise ValueError('Unknown NaP/HCN parameter')
    values = dict(raw)
    for name in ('g_nap_nS_pF', 'g_h_nS_pF'):
        pair = values.get(name, (0., 0.))
        if (not isinstance(pair, (list, tuple, np.ndarray)) or len(pair) != 2
                or not all(_real(x) and x >= 0. for x in pair)):
            raise ValueError(name + ' requires two nonnegative densities [soma, process]')
        values[name] = tuple(float(x) for x in pair)
    p = Parameters(**values)
    for name in ('nap_half_mV', 'nap_slope_mV', 'h_half_mV', 'h_rate_slope_mV', 'h_tau_half_s', 'h_na_fraction'):
        if not _real(getattr(p, name)):
            raise ValueError('Finite number required for ' + name)
    if min(p.nap_slope_mV, p.h_rate_slope_mV, p.h_tau_half_s) <= 0.:
        raise ValueError('Slopes and the HCN time constant must be positive')
    if not 0. <= p.h_na_fraction <= 1.:
        raise ValueError('h_na_fraction lies in [0, 1]')
    return p


def open_schedule(segments, raw, name):
    a = np.asarray(raw, float)
    if (a.shape != (len(segments), 3) or not np.isfinite(a).all()
            or not np.array_equal(a[:, :2], segments[:, :2]) or np.any((a[:, 2] < 0.) | (a[:, 2] > 1.))):
        raise ValueError(name + ' requires matching [start_s, end_s, open fraction in 0..1]')
    return a.copy()


def take_options(kw):
    found = {k: kw.pop(k) for k in OPTIONS if k in kw}
    if found.get('nap_hcn_parameters') is None:
        if any(v is not None for v in found.values()):
            raise ValueError('NaP/HCN schedules require nap_hcn_parameters')
        return None
    return found


def sig(x):
    return 1. / (1. + np.exp(-np.clip(x, -700., 700.)))


class Branch:
    """Built once at the origin. background: rows of ion_homeostasis.prepare
    [V0, ENa0, EK0, gNa nS, gK nS, capacity pF, uM/s per pA, ...]. ion_vector: [1] RT/F mV, [10] outside/inside."""

    def __init__(self, options, segments, background, ion_vector, passive_fraction):
        if background is None or not ion_vector[0] or passive_fraction != 1.:
            raise ValueError('NaP/HCN require active Na/K and a fully passive Na/K background')
        ref = np.asarray(background, float)
        if ref.ndim != 2 or ref.shape[0] != 2 or ref.shape[1] < 7 or not np.isfinite(ref).all():
            raise ValueError('Passive Na/K reference of soma and process required')
        self.p = read_parameters(options['nap_hcn_parameters'])
        self.schedules = {name: open_schedule(segments, options[name], name)
                          for name in OPTIONS[1:] if options.get(name) is not None}
        self.rt, self.outside = float(ion_vector[1]), float(ion_vector[10])
        self.cap, self.fac = ref[:, 5].copy(), ref[:, 6].copy()
        if not (math.isfinite(self.rt) and self.rt > 0 and math.isfinite(self.outside) and self.outside > 0
                and np.all(self.cap > 0.) and np.all(self.fac > 0.) and np.all(ref[:,3:5] >= 0.)):
            raise ValueError('Invalid Na/K reference, conversion or volume ratio')
        self.gp = np.asarray(self.p.g_nap_nS_pF) * self.cap
        self.gh = np.asarray(self.p.g_h_nS_pF) * self.cap
        if not np.isfinite([self.gp, self.gh]).all():
            raise ValueError('Nonfinite channel conductance')
        v0 = ref[:, 0]
        self.columns = COLUMNS
        self.initial = [float(self.closed_inf(v)) for v in v0]
        self.share = np.array([self.conductances(v0[j], self.initial[j], j, 1., 1.) for j in range(2)])
        self.region = None
        for j, side in enumerate(SIDES):
            for k, ion in enumerate(('Na', 'K')):
                if self.share[j, k] > ref[j, 3 + k]:
                    raise ValueError(f'{side}: the resting {ion} conductance of NaP and HCN, {self.share[j, k]:.6g} nS, '
                                     f'exceeds the passive {ion} leak of the host, {ref[j, 3 + k]:.6g} nS')
        self.record = dict(
            scheme='2026-12-18.n0433-r2', parameters={k: list(v) if isinstance(v, tuple) else float(v)
                                             for k, v in asdict(self.p).items()},
            rest='resting Na and K conductance taken from the passive leak of the same ion',
            V0_mV=v0.tolist(), g_nap_nS=self.gp.tolist(), g_h_nS=self.gh.tolist(),
            taken_from_leak_nS=self.share.tolist(), passive_leak_nS=ref[:, 3:5].tolist(),
            stored_state='closed HCN fraction, 1 - q', human_calibrated=False)

    # laws
    def nap_open(self, v):
        return sig((v - self.p.nap_half_mV) / self.p.nap_slope_mV)

    def closed_inf(self, v):
        return sig((v - self.p.h_half_mV) / (self.p.h_rate_slope_mV / 2.))

    def rate(self, v):
        return np.cosh(np.clip((v - self.p.h_half_mV) / self.p.h_rate_slope_mV, -50., 50.)) / self.p.h_tau_half_s

    def conductances(self, v, closed, j, nap, h):
        """Na and K conductance of the block, nS."""
        hcn = self.gh[j] * h * (1. - closed)
        f = self.p.h_na_fraction
        return self.gp[j] * nap * self.nap_open(v) + hcn * f, hcn * (1. - f)

    def opening(self, row):
        return tuple(1. if name not in self.schedules else self.schedules[name][row, 2] for name in OPTIONS[1:])

    # host interface
    def apply(self, z, old, links, row):
        out = old.copy()
        closed = links[self.region]
        nap, h = self.opening(row)
        for j in range(2):
            b, vi = 199 + 20*j, 185 + 7*j
            v = z[vi]
            g_na, g_k = self.conductances(v, closed[j], j, nap, h)
            i_na = (g_na - self.share[j, 0]) * (v - self.rt * np.log(max(z[b+2], 1e-12) / max(z[b], 1e-12)))
            i_k = (g_k - self.share[j, 1]) * (v - self.rt * np.log(max(z[b+3], 1e-12) / max(z[b+1], 1e-12)))
            f_na, f_k = i_na * self.fac[j], i_k * self.fac[j]
            out[vi] -= 1000. * (i_na + i_k) / self.cap[j]
            out[b] -= f_na
            out[b+1] -= f_k
            out[b+2] += f_na / self.outside
            out[b+3] += f_k / self.outside
            out[b+5] += f_na
            out[b+6] += f_k
        return out

    def gates(self, z, links, dx):
        closed, change = links[self.region], dx[self.region]
        for j in range(2):
            v = z[185 + 7*j]
            change[j] = (self.closed_inf(v) - closed[j]) * self.rate(v)

    def observe(self, states, links, rows):
        z, closed = np.atleast_2d(states), np.atleast_2d(links)[:, self.region]
        nap, h = (np.ones(len(z)) if name not in self.schedules else self.schedules[name][rows, 2]
                  for name in OPTIONS[1:])
        info = dict(parameters=self.record, schedules=self.schedules,
                    scope='Imposed open fractions. Currents outward positive. extra = change against the host without the block.')
        for j, side in enumerate(SIDES):
            b, v = 199 + 20*j, z[:, 185 + 7*j]
            d_na = v - self.rt * np.log(z[:, b+2] / z[:, b])
            d_k = v - self.rt * np.log(z[:, b+3] / z[:, b+1])
            g_na, g_k = self.conductances(v, closed[:, j], j, nap, h)
            hcn_na = self.gh[j] * h * (1. - closed[:, j]) * self.p.h_na_fraction
            info.update({side + '_h_gate': 1. - closed[:, j],
                         side + '_I_NaP_pA': self.gp[j] * nap * self.nap_open(v) * d_na,
                         side + '_I_h_Na_pA': hcn_na * d_na,
                         side + '_I_h_K_pA': g_k * d_k,
                         side + '_extra_Na_pA': (g_na - self.share[j, 0]) * d_na,
                         side + '_extra_K_pA': (g_k - self.share[j, 1]) * d_k,
                         side + '_I_h_pA': hcn_na * d_na + g_k * d_k,
                         side + '_extra_current_pA': (g_na - self.share[j, 0]) * d_na + (g_k - self.share[j, 1]) * d_k})
        return info
