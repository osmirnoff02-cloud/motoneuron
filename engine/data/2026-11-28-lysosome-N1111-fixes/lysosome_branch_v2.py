"""[claude] 2026-11-28. N11.1.1, version 2 of the lysosome block after Codex's review (L1-L8).

Status: candidate with an explicit input/output contract for an optional branch of the shared model.  It is NOT
connected to the shared model: Codex connects it after his short acceptance.  The archived version 1
(../2026-11-24-lysosome-core/lysosome_core.py and ../2026-11-25-lysosome-L4b/lysosome_wrapper.py) is
unchanged; every L4b result belongs to version 1.

What changed against version 1 (review item in brackets):
  [L1] export: the host's independent export control (`export_support`, the schedule value ctl[2]) and the host's
       phenomenological ATP gate (`energy_gate`) are separate inputs.  `drop_energy_gate` removes only the ATP gate.
       Nothing is reconstructed by division.
  [L2] ATP: budget 'replace' replaces cost_ref * underlying_other / other_ref (the host's own rule for explicit
       costs), limited by the background that is still left after the replacements already made by other modules, so
       the remaining background is never negative and a zero background gives a zero replacement.
  [L3] cytoplasm: pH and K+/Na+/Cl- of the cytoplasm are live inputs; the opposite H+ (acid equivalents), Cl-, K+ and
       Na+ flows are returned in units of the soma (N * V_lumen / V_soma, optional water ratio).  The pump table has a
       fourth axis, the pH at the cytoplasmic face (pH_N = pH_C + psi_out / (2.3 * 25.69), the donor program's own
       variable), so a live pH_C or another leaflet potential stays inside the donor model; conditions outside the
       table are rejected at construction and recorded (with the offending values) during evaluation.  The proton
       price of ATP is the table's 2 H+/ATP; any other value is an explicitly named price-only scenario.
  [L4] invariants: the proton content of the lumen is the state (pH is derived), so the proton and charge balances are
       linear in the states and exact to rounding; K+, Na+ and Cl- have their own ledgers and balances, including a
       Cl- channel ledger; the reference Cl- follows the pathway that exists (ClC-7 equilibrium, Cl- channel Nernst,
       or an explicit value when there is no pathway); equal buffer limits are the continuous constant-buffer limit.
  [L5] contract: NAMES/UNITS manifest of the block, `config()` with every parameter, the table hash and the code
       version for the fingerprint.  Checkpoint migration and cache checks are in checkpoint_contract.py.
  [L7] amino-acid classes: the proton-coupled and the uncoupled class are separate luminal pools (aa_classes='two'),
       and optional passive label states follow peptides -> class pools -> cytoplasm, with the unidirectional label
       exchange separated from the net export.  'blended' reproduces the one-pool law of version 1.

Laws not changed: ClC-7 (Ishida 2013), GHK leaks, rotor pump (Grabe-Oster), ATP saturation (David & Baron 1994),
regulated assembly, pH laws of hydrolysis and coupled export.  All scenario values keep their status.
"""
from dataclasses import dataclass, fields, asdict
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / '2026-11-24-lysosome-core'))
import lysosome_core as LC1          # noqa: E402  (version 1: pure laws and the parameter set are reused)

VERSION = 'lysosome_branch_v2_claude 2026-11-28'
NA, FARADAY, R_GAS = LC1.NA, LC1.FARADAY, LC1.R_GAS
TABLE_4D = HERE / 'pump_grid4d.json'
TABLE_3D = HERE.parent / '2026-11-24-lysosome-core' / 'pump_grid.json'

BASE_NAMES = (
    ('lys_proton_content_mM', 'mM of lumen; bound + free protons counted from pH 7'),
    ('lys_Cl_mM', 'mM of lumen'), ('lys_K_mM', 'mM of lumen'), ('lys_Na_mM', 'mM of lumen'),
    ('lys_psi_mV', 'mV between the two membrane surfaces (total = psi + psi_out - psi_in)'),
    ('lys_assembled_fraction', 'fraction of V-ATPase assembled'),
    ('lys_coupled_free_AA_uM', 'uM of soma volume; proton-coupled class of the host pool 515'),
    ('lys_ledger_pump_H_mM', 'mM of lumen, cumulative'), ('lys_ledger_leak_H_mM', 'mM of lumen, cumulative'),
    ('lys_ledger_ClC_H_mM', 'mM of lumen, cumulative'), ('lys_ledger_AA_H_mM', 'mM of lumen, cumulative'),
    ('lys_ledger_K_channel_out_mM', 'mM of lumen, cumulative'), ('lys_ledger_Na_channel_out_mM', 'mM of lumen, cumulative'),
    ('lys_ledger_carrier_K_in_mM', 'mM of lumen, cumulative'), ('lys_ledger_Cl_channel_in_mM', 'mM of lumen, cumulative'),
    ('lys_ledger_ATP_cost_uM', 'uM of soma volume, cumulative'),
    ('lys_ledger_replaced_background_ATP_uM', 'uM of soma volume, cumulative'),
    ('lys_ledger_hydrolysis_change_uM', 'uM of soma volume, cumulative; added to host ledger 519'),
    ('lys_ledger_export_change_uM', 'uM of soma volume, cumulative; added to host ledgers 520/521'),
    ('lys_ledger_coupled_class_in_uM', 'uM of soma volume, cumulative'),
    ('lys_ledger_coupled_class_out_uM', 'uM of soma volume, cumulative'))
TRACER_NAMES = (
    ('lys_label_peptides_uM', 'uM of soma volume; passive label'), ('lys_label_coupled_AA_uM', 'uM of soma volume; passive label'),
    ('lys_label_uncoupled_AA_uM', 'uM of soma volume; passive label'),
    ('lys_ledger_label_in_uM', 'uM of soma volume, cumulative; queue input + exchange from cytoplasm'),
    ('lys_ledger_label_out_uM', 'uM of soma volume, cumulative; export + exchange to cytoplasm'),
    ('lys_ledger_label_unrecovered_uM', 'uM of soma volume, cumulative'))
IQ, ICL, IK, INA, IPSI, IA, IAC = range(7)


@dataclass(frozen=True)
class BranchParameters(LC1.LysosomeCoreParameters):
    Cl_L_ref_mM: float = 0.               # used only when the membrane has neither ClC-7 nor a Cl- channel
    aa_classes: str = 'two'               # 'two' | 'blended' (version 1 law)
    budget: str = 'replace'               # 'replace' | 'add'
    drop_energy_gate: bool = True
    tracer: bool = False
    label_exchange_c_s: float = 429.      # unidirectional label time of the coupled class at rest (alanine, HEK-293T)
    label_exchange_u_s: float = 167.      # the same for the uncoupled class (isoleucine, HEK-293T)
    allow_price_only_stoichiometry: bool = False
    hydrolysis_s: float = 1800.           # host NuclearRecyclingParameters, repeated here for the fingerprint
    export_s: float = 900.
    recoverable: float = .8

    def validate(self):
        LC1.LysosomeCoreParameters(**{f.name: getattr(self, f.name) for f in fields(LC1.LysosomeCoreParameters)}).vector()
        if self.aa_classes not in ('two', 'blended') or self.budget not in ('replace', 'add'):
            raise ValueError('aa_classes must be two/blended and budget replace/add')
        for n in ('drop_energy_gate', 'tracer', 'allow_price_only_stoichiometry'):
            if not isinstance(getattr(self, n), bool):
                raise ValueError('%s must be bool' % n)
        if not (self.hydrolysis_s > 0 and self.export_s > 0 and 0. < self.recoverable <= 1.):
            raise ValueError('host queue constants out of range')
        if self.tracer and self.aa_classes != 'two':
            raise ValueError('class-resolved label needs aa_classes="two"')
        if not (0 < self.label_exchange_c_s <= self.export_s and 0 < self.label_exchange_u_s <= self.export_s):
            raise ValueError('label exchange time must be positive and not longer than the net export time')
        if self.ClC_per_um2 == 0 and self.P_Cl_cm_s == 0 and self.Cl_L_ref_mM <= 0:
            raise ValueError('no Cl- pathway: give Cl_L_ref_mM explicitly')
        if self.H_per_ATP != 2. and not self.allow_price_only_stoichiometry:
            raise ValueError('the pump table is a 6-site rotor with 2 H+/ATP; another H_per_ATP only rescales the price '
                             '(set allow_price_only_stoichiometry=True to run it as a named price-only scenario)')
        if self.leak_law == 'carrier_HK' and self.P_K_cm_s <= 0:
            raise ValueError('carrier_HK needs a K+ channel')


@dataclass(frozen=True)
class BranchInputs:
    """Everything the block reads from the host for one evaluation."""
    ATP_uM: float
    ADP_uM: float
    pH_C: float
    K_C_mM: float
    Na_C_mM: float
    Cl_C_mM: float
    L_uM: float                        # host lysosomal peptides (514)
    A_uM: float                        # host lysosomal free amino acids (515)
    hydrolysis_host_uM_s: float        # host flux L/tau * z72 * schedule control
    export_support: float = 1.         # host schedule control of lysosomal export, ctl[2]
    energy_gate: float = 1.            # host min(1, energy(ATP))
    underlying_other_uM_s: float = 0.  # host background ('other') ATP use before any replacement
    other_ref_uM_s: float = 0.         # its reference value
    already_replaced_uM_s: float = 0.  # background already replaced by other explicit costs at this moment
    pump_support: float = 1.
    leak_scale: float = 1.
    protonophore_cm_s: float = 0.
    soma_water_ratio: float = 1.       # mobile water volume / reference volume of the soma
    label_input_uM_s: float = 0.       # labelled residues entering the lysosomal peptide queue
    label_cyt_c: float = 0.            # labelled fraction of cytoplasmic amino acids, coupled class
    label_cyt_u: float = 0.            # the same, uncoupled class
    # mechanistic controls of the review item L6 (d): freeze one route of the ATP/ADP action on the pump
    pump_dG_kT: float = None           # if given, replaces the free energy computed from ATP, ADP and Pi
    pump_sat_rel: float = None         # if given, replaces the relative substrate saturation


class PumpTable:
    """J_V(pH_N, dG, psi, pH_lumen) of the donor rotor program; out-of-table requests are clamped and recorded."""

    def __init__(self, path=None):
        path = Path(path) if path else (TABLE_4D if TABLE_4D.exists() else TABLE_3D)
        g = json.loads(path.read_text(encoding='utf-8'))
        self.path, self.sha256 = path, hashlib.sha256(path.read_bytes()).hexdigest()
        self.four = isinstance(g['pH_cyt'], list)
        shift = g.get('pH_N_shift', g['surface_mV'] / (2.3 * 25.69) if not self.four else None)
        self.pH_N = np.array(g['pH_N'] if self.four else [g['pH_cyt'] + shift], float)
        self.dG, self.psi, self.pH = (np.array(g[k], float) for k in ('dG_kT', 'psi_mV', 'pH'))
        J = np.array(g['J_V_H_per_s'], float)
        self.J = J if self.four else J[None]
        self.RTF_mV, self.ln10 = g.get('RTF_mV', 25.69), g.get('ln10_as_in_source', 2.3)
        self.H_per_ATP = g.get('H_per_ATP_of_table', 2.)
        self.axes = dict(pH_N=self.pH_N, dG_kT=self.dG, psi_mV=self.psi, pH_lumen=self.pH)

    def face_pH(self, pH_C, psi_out_mV):
        return pH_C + psi_out_mV / (self.ln10 * self.RTF_mV)

    def covers(self, name, value, tol=1e-9):
        ax = self.axes[name]
        return ax[0] - tol <= value <= ax[-1] + tol

    @staticmethod
    def _loc(ax, x):
        if len(ax) == 1:
            return 0, 0.
        x = min(max(x, ax[0]), ax[-1])
        i = int(min(np.searchsorted(ax, x, side='right') - 1, len(ax) - 2))
        return i, (x - ax[i]) / (ax[i + 1] - ax[i])

    def rate(self, pH_L, psi, dG, pH_N, diag=None):
        if diag is not None:
            for name, v in (('pH_N', pH_N), ('dG_kT', dG), ('psi_mV', psi), ('pH_lumen', pH_L)):
                if not self.covers(name, v):
                    r = diag.setdefault(name, dict(count=0, min=v, max=v))
                    r['count'] += 1
                    r['min'], r['max'] = min(r['min'], v), max(r['max'], v)
        (h, wh), (i, wi), (j, wj), (k, wk) = (self._loc(self.pH_N, pH_N), self._loc(self.dG, dG),
                                               self._loc(self.psi, psi), self._loc(self.pH, pH_L))
        out = 0.
        for dh, a in ((0, 1 - wh), (1, wh)):
            if a == 0.:
                continue
            for di, b in ((0, 1 - wi), (1, wi)):
                for dj, c in ((0, 1 - wj), (1, wj)):
                    for dk, d in ((0, 1 - wk), (1, wk)):
                        out += a * b * c * d * self.J[h + dh, i + di, j + dj, k + dk]
        return out


class LysosomeBranch:
    def __init__(self, p=None, table=None):
        self.p = p = p or BranchParameters()
        p.validate()
        self.table = table or PumpTable()
        self.NAMES = tuple(n for n, _ in BASE_NAMES + (TRACER_NAMES if p.tracer else ()))
        self.UNITS = dict(BASE_NAMES + (TRACER_NAMES if p.tracer else ()))
        self.NS = len(self.NAMES)
        self.diag = {}                       # out-of-table requests of the pump, with the offending values
        self.approximations = ['rotor table computed with kT = 4.1 pN nm and RT/F = 25.69 mV (25 C); dG is converted '
                               'to kT at temperature_K']
        if p.H_per_ATP != 2.:
            self.approximations.append('price-only stoichiometry: H_per_ATP = %g rescales the ATP price of the 2 H+/ATP '
                                       'six-site rotor table; it is not a mammalian 10/3 pump' % p.H_per_ATP)
        if abs(p.RTF_mV - self.table.RTF_mV) > 1e-9:
            raise ValueError('RTF_mV %.4f differs from the pump table (%.4f): temperature is outside the table'
                             % (p.RTF_mV, self.table.RTF_mV))
        self.pH_N_ref = self.table.face_pH(p.pH_C, p.psi_out_mV)
        if not self.table.covers('pH_N', self.pH_N_ref):
            raise ValueError('pH at the cytoplasmic face %.3f (pH_C %.2f, psi_out %.0f mV) is outside the pump table %s'
                             % (self.pH_N_ref, p.pH_C, p.psi_out_mV, self.table.pH_N.round(3).tolist()))
        r_cm = p.diameter_um / 2 * 1e-4
        self.V_L = 4. / 3. * math.pi * r_cm ** 3 * 1e-3
        self.S_cm2 = 4. * math.pi * r_cm ** 2
        self.mV_per_mM = FARADAY * self.V_L / (p.C0_uF_cm2 * 1e-6 * self.S_cm2)
        self.per_s = self.S_cm2 * 1e-6 / self.V_L * 1e3
        self.per_ion = 1e3 / (NA * self.V_L)
        self.uM_soma_per_ion = 1e6 / (NA * p.soma_volume_um3 * 1e-15)
        # mM of lumen -> uM of the reference soma volume, for the whole population
        self.to_soma = 1e3 * p.lysosomes_per_soma * self.V_L / (p.soma_volume_um3 * 1e-15)
        self.N_ClC = p.ClC_per_um2 * self.S_cm2 * 1e8
        self.psi_ref = p.psi_total_ref_mV - (p.psi_out_mV - p.psi_in_mV)
        so, si = math.exp(-p.psi_out_mV / p.RTF_mV), math.exp(-p.psi_in_mV / p.RTF_mV)
        U = self.psi_ref / p.RTF_mV
        HL, HC = 10. ** (-p.pH_ref) * 1e3 * si, 10. ** (-p.pH_C) * 1e3 * so
        if p.ClC_per_um2 > 0:                      # ClC-7 at equilibrium
            self.Cl_ref = si * (p.Cl_C_mM / so) * math.exp(((p.clc_n + 1.) * self.psi_ref + p.RTF_mV * math.log(HL / HC))
                                                           / (p.clc_n * p.RTF_mV))
            self.Cl_closure = 'ClC-7 equilibrium'
        elif p.P_Cl_cm_s > 0:                      # Cl- channel at its Nernst equilibrium
            self.Cl_ref = si * (p.Cl_C_mM / so) * math.exp(U)
            self.Cl_closure = 'Cl- channel Nernst equilibrium'
        else:
            self.Cl_ref = p.Cl_L_ref_mM
            self.Cl_closure = 'no Cl- pathway; explicit Cl_L_ref_mM'
        nernst = lambda c: c * so * math.exp(-U) / si
        self.K_ref = nernst(p.K_C_mM) if p.P_K_cm_s > 0 else p.K_L_ref_mM
        self.Na_ref = nernst(p.Na_C_mM) if p.P_Na_cm_s > 0 else p.Na_L_ref_mM
        self.dG_ref = self.dG_kT(p.ATP_ref_uM, p.ADP_ref_uM)
        self.sat_ref = self.saturation(p.ATP_ref_uM, p.ADP_ref_uM)
        self.h_ref, self.a_ref = self.export_h(p.pH_ref), self.hydrolysis_a(p.pH_ref)
        out_ref = p.alkalinization_pH_per_min / 60. * self.beta(p.pH_ref) / self.per_ion          # H+/s per lysosome
        self.export_ref = p.recoverable * p.input_ref_uM_s
        self.A_ref = self.export_ref * p.export_s
        self.AA_H_ref = (p.H_per_coupled_AA * p.export_H_coupled_fraction * self.export_ref
                         / self.uM_soma_per_ion / p.lysosomes_per_soma)
        leak_ref = out_ref - self.AA_H_ref
        if leak_ref <= 0:
            raise ValueError('coupled export alone exceeds the measured outflow')
        if p.leak_law == 'carrier_HK':
            self.P_H, self.J_carrier_ref = 0., leak_ref
            X = leak_ref * self.per_ion / (p.P_K_cm_s * self.per_s)
            KC0 = p.K_C_mM * so
            self.K_ref = ((X * (-math.expm1(-U)) / U + KC0 * math.exp(-U)) if abs(U) > 1e-9 else X + KC0) / si
            self.carrier_drive_ref = self.carrier_drive(p.pH_ref, self.K_ref, p.pH_C, p.K_C_mM)
            if self.carrier_drive_ref <= 0:
                raise ValueError('carrier cannot export protons at the reference state')
        else:
            self.J_carrier_ref, self.carrier_drive_ref = 0., 1.
            self.P_H = leak_ref * self.per_ion / (self.per_s * LC1.ghk_cation_efflux(U, HL, HC))
        self.J_unit_ref = self.table.rate(p.pH_ref, self.psi_ref, self.dG_ref, self.pH_N_ref)
        if self.J_unit_ref <= 0:
            raise ValueError('pump cannot acidify at the reference state')
        self.N_V = out_ref / self.J_unit_ref
        self.N_total = self.N_V / p.assembly_ref
        self.out_ref = out_ref
        self.cost_ref = p.lysosomes_per_soma * out_ref / p.H_per_ATP * self.uM_soma_per_ion
        self.Q_ref = self.Q_of_pH(p.pH_ref)
        # label exchange constants: gross label time = net export + pure exchange (no net unlabelled flux)
        self.kx_c = 1. / p.label_exchange_c_s - 1. / p.export_s
        self.kx_u = 1. / p.label_exchange_u_s - 1. / p.export_s
        # the reference price is the price the block itself returns at its reference (same arithmetic, so the
        # ATP correction is exactly zero there)
        self.cost_ref = self.evaluate(self.initial_state(), self.reference_inputs())['flux']['cost']
        self.diag.clear()

    # ---- buffer: proton content <-> pH (continuous in the limit of equal buffers) ----
    def _buffer(self):
        p = self.p
        if p.buffer_hi_mM_per_pH <= 0:
            return p.buffer_pH_lo, p.buffer_pH_lo + 1., p.buffer_mM_per_pH, 0.          # constant buffer
        return p.buffer_pH_lo, p.buffer_pH_hi, p.buffer_mM_per_pH, math.log(p.buffer_hi_mM_per_pH / p.buffer_mM_per_pH)

    def beta(self, pH):
        lo, hi, b0, lnr = self._buffer()
        u = min(max((pH - lo) / (hi - lo), 0.), 1.)
        return b0 * math.exp(lnr * u)

    def _F(self, x):
        """Integral of beta from buffer_pH_lo to x."""
        lo, hi, b0, lnr = self._buffer()
        L = hi - lo
        g = lambda u: u if lnr == 0. else math.expm1(lnr * u) / lnr
        if x <= lo:
            return b0 * (x - lo)
        if x <= hi:
            return b0 * L * g((x - lo) / L)
        return b0 * L * g(1.) + b0 * math.exp(lnr) * (x - hi)

    def Q_of_pH(self, pH):
        return self._F(7.) - self._F(pH)

    def pH_of_Q(self, Q):
        lo, hi, b0, lnr = self._buffer()
        L = hi - lo
        Fv = self._F(7.) - Q
        g1 = 1. if lnr == 0. else math.expm1(lnr) / lnr
        if Fv <= 0:
            return lo + Fv / b0
        if Fv <= b0 * L * g1:
            w = Fv / (b0 * L)
            return lo + L * (w if lnr == 0. else math.log1p(lnr * w) / lnr)
        return hi + (Fv - b0 * L * g1) / (b0 * math.exp(lnr))

    def protons_bound_change(self, pH_from, pH_to):
        return self.Q_of_pH(pH_to) - self.Q_of_pH(pH_from)

    # ---- laws ----
    def dG_kT(self, ATP, ADP):
        p = self.p
        RT = R_GAS * p.temperature_K / 1000.
        return (p.dG0_kJ_mol + RT * math.log(max(ATP, 1e-9) * 1e-6 / (max(ADP, 1e-9) * 1e-6 * p.Pi_mM * 1e-3))) / RT

    def saturation(self, ATP, ADP):
        p = self.p
        a = max(ATP, 0.)
        return a / (p.ATP_Km_uM * (1. + max(ADP, 0.) / p.ADP_Ki_uM) + a) / (1. + p.Pi_mM / p.Pi_Ki_mM)

    def hydrolysis_a(self, pH):
        return 1. / (1. + 10. ** (self.p.hydrolysis_hill * (pH - self.p.hydrolysis_pH50)))

    def export_h(self, pH):
        return 1. / (1. + 10. ** (pH - self.p.export_pK))

    def assembly_target(self, pH):
        p = self.p
        if p.assembly_ref >= 1.:
            return 1.
        sig = lambda x: 1. / (1. + math.exp(-(min(max(x, 0.), 14.) - p.assembly_pH_mid) / p.assembly_pH_width))
        r = p.assembly_ref / (1. - p.assembly_ref) * math.exp(math.log(p.assembly_gain_max) * (sig(pH) - sig(p.pH_ref)))
        return r / (1. + r)

    def carrier_drive(self, pH_L, K_L, pH_C, K_C):
        H_eq = 10. ** (-pH_C) * max(K_L, 0.) / K_C
        K_half = 10. ** (-self.p.carrier_pK)
        return 1. / (1. + 10. ** (pH_L - self.p.carrier_pK)) - H_eq / (H_eq + K_half)

    # ---- states and inputs ----
    def initial_state(self, A_host=None):
        y = np.zeros(self.NS)
        A = self.A_ref if A_host is None else A_host
        y[:7] = [self.Q_ref, self.Cl_ref, self.K_ref, self.Na_ref, self.psi_ref, self.p.assembly_ref,
                 self.p.export_H_coupled_fraction * A]
        return y

    def reference_inputs(self, **kw):
        p = self.p
        d = dict(ATP_uM=p.ATP_ref_uM, ADP_uM=p.ADP_ref_uM, pH_C=p.pH_C, K_C_mM=p.K_C_mM, Na_C_mM=p.Na_C_mM,
                 Cl_C_mM=p.Cl_C_mM, L_uM=p.input_ref_uM_s * p.hydrolysis_s, A_uM=self.A_ref,
                 hydrolysis_host_uM_s=p.input_ref_uM_s, underlying_other_uM_s=6., other_ref_uM_s=6.)
        d.update(kw)
        return BranchInputs(**d)

    def pH(self, y):
        return self.pH_of_Q(y[IQ])

    # ---- one evaluation ----
    def evaluate(self, y, inp):
        p, T = self.p, self.table
        Q, Cl, K, Na, psi, a, Ac = y[:7]
        pH_L = min(max(self.pH_of_Q(Q), 0.), 14.)             # trial solver steps stay finite
        Cl_, K_, Na_ = max(Cl, 1e-12), max(K, 0.), max(Na, 0.)
        so, si = math.exp(-p.psi_out_mV / p.RTF_mV), math.exp(-p.psi_in_mV / p.RTF_mV)
        HL, HC = 10. ** (-pH_L) * 1e3 * si, 10. ** (-inp.pH_C) * 1e3 * so
        U = psi / p.RTF_mV
        dmu = (p.clc_n + 1.) * psi + p.RTF_mV * (math.log(HL / HC) + p.clc_n * math.log((inp.Cl_C_mM / so) / (Cl_ / si)))
        clc = self.N_ClC * LC1.clc_turnover(dmu) * self.per_ion
        ghk_H = LC1.ghk_cation_efflux(U, HL, HC)
        carrier = (inp.leak_scale * self.J_carrier_ref * self.per_ion
                   * self.carrier_drive(pH_L, K_, inp.pH_C, inp.K_C_mM) / self.carrier_drive_ref) if p.leak_law == 'carrier_HK' else 0.
        leak = inp.leak_scale * self.P_H * self.per_s * ghk_H + carrier + inp.protonophore_cm_s * self.per_s * ghk_H
        k_out = p.P_K_cm_s * self.per_s * LC1.ghk_cation_efflux(U, K_ * si, inp.K_C_mM * so)
        na_out = p.P_Na_cm_s * self.per_s * LC1.ghk_cation_efflux(U, Na_ * si, inp.Na_C_mM * so)
        cl_in = p.P_Cl_cm_s * self.per_s * LC1.ghk_anion_influx(U, Cl_ / si, inp.Cl_C_mM / so)
        dG = self.dG_kT(inp.ATP_uM, inp.ADP_uM) if inp.pump_dG_kT is None else inp.pump_dG_kT
        sat = self.saturation(inp.ATP_uM, inp.ADP_uM) / self.sat_ref if inp.pump_sat_rel is None else inp.pump_sat_rel
        pH_N = T.face_pH(inp.pH_C, p.psi_out_mV)
        unit = T.rate(pH_L, psi, dG, pH_N, self.diag)
        pump_ions = inp.pump_support * self.N_total * min(max(a, 0.), 1.) * unit * sat
        pump = pump_ions * self.per_ion
        # ---- amino-acid queue: hydrolysis and export ----
        f, rec = p.export_H_coupled_fraction, p.recoverable
        hyd_mult = self.hydrolysis_a(pH_L) / self.a_ref
        h_ratio = self.export_h(pH_L) / self.h_ref
        A = max(inp.A_uM, 0.)
        k0 = inp.export_support / p.export_s
        ge = 1. if p.drop_energy_gate else inp.energy_gate
        if p.aa_classes == 'two':
            Ac_ = max(Ac, 0.)
            Au_ = max(A - Ac_, 0.)
            ex_c, ex_u = k0 * ge * h_ratio * Ac_, k0 * ge * Au_
        else:
            Ac_, Au_ = f * A, (1. - f) * A
            ex_c, ex_u = k0 * ge * h_ratio * Ac_, k0 * ge * Au_
        ex_new = ex_c + ex_u
        ex_host = A / p.export_s * inp.export_support * inp.energy_gate
        hl_host = inp.hydrolysis_host_uM_s
        hl_new = hl_host * hyd_mult
        aa_h = p.H_per_coupled_AA * ex_c / self.uM_soma_per_ion / p.lysosomes_per_soma * self.per_ion
        # ---- lumen balances ----
        dH = pump - clc - leak - aa_h
        dCl = p.clc_n * clc + cl_in
        dK = -k_out + carrier
        dNa = -na_out
        d = np.zeros(self.NS)
        d[IQ], d[ICL], d[IK], d[INA] = dH, dCl, dK, dNa
        d[IPSI] = self.mV_per_mM * (dH + dK + dNa - dCl)
        d[IA] = ((self.assembly_target(pH_L) if p.assembly_ref < 1. else 1.) - a) / p.assembly_tau_s
        class_in = f * rec * hl_new                           # coupled class: products of hydrolysis
        class_out = ex_c if p.aa_classes == 'two' else f * ex_new
        d[IAC] = class_in - class_out
        # ---- ATP ----
        cost = p.lysosomes_per_soma * pump_ions / p.H_per_ATP * self.uM_soma_per_ion
        if p.budget == 'replace' and inp.other_ref_uM_s > 0:
            left = max(inp.underlying_other_uM_s - inp.already_replaced_uM_s, 0.)
            replaced = min(self.cost_ref * max(inp.underlying_other_uM_s, 0.) / inp.other_ref_uM_s, left)
        else:
            replaced = 0.
        delta = cost - replaced
        dh, de = hl_new - hl_host, ex_new - ex_host
        d[7:15] = [pump, leak, clc, aa_h, k_out, na_out, carrier, cl_in]
        d[15:21] = [cost, replaced, dh, de, class_in, class_out]
        label = None
        if p.tracer:
            Ls, Acs, Aus = y[21:24]
            hyd_s = hl_new * max(Ls, 0.) / inp.L_uM if inp.L_uM > 0 else 0.
            kc, ku = k0 * ge * h_ratio, k0 * ge
            kxc, kxu = self.kx_c * inp.export_support * h_ratio, self.kx_u * inp.export_support
            in_c, in_u = kxc * Ac_ * inp.label_cyt_c, kxu * Au_ * inp.label_cyt_u
            out_c, out_u = (kc + kxc) * max(Acs, 0.), (ku + kxu) * max(Aus, 0.)
            d[21] = inp.label_input_uM_s - hyd_s
            d[22] = f * rec * hyd_s - out_c + in_c
            d[23] = (1. - f) * rec * hyd_s - out_u + in_u
            d[24] = inp.label_input_uM_s + in_c + in_u
            d[25] = out_c + out_u
            d[26] = (1. - rec) * hyd_s
            label = dict(to_cytoplasm_c_uM_s=out_c - in_c, to_cytoplasm_u_uM_s=out_u - in_u,
                         net_export_c_uM_s=kc * max(Acs, 0.), net_export_u_uM_s=ku * max(Aus, 0.),
                         gross_rate_c_s_inv=kc + kxc, gross_rate_u_s_inv=ku + kxu, unrecovered_uM_s=d[26])
        ts = self.to_soma
        host = dict(
            peptides_514=-dh, free_AA_515=rec * dh - de, hydrolyzed_519=dh, exported_520=de, returned_521=de,
            unrecovered_522=(1. - rec) * dh, cytoplasmic_AA_497=de,
            ATP_120=-delta, ADP_121=delta, other_ATP_125=delta, replaced_background=replaced,
            residual_background=inp.underlying_other_uM_s - inp.already_replaced_uM_s - replaced,
            # opposite flows of the lumen, uM/s of the reference soma volume; '_water' divides by the water ratio
            cyt_acid_equivalents_uM_s=-ts * dH, cyt_Cl_uM_s=-ts * dCl, cyt_K_uM_s=-ts * dK, cyt_Na_uM_s=-ts * dNa,
            cyt_acid_equivalents_water_uM_s=-ts * dH / inp.soma_water_ratio, cyt_Cl_water_uM_s=-ts * dCl / inp.soma_water_ratio,
            cyt_K_water_uM_s=-ts * dK / inp.soma_water_ratio, cyt_Na_water_uM_s=-ts * dNa / inp.soma_water_ratio,
            plasma_membrane_current=0.)
        flux = dict(pump=pump, leak=leak, clc=clc, aa_h=aa_h, k_out=k_out, na_out=na_out, carrier=carrier, cl_in=cl_in,
                    cost=cost, replaced=replaced, delta_ATP=delta, hl_new=hl_new, hl_host=hl_host, ex_new=ex_new,
                    ex_host=ex_host, ex_c=ex_c, ex_u=ex_u, hyd_mult=hyd_mult, h_ratio=h_ratio, pH=pH_L, dG_kT=dG,
                    sat_rel=sat, unit=unit, pH_N=pH_N, psi_total=psi + p.psi_out_mV - p.psi_in_mV, dH=dH, dCl=dCl,
                    dK=dK, dNa=dNa)
        return dict(d=d, host=host, flux=flux, label=label)

    # ---- invariants along a trajectory ----
    def balance_report(self, Y, y_base, A_host=None):
        """Absolute errors in natural units and their sizes relative to the turnover and to the store change."""
        p = self.p
        Y = np.atleast_2d(np.asarray(Y, float))
        d = Y - np.asarray(y_base, float)
        turn_H = float(np.max(abs(d[:, 7]) + abs(d[:, 8]) + abs(d[:, 9]) + abs(d[:, 10])))

        def entry(err, unit, turnover, store):
            e = float(np.max(abs(err)))
            return dict(abs=e, unit=unit, rel_turnover=e / turnover if turnover > 0 else (0. if e == 0 else float('inf')),
                        rel_store=e / store if store > 0 else (0. if e == 0 else float('inf')))
        store = lambda col: float(np.max(abs(d[:, col])))
        rep = dict(
            protons=entry(d[:, IQ] - (d[:, 7] - d[:, 8] - d[:, 9] - d[:, 10]), 'mM', turn_H, store(IQ)),
            chloride=entry(d[:, ICL] - p.clc_n * d[:, 9] - d[:, 14], 'mM',
                           float(np.max(p.clc_n * abs(d[:, 9]) + abs(d[:, 14]))), store(ICL)),
            potassium=entry(d[:, IK] - (d[:, 13] - d[:, 11]), 'mM', float(np.max(abs(d[:, 13]) + abs(d[:, 11]))), store(IK)),
            sodium=entry(d[:, INA] + d[:, 12], 'mM', float(np.max(abs(d[:, 12]))), store(INA)),
            charge=entry(d[:, IPSI] - self.mV_per_mM * (d[:, IQ] + d[:, IK] + d[:, INA] - d[:, ICL]), 'mV',
                         self.mV_per_mM * turn_H, store(IPSI)),
            ATP_vs_pump=entry(d[:, 15] - p.lysosomes_per_soma * d[:, 7] / self.per_ion / p.H_per_ATP * self.uM_soma_per_ion,
                              'uM soma', store(15), store(15)),
            coupled_class=entry(d[:, IAC] - (d[:, 19] - d[:, 20]), 'uM soma', float(np.max(abs(d[:, 19]) + abs(d[:, 20]))),
                                store(IAC)))
        if p.tracer:
            rep['label'] = entry(d[:, 21] + d[:, 22] + d[:, 23] - (d[:, 24] - d[:, 25] - d[:, 26]), 'uM soma',
                                 float(np.max(abs(d[:, 24]) + abs(d[:, 25]))), float(np.max(abs(d[:, 21:24]).sum(1))))
        pH = np.array([self.pH_of_Q(q) for q in Y[:, IQ]])
        low = [-Y[:, ICL].min(), -Y[:, IK].min(), -Y[:, INA].min(), -Y[:, IA].min(), Y[:, IA].max() - 1., -Y[:, IAC].min()]
        if A_host is not None:
            low.append(float(np.max(Y[:, IAC] - np.asarray(A_host, float))))
        if p.tracer:
            low.append(-Y[:, 21:24].min())
        rep['bounds'] = dict(violation=float(max(0., *low)), pH_min=float(pH.min()), pH_max=float(pH.max()),
                             pH_outside_3_8=bool(pH.min() < 3. or pH.max() > 8.))
        rep['finite'] = bool(np.isfinite(Y).all())
        rep['pump_table_out_of_range'] = {k: dict(v) for k, v in self.diag.items()}
        rep['configuration'] = dict(Cl_closure=self.Cl_closure, aa_classes=p.aa_classes, tracer=p.tracer)
        return rep

    def host_checks(self, Y, y_base, A_host=None):
        """Numbers for the host's abort rule (any value above 5e-5 rejects the run): absolute errors in natural units."""
        r = self.balance_report(Y, y_base, A_host)
        out = {('lysosome_%s_balance_%s' % (k, r[k]['unit'].replace(' ', '_'))): r[k]['abs']
               for k in r if isinstance(r[k], dict) and 'abs' in r[k]}
        out['lysosome_bounds'] = r['bounds']['violation']
        out['lysosome_nonfinite'] = 0. if r['finite'] else 1.
        return out

    # ---- contract ----
    def config(self):
        """Everything that defines the block, for the run configuration and the checkpoint fingerprint."""
        return dict(version=VERSION, code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    parameters=asdict(self.p), pump_table=dict(file=self.table.path.name, sha256=self.table.sha256,
                                                               axes={k: v.tolist() for k, v in self.table.axes.items()}),
                    names=list(self.NAMES), units=self.UNITS, approximations=self.approximations,
                    reference=dict(Q_ref_mM=self.Q_ref, Cl_ref_mM=self.Cl_ref, K_ref_mM=self.K_ref, Na_ref_mM=self.Na_ref,
                                   psi_ref_mV=self.psi_ref, P_H_cm_s=self.P_H, N_V=self.N_V, N_total=self.N_total,
                                   cost_ref_uM_s=self.cost_ref, to_soma_uM_per_mM=self.to_soma, Cl_closure=self.Cl_closure,
                                   pH_N_ref=self.pH_N_ref))
