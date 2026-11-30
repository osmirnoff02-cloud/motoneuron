"""[claude] 2026-11-28. N11.1.3, candidate module "endolysosomal pathway", version 3 (corrected after Codex review).

Review answered: research/2026-11-28-endolysosome-N1113-review-for-claude.md (remarks E1-E10).
Predecessor (unchanged, archived with its runs): data/2026-11-26-endolysosome-N1113/endolysosome.py (v1/v2).
Status: candidate; NOT connected to the full neuron, no long runs with this version. The host is not edited.

What changed against v2 (remark in brackets)
  [E2] every input and every state is checked for finiteness; inputs must be non-negative; NaN is never hidden by max().
  [E3] the parameter validator follows the formulas: fractions inside their domain, non-zero denominators, a reachable
       closure, every TMEM106B multiplier non-negative on the whole T/F domain; frac_tip/frac_soma are a JOINT grid;
       the reference regime ("stationary" or "non-stationary: fibril nucleation without a sink") is declared.
  [E4] one cumulative ledger per elementary flux and a route table (ROUTES) written independently of the state
       equations; flux_balance() checks every state separately; class_sums() checks the conserved classes.
  [E5] KCNQ2: delivery of late-endosome cargo to the lysosome (needs a free lysosome, control u_LE_lys) is separated
       from its hydrolysis (new pool K_lys; rate x a x h). New assumption: kcnq_lysosome_hydrolysis_min.
  [E6] three separate transport controls: u_ret_vac (retrograde autophagic vacuoles, tip exit and soma entry),
       u_ret_lys (retrograde free lysosomes), u_ant_lys (anterograde lysosome supply). v2's u_transport acted on the
       vacuoles only; there IS a direct return of free lysosomes (flux lys_back).
  [E7] observers are defined per experiment: count of all LC3-carrying vacuoles (9 pools), acidified / non-acidified,
       by compartment, an explicit weighted LC3-II mass; the v2 proxy is kept only as LC3_proxy_v2_legacy.
  [E1] aggregate_availability(): dimensionless availability of somatic lysosomes for fusion WITHOUT the schedule's
       fusion support (the host multiplies it once); the module writes nothing into host states.
  [E10] lysosome populations are reported separately (free, fibril-occupied, in autolysosomes, in transit, damaged).
Not changed: the laws M1-M4 and M6 and every v2 number (set v2: 700 lysosomes, calpain threshold n = 2, K = 2).
With the new controls at 1 the derivatives of the 18 v2 physical states equal v2 (checked in checks_v3.py).

Units: organelles - counts per cell; KCNQ2 - amount relative to the reference somatic surface pool; TMEM106B - copies
of the polypeptide chain relative to the reference amount of full-length protein (T -> Q is one chain to one luminal
fragment; this is a chain count, NOT amino-acid mass: the N-terminal remainder is not followed); time in s.
"""
from dataclasses import dataclass, fields, replace, asdict
import math

import numpy as np

VERSION = 'endolysosome_module/3.0.0'
MIN, HOUR, DAY = 60., 3600., 86400.
EPS_FRACTION = 1e-12          # roundoff allowance in frac_tip + frac_soma <= 1


@dataclass(frozen=True)
class EndolysosomeParameters:
    # M1 formation
    J_total_per_s: float = 0.0125
    frac_tip: float = 0.8
    frac_soma: float = 0.1                 # process share = 1 - tip - soma (joint constraint)
    g_agg: float = 1.0
    g_mTOR: float = 0.0
    # M2 maturation and transport
    LE_fusion_min: float = 10.
    tip_exit_min: float = 15.
    process_length_um: float = 100.        # model geometry, not the length of a human motor axon
    v_ret_um_s: float = 0.45
    pause_fraction: float = 0.12
    f_ret_amphisome: float = 0.85
    f_ret_unfused: float = 0.03
    acidified_fraction_at_soma: float = 0.7
    proximal_entry_min: float = 2.
    g_prot: float = 0.0
    # M3/M4 lysosomes and digestion
    tau_A_soma_h: float = 0.5
    tau_AL_h: float = 6.7
    lysosomes_soma: float = 700.           # v2 decision; FREE somatic lysosomes able to fuse (scenario estimate)
    lysosome_density_axon_per_um: float = 2. / 30.
    v_lys_um_s: float = 1.5
    f_ret_lysosome: float = 0.35
    lysosome_lifetime_d: float = 2.
    tau_repair_h: float = 1.5
    damage_max_per_d: float = 0.1
    # M5 KCNQ2 endosomal route
    kcnq_channel_half_h: float = 24.
    kcnq_recycled_fraction: float = 0.8
    endosome_residence_min: float = 15.
    late_endosome_residence_min: float = 30.
    kcnq_lysosome_hydrolysis_min: float = 30.   # [E5] NEW ASSUMPTION: hydrolysis time of delivered cargo at a = h = 1
    k_calp_max_per_s: float = 1.19e-3
    calp_half_rel: float = 2.0             # v2 decision
    calp_hill: float = 2.0                 # v2 decision
    # M6 TMEM106B
    T_half_h: float = 8.
    shed_fraction: float = 0.7
    Q_half_h: float = 24.
    k_nuc_per_d: float = 0.0
    k_el_per_d: float = 0.0
    F_half: float = 1.0
    g_TDP: float = 0.0
    g_AIS: float = 0.0
    g_fusT: float = 0.0
    g_mot_low: float = 0.0
    g_mot_high: float = 0.0
    g_num: float = 0.0
    g_V_low: float = 0.0
    g_V_high: float = 0.0
    g_size: float = 0.0
    g_F: float = 0.0
    g_LMP: float = 0.0
    provenance: str = ('[claude] 2026-11-28 N11.1.3 candidate v3 (v2 numbers; corrected contract after Codex review). '
                       'Rodent and cell-line numbers; TMEM106B gains 0 by default; not a human motor-neuron calibration.')

    POSITIVE = ('J_total_per_s', 'LE_fusion_min', 'tip_exit_min', 'process_length_um', 'v_ret_um_s', 'proximal_entry_min',
                'tau_A_soma_h', 'tau_AL_h', 'lysosomes_soma', 'lysosome_density_axon_per_um', 'v_lys_um_s',
                'lysosome_lifetime_d', 'tau_repair_h', 'kcnq_channel_half_h', 'endosome_residence_min',
                'late_endosome_residence_min', 'kcnq_lysosome_hydrolysis_min', 'T_half_h', 'Q_half_h', 'F_half',
                'calp_half_rel', 'calp_hill')
    # gains whose multiplier is 1 - g * x with x in [0, 1]: g > 1 would give a negative multiplier
    UNIT_GAINS = ('g_prot', 'g_AIS', 'g_fusT', 'g_mot_high', 'g_V_low', 'g_V_high', 'g_F')

    def numeric(self):
        return {f.name: getattr(self, f.name) for f in fields(self) if f.name != 'provenance'}

    def validate(self):
        """Raise ValueError unless every formula of the module is defined and non-negative for these numbers."""
        v = self.numeric()
        for n, x in v.items():
            if isinstance(x, bool) or not isinstance(x, (int, float, np.integer, np.floating)):
                raise ValueError(f'{n}: a real number is required')
            if not math.isfinite(x):
                raise ValueError(f'{n}: not finite')
            if x < 0:
                raise ValueError(f'{n}: negative')
        if not self.provenance.strip():
            raise ValueError('provenance required')
        for n in self.POSITIVE:
            if v[n] <= 0:
                raise ValueError(f'{n}: must be positive (a denominator or the scale of the reference closure)')
        for n in self.UNIT_GAINS:
            if v[n] > 1:
                raise ValueError(f'{n}: must be <= 1, otherwise its multiplier becomes negative')
        if self.frac_tip + self.frac_soma > 1. + EPS_FRACTION:
            raise ValueError('frac_tip + frac_soma must be <= 1 (joint constraint)')
        if self.frac_soma >= 1.:
            raise ValueError('frac_soma must be < 1: the closure needs formation outside the soma')
        if not self.pause_fraction < 1.:
            raise ValueError('pause_fraction must be < 1 (effective retrograde velocity is v (1 - pause))')
        if not 0. < self.f_ret_amphisome <= 1.:
            raise ValueError('f_ret_amphisome must be in (0, 1]')
        if self.f_ret_unfused > self.f_ret_amphisome:
            raise ValueError('f_ret_unfused must be <= f_ret_amphisome')
        if self.f_ret_lysosome > 1.:
            raise ValueError('f_ret_lysosome is a fraction: must be <= 1')
        if not 0. < self.acidified_fraction_at_soma < 1.:
            raise ValueError('acidified_fraction_at_soma must be in (0, 1)')
        if self.kcnq_recycled_fraction >= 1.:
            raise ValueError('kcnq_recycled_fraction must be < 1')
        if self.shed_fraction > 1.:
            raise ValueError('shed_fraction must be <= 1')
        return v

    def regime(self):
        """Declared regime of the reference state."""
        if self.k_nuc_per_d > 0:
            return 'non-stationary: fibril nucleation without a sink (Q falls, F accumulates)'
        return 'stationary'


# Scenario grids (NOT measured intervals). Single-parameter grids are applied one at a time on top of the defaults.
# [E3] frac_tip and frac_soma are not independent: only these pairs are declared.
JOINT_RANGES = dict(frac_tip_frac_soma=[(0.8, 0.0), (0.8, 0.1), (0.8, 0.2), (0.9, 0.0), (0.9, 0.1), (0.95, 0.0)])
ENDOLYSOSOME_RANGES = dict(
    J_total_per_s=[0.003, 0.0125, 0.027], g_mTOR=[0.0, 3.1], LE_fusion_min=[2., 10., 30.], tip_exit_min=[5., 15., 60.],
    process_length_um=[100., 1e4, 1e6], v_ret_um_s=[0.3, 0.45, 0.62], f_ret_amphisome=[0.63, 0.85, 0.87],
    acidified_fraction_at_soma=[0.5, 0.7, 0.9], proximal_entry_min=[0.5, 2., 10.], g_prot=[0.0, 0.5],
    tau_A_soma_h=[0.16, 0.5, 4.0], tau_AL_h=[2.4, 6.7, 8.0], lysosomes_soma=[100., 300., 700., 1000.],
    lysosome_density_axon_per_um=[1. / 30., 2. / 30., 4. / 30.], v_lys_um_s=[1.5, 1.9],
    lysosome_lifetime_d=[1., 2., 7.], tau_repair_h=[1.0, 1.5, 2.2], damage_max_per_d=[0.01, 0.1, 1.0],
    kcnq_channel_half_h=[4., 24., 72.], kcnq_recycled_fraction=[0.5, 0.8, 0.95],
    endosome_residence_min=[5., 15., 60.], late_endosome_residence_min=[10., 30., 120.],
    kcnq_lysosome_hydrolysis_min=[10., 30., 120.],
    k_calp_max_per_s=[0.94e-3, 1.19e-3], calp_half_rel=[0.5, 1.0, 2.0, 5.0], calp_hill=[1., 2., 4.],
    T_half_h=[2., 8.], shed_fraction=[0.5, 0.7, 0.9], Q_half_h=[6., 24., 96.],
    k_nuc_per_d=[0.0, 1e-3, 1e-2], k_el_per_d=[0.0, 0.1, 1.0],
    g_TDP=[0.0, 1.0], g_AIS=[0.0, 0.5], g_fusT=[0.0, 0.5], g_mot_low=[0.0, 0.8], g_mot_high=[0.0, 0.8],
    g_num=[0.0, 1.0], g_V_low=[0.0, 0.175], g_V_high=[0.0, 0.2], g_size=[0.0, 0.63], g_F=[0.0, 0.5],
    g_LMP=[0.0, 1.0])
TMEM106B_DATA_GAINS = dict(g_AIS=0.5, g_fusT=0.5, g_mot_low=0.8, g_mot_high=0.8, g_num=1.0,
                           g_V_low=0.175, g_V_high=0.2, g_size=0.63)
# Sources of unchanged numbers: ENDOLYSOSOME_SOURCES of the v2 file. New or changed entries:
SOURCES_CHANGED = dict(
    kcnq_lysosome_hydrolysis_min=('ASSUMPTION, no measurement found: time of hydrolysis of KCNQ2 already delivered to a '
                                  'lysosome at full proteolytic capacity; set equal to the late-endosome residence so that '
                                  'neither stage dominates; scenario grid 10 / 30 / 120 min'),
    lysosomes_soma=('700 = FREE somatic lysosomes able to fuse; composite scenario estimate (formation flux from mouse DRG, '
                    'autolysosome lifetime from MEF, autolysosome:lysosome ratio 0.43 from immuno-EM of mouse motor '
                    'neurons, Cheng 2018 Fig. 3C); not an independent organelle count; not the number of all acidified '
                    'compartments (see lysosome_populations)'),
    frac_tip_frac_soma='joint grid: the admissible pairs of the two v2 grids (pairs with a sum above 1 are excluded)')


def parameters(**overrides):
    p = replace(EndolysosomeParameters(), **overrides)
    p.validate()
    return p


PHYSICAL = ('AP_tip', 'AM_tip', 'AP_proc', 'AM_proc', 'AMa_proc', 'Xn', 'Xa', 'AV_soma', 'AL_soma',
            'Lys_soma', 'Lys_proc', 'Lys_damaged', 'T', 'Q', 'F', 'K_surface', 'K_endosome', 'K_late', 'K_lys')
# [E4] Route table: flux -> {state: stoichiometric coefficient}. Written as data, independently of the equations in rhs.
ROUTES = dict(
    form_tip={'AP_tip': 1}, form_proc={'AP_proc': 1}, form_soma={'AV_soma': 1},
    le_tip={'AP_tip': -1, 'AM_tip': 1}, le_proc={'AP_proc': -1, 'AM_proc': 1},
    exit_tip={'AM_tip': -1, 'AM_proc': 1},
    ret_unfused={'AP_proc': -1, 'Xn': 1}, ret_nonacid={'AM_proc': -1, 'Xn': 1}, ret_acid={'AMa_proc': -1, 'Xa': 1},
    fus_proc={'AM_proc': -1, 'AMa_proc': 1, 'Lys_proc': -1},
    entry_nonacid={'Xn': -1, 'AV_soma': 1}, entry_acid={'Xa': -1, 'AL_soma': 1},
    fus_soma={'AV_soma': -1, 'AL_soma': 1, 'Lys_soma': -1},
    digest_AL={'AL_soma': -1, 'Lys_soma': 1},
    lys_biogenesis={'Lys_soma': 1}, lys_turn_soma={'Lys_soma': -1}, lys_turn_proc={'Lys_proc': -1},
    lys_ant={'Lys_soma': -1, 'Lys_proc': 1}, lys_back={'Lys_proc': -1, 'Lys_soma': 1},
    lys_damage={'Lys_soma': -1, 'Lys_damaged': 1}, lys_lysophagy={'Lys_damaged': -1},
    T_synth={'T': 1}, T_degraded={'T': -1}, T_shed={'T': -1, 'Q': 1}, Q_degraded={'Q': -1},
    F_nucleation={'Q': -1, 'F': 1}, F_elongation={'Q': -1, 'F': 1},
    K_delivery={'K_surface': 1}, K_endocytosis={'K_surface': -1, 'K_endosome': 1},
    K_calpain={'K_surface': -1, 'K_late': 1}, K_recycle={'K_endosome': -1, 'K_surface': 1},
    K_mature={'K_endosome': -1, 'K_late': 1}, K_to_lysosome={'K_late': -1, 'K_lys': 1}, K_hydrolysis={'K_lys': -1})
FLUXES = tuple(ROUTES)
LEDGERS = tuple('L_' + f for f in FLUXES)
STATE = PHYSICAL + LEDGERS
IX = {n: i for i, n in enumerate(STATE)}
NP, NF = len(PHYSICAL), len(FLUXES)
N_ORG = 9
VACUOLES = PHYSICAL[:N_ORG]
# Conserved classes and the only fluxes allowed to change each class total (second, independent statement of
# the stoichiometry): class -> (member states, {flux: change of the class total}).
CLASSES = dict(
    vacuoles=(VACUOLES, dict(form_tip=1, form_proc=1, form_soma=1, digest_AL=-1)),
    lysosome_equivalents=(('Lys_soma', 'Lys_proc', 'Lys_damaged', 'AMa_proc', 'Xa', 'AL_soma'),
                          dict(lys_biogenesis=1, lys_turn_soma=-1, lys_turn_proc=-1, lys_lysophagy=-1)),
    tmem106b_chains=(('T', 'Q', 'F'), dict(T_synth=1, T_degraded=-1, Q_degraded=-1)),
    kcnq2=(('K_surface', 'K_endosome', 'K_late', 'K_lys'), dict(K_delivery=1, K_hydrolysis=-1)))
UNITS = {**{n: 'organelles per cell' for n in PHYSICAL[:12]},
         **{n: 'TMEM106B chains / reference full-length amount' for n in ('T', 'Q', 'F')},
         **{n: 'KCNQ2 / reference somatic surface amount' for n in ('K_surface', 'K_endosome', 'K_late', 'K_lys')}}
for _f, _r in ROUTES.items():
    UNITS['L_' + _f] = 'cumulative ' + UNITS[next(iter(_r))]
S_MATRIX = np.zeros((NP, NF))
for _j, _f in enumerate(FLUXES):
    for _s, _c in ROUTES[_f].items():
        S_MATRIX[PHYSICAL.index(_s), _j] = _c

HOST_SIGNALS = ('a', 'h', 'pos', 'e_agg', 'form_rel', 'm_rel', 'cal_rel', 'tdp_rel', 'golgi_rel')
CONTROLS = ('fusion', 'u_LE', 'u_form', 'u_ret_vac', 'u_ret_lys', 'u_ant_lys', 'u_LE_lys', 'u_dyn', 'synth_T')


@dataclass(frozen=True)
class Inputs:
    """Signals (1 at the connection state) and controls (1 = unperturbed). All must be finite and >= 0."""
    a: float = 1.0          # host lysosome degradation capacity (lysosome_degradation_capacity) / connection value
    h: float = 1.0          # pH factor of hydrolysis (1 unless an acidity owner, e.g. N11.1.1, supplies it by name)
    pos: float = 1.0        # host axonal lysosome position capacity / connection value
    e_agg: float = 0.0      # TDP-43 aggregate excess, used directly on the bench (formation x (1 + g e / (1 + e)))
    form_rel: float = 1.0   # host aggregate-driven formation factor / its value at the connection state
    m_rel: float = 1.0      # host mTORC1 proxy / connection value
    cal_rel: float = 1.0    # host open calpain (native + processed + fragile) / connection value
    tdp_rel: float = 1.0    # host SOLUBLE full-length TDP-43 (TDP_U + TDP_P) / connection value; NOT nuclear function
    golgi_rel: float = 1.0  # host KCNQ2 in the Golgi (WT + delta) / connection value; NOT a flux of functional channels
    fusion: float = 1.0     # schedule fusion support of autophagic vacuole - lysosome fusion (counted once)
    u_LE: float = 1.0       # autophagosome - late endosome fusion
    u_form: float = 1.0     # formation of autophagosomes
    u_ret_vac: float = 1.0  # [E6] retrograde autophagic vacuoles: tip exit, runs in the process, entry into the soma
    u_ret_lys: float = 1.0  # [E6] retrograde free lysosomes
    u_ant_lys: float = 1.0  # [E6] anterograde supply of lysosomes
    u_LE_lys: float = 1.0   # [E5] delivery of late-endosome KCNQ2 to lysosomes
    u_dyn: float = 1.0      # dynamin-dependent endocytosis
    synth_T: float = 1.0    # TMEM106B synthesis multiplier

    def __post_init__(self):
        for f in fields(self):
            x = getattr(self, f.name)
            if isinstance(x, bool) or not isinstance(x, (int, float, np.integer, np.floating)):
                raise ValueError(f'input {f.name}: a real number is required')
            if not math.isfinite(x):
                raise ValueError(f'input {f.name}: not finite ({x})')
            if x < 0:
                raise ValueError(f'input {f.name}: negative ({x}); project solver states before building Inputs')


# [E6] What a named transport experiment blocks (x = remaining fraction). A dynein block is NOT one switch for all motors.
def transport_controls(experiment, x):
    table = dict(retrograde_vacuoles_only=dict(u_ret_vac=x),              # the historical W_transport case of v2
                 dynein_retrograde=dict(u_ret_vac=x, u_ret_lys=x),
                 kinesin_anterograde_lysosomes=dict(u_ant_lys=x),
                 all_microtubule_transport=dict(u_ret_vac=x, u_ret_lys=x, u_ant_lys=x))
    if experiment not in table:
        raise ValueError('unknown transport experiment: ' + str(experiment))
    return table[experiment]


class Endolysosome:
    def __init__(self, p=None):
        self.p = p = p or EndolysosomeParameters()
        p.validate()
        J = p.J_total_per_s
        self.J_tip, self.J_soma = J * p.frac_tip, J * p.frac_soma
        share = 1. - p.frac_tip - p.frac_soma
        self.J_proc = J * share if share > EPS_FRACTION else 0.      # [E3] no roundoff-negative formation
        self.k_LE = 1. / (p.LE_fusion_min * MIN)
        self.k_tip = 1. / (p.tip_exit_min * MIN)
        veff = p.v_ret_um_s * (1. - p.pause_fraction)
        self.k_ret = p.f_ret_amphisome * veff / p.process_length_um
        self.k_retU = p.f_ret_unfused * veff / p.process_length_um
        self.k_in = 1. / (p.proximal_entry_min * MIN)
        self.k_fs = 1. / (p.tau_A_soma_h * HOUR)
        self.k_d = 1. / (p.tau_AL_h * HOUR)
        self.k_turn = 1. / (p.lysosome_lifetime_d * DAY)
        self.k_rep = 1. / (p.tau_repair_h * HOUR)
        self.k_retL = p.f_ret_lysosome * p.v_lys_um_s / p.process_length_um
        AP_t = self.J_tip / self.k_LE
        AM_t = self.J_tip / self.k_tip
        AP_p = self.J_proc / (self.k_LE + self.k_retU)
        A = self.J_tip + self.k_LE * AP_p
        U = self.k_retU * AP_p
        fa = p.acidified_fraction_at_soma
        if not A > 0:
            raise ValueError('no amphisome flux in the process: frac_tip and the process share cannot both be 0')
        if A <= fa * (A + U):
            raise ValueError(f'acidified_fraction_at_soma {fa} is unreachable: the unfused share allows at most '
                             f'{A / (A + U):.6g}')
        self.k_fp = fa * (A + U) * self.k_ret / (A - fa * (A + U))
        AM_p = A / (self.k_ret + self.k_fp)
        AMa_p = self.k_fp * AM_p / self.k_ret
        flux_n = self.k_ret * AM_p + U
        flux_a = self.k_ret * AMa_p
        Xn, Xa = flux_n / self.k_in, flux_a / self.k_in
        AVs = (self.J_soma + flux_n) / self.k_fs
        AL = (self.k_fs * AVs + flux_a) / self.k_d
        Ls = p.lysosomes_soma
        Lp = p.lysosome_density_axon_per_um * p.process_length_um
        phi_p = self.k_fp * AM_p
        self.k_ant = (self.k_retL * Lp + phi_p + self.k_turn * Lp) / Ls
        self.B = self.k_turn * (Ls + Lp)
        self.Ls_ref, self.Lp_ref = Ls, Lp
        kT = math.log(2.) / (p.T_half_h * HOUR)
        self.k_proc = p.shed_fraction * kT
        self.k_Tdeg = (1. - p.shed_fraction) * kT
        self.k_Q = math.log(2.) / (p.Q_half_h * HOUR)
        self.sigma_T = kT
        Q = self.k_proc / self.k_Q
        r = p.kcnq_recycled_fraction
        tauE = p.endosome_residence_min * MIN
        self.k_r, self.k_m = r / tauE, (1. - r) / tauE
        self.k_e0 = math.log(2.) / (p.kcnq_channel_half_h * HOUR) / (1. - r)
        self.k_LEd = 1. / (p.late_endosome_residence_min * MIN)
        self.k_Khyd = 1. / (p.kcnq_lysosome_hydrolysis_min * MIN)
        E = self.k_e0 * tauE
        LE = self.k_m * E / self.k_LEd
        self.D_ref = self.k_m * E
        y = np.zeros(len(STATE))
        y[:N_ORG] = [AP_t, AM_t, AP_p, AM_p, AMa_p, Xn, Xa, AVs, AL]
        y[IX['Lys_soma']], y[IX['Lys_proc']] = Ls, Lp
        y[IX['T']], y[IX['Q']] = 1., Q
        y[IX['K_surface']], y[IX['K_endosome']], y[IX['K_late']] = 1., E, LE
        y[IX['K_lys']] = self.D_ref / self.k_Khyd
        if not np.isfinite(y).all() or y.min() < 0:
            raise ValueError('reference state is not finite and non-negative')
        self.y_ref = y
        self.regime = p.regime()
        d = self.rhs(0., y, Inputs())[:NP]
        scale = np.maximum(abs(y[:NP]), 1.)
        free = [PHYSICAL.index(n) for n in ('Q', 'F')] if self.regime != 'stationary' else []
        res = abs(d) / scale
        res[free] = 0.
        self.closure_residual_per_s = float(res.max())
        if self.closure_residual_per_s > 1e-12:
            raise ValueError(f'reference not closed (max relative derivative {self.closure_residual_per_s:.3g} per s)')
        self.ref = self.observe(y, Inputs())

    # ---- TMEM106B action multipliers (all >= 0 for validated gains and T, F >= 0) ----
    def actions(self, T, F):
        p = self.p
        if not (math.isfinite(T) and math.isfinite(F)) or T < 0 or F < 0:
            raise FloatingPointError(f'TMEM106B amounts must be finite and non-negative (T={T}, F={F})')
        low = 1. - T if T < 1. else 0.
        high = 1. - 1. / T if T > 1. else 0.
        sat = F / (F + p.F_half) if F > 0 else 0.
        return dict(pi_AIS=1. - p.g_AIS * low, m_fus=1. - p.g_fusT * low,
                    m_mot=1. + p.g_mot_low * low - p.g_mot_high * high, m_num=1. + p.g_num * low,
                    m_V=1. - p.g_V_low * low - p.g_V_high * high, m_size=(T if T > 1. else 1.) ** p.g_size,
                    occupancy=p.g_F * sat, damage_per_s=p.g_LMP * p.damage_max_per_d / DAY * sat)

    def motility(self, u):
        """M2c: retrograde motility of autophagic vacuoles falls with lysosomal hydrolysis (Lee 2011)."""
        hyd = u.a * u.h
        return (1. - self.p.g_prot * (1. - hyd if hyd < 1. else 0.)) * u.u_ret_vac

    def fluxes(self, y, u):
        """Elementary fluxes (all >= 0) at state y (projected to >= 0, as the host law does) and inputs u."""
        y = np.asarray(y, float)
        if not np.isfinite(y).all():
            raise FloatingPointError('non-finite module state')
        p = self.p
        z = np.where(y > 0., y, 0.)
        AP_t, AM_t, AP_p, AM_p, AMa_p, Xn, Xa, AVs, AL = z[:N_ORG]
        Ls, Lp, Ld = z[IX['Lys_soma']], z[IX['Lys_proc']], z[IX['Lys_damaged']]
        T, Q, F = z[IX['T']], z[IX['Q']], z[IX['F']]
        S, E, LE, KL = z[IX['K_surface']], z[IX['K_endosome']], z[IX['K_late']], z[IX['K_lys']]
        act = self.actions(T, F)
        hyd = u.a * u.h
        form = ((1. + p.g_agg * u.e_agg / (1. + u.e_agg)) * u.form_rel
                * (1. + p.g_mTOR * (1. - u.m_rel if u.m_rel < 1. else 0.)) * u.u_form)
        mot = self.motility(u)
        free_s = Ls * (1. - act['occupancy']) / self.Ls_ref
        free_p = Lp / self.Lp_ref
        entry = self.k_in * act['pi_AIS'] * u.u_ret_vac
        x = u.cal_rel - 1. if u.cal_rel > 1. else 0.
        xn = x ** p.calp_hill
        k_cal = p.k_calp_max_per_s * xn / (xn + p.calp_half_rel ** p.calp_hill) * u.u_dyn
        f = dict(
            form_tip=self.J_tip * form, form_proc=self.J_proc * form, form_soma=self.J_soma * form,
            le_tip=self.k_LE * u.u_LE * AP_t, le_proc=self.k_LE * u.u_LE * AP_p,
            exit_tip=self.k_tip * u.u_ret_vac * AM_t,
            ret_unfused=self.k_retU * mot * AP_p, ret_nonacid=self.k_ret * mot * AM_p, ret_acid=self.k_ret * mot * AMa_p,
            fus_proc=self.k_fp * free_p * act['m_fus'] * u.fusion * AM_p,
            entry_nonacid=entry * Xn, entry_acid=entry * Xa,
            fus_soma=self.k_fs * free_s * act['m_fus'] * u.fusion * AVs,
            digest_AL=self.k_d * hyd * AL,
            lys_biogenesis=self.B, lys_turn_soma=self.k_turn * act['m_num'] * Ls,
            lys_turn_proc=self.k_turn * act['m_num'] * Lp,
            lys_ant=self.k_ant * u.pos * act['m_mot'] * u.u_ant_lys * Ls,
            lys_back=self.k_retL * act['m_mot'] * act['pi_AIS'] * u.u_ret_lys * Lp,
            lys_damage=act['damage_per_s'] * Ls, lys_lysophagy=self.k_rep * Ld,
            T_synth=self.sigma_T * u.synth_T * (1. + p.g_TDP * (1. - u.tdp_rel if u.tdp_rel < 1. else 0.)),
            T_degraded=self.k_Tdeg * hyd * T, T_shed=self.k_proc * hyd * T, Q_degraded=self.k_Q * hyd * Q,
            F_nucleation=p.k_nuc_per_d / DAY * Q, F_elongation=p.k_el_per_d / DAY * Q * F,
            K_delivery=self.D_ref * u.golgi_rel, K_endocytosis=self.k_e0 * u.u_dyn * S, K_calpain=k_cal * S,
            K_recycle=self.k_r * E, K_mature=self.k_m * E,
            K_to_lysosome=self.k_LEd * free_s * u.u_LE_lys * LE,      # [E5] needs a free lysosome, not hydrolysis
            K_hydrolysis=self.k_Khyd * hyd * KL)                      # [E5] obeys a x h
        return f

    def rhs(self, t, y, u):
        """State equations written out by hand; ROUTES is NOT used here, so flux_balance() is an independent check."""
        f = self.fluxes(y, u)
        d = np.zeros(len(STATE))
        d[IX['AP_tip']] = f['form_tip'] - f['le_tip']
        d[IX['AM_tip']] = f['le_tip'] - f['exit_tip']
        d[IX['AP_proc']] = f['form_proc'] - f['le_proc'] - f['ret_unfused']
        d[IX['AM_proc']] = f['exit_tip'] + f['le_proc'] - f['ret_nonacid'] - f['fus_proc']
        d[IX['AMa_proc']] = f['fus_proc'] - f['ret_acid']
        d[IX['Xn']] = f['ret_nonacid'] + f['ret_unfused'] - f['entry_nonacid']
        d[IX['Xa']] = f['ret_acid'] - f['entry_acid']
        d[IX['AV_soma']] = f['form_soma'] + f['entry_nonacid'] - f['fus_soma']
        d[IX['AL_soma']] = f['fus_soma'] + f['entry_acid'] - f['digest_AL']
        d[IX['Lys_soma']] = (f['lys_biogenesis'] - f['lys_turn_soma'] - f['lys_ant'] + f['lys_back'] - f['fus_soma']
                             + f['digest_AL'] - f['lys_damage'])
        d[IX['Lys_proc']] = f['lys_ant'] - f['lys_back'] - f['fus_proc'] - f['lys_turn_proc']
        d[IX['Lys_damaged']] = f['lys_damage'] - f['lys_lysophagy']
        d[IX['T']] = f['T_synth'] - f['T_degraded'] - f['T_shed']
        d[IX['Q']] = f['T_shed'] - f['Q_degraded'] - f['F_nucleation'] - f['F_elongation']
        d[IX['F']] = f['F_nucleation'] + f['F_elongation']
        d[IX['K_surface']] = f['K_delivery'] - f['K_endocytosis'] - f['K_calpain'] + f['K_recycle']
        d[IX['K_endosome']] = f['K_endocytosis'] - f['K_recycle'] - f['K_mature']
        d[IX['K_late']] = f['K_mature'] + f['K_calpain'] - f['K_to_lysosome']
        d[IX['K_lys']] = f['K_to_lysosome'] - f['K_hydrolysis']
        for j, name in enumerate(FLUXES):
            d[NP + j] = f[name]
        return d

    # ---- [E1] early factor for the host's aggregate clearance ----
    def aggregate_availability(self, y):
        """Free somatic lysosomes / reference x TMEM106B fusion factor. Dimensionless, >= 0, 1 at the reference.

        It does NOT contain the schedule's fusion support: the host forms
            E_new = fusion_schedule * E_conn * aggregate_availability
        and passes the same fusion_schedule to this module as Inputs.fusion, so the schedule is counted exactly once.
        """
        y = np.asarray(y, float)
        if not np.isfinite(y).all():
            raise FloatingPointError('non-finite module state')
        z = np.where(y > 0., y, 0.)
        act = self.actions(z[IX['T']], z[IX['F']])
        return float(z[IX['Lys_soma']] * (1. - act['occupancy']) / self.Ls_ref * act['m_fus'])

    # ---- observers ----
    def lysosome_populations(self, y):
        """[E10] Separate populations (counts per cell). 'lysosomes_soma' of the parameters is the FREE somatic pool."""
        z = np.where(np.asarray(y, float) > 0., y, 0.)
        occ = self.actions(z[IX['T']], z[IX['F']])['occupancy']
        Ls = z[IX['Lys_soma']]
        pop = dict(free_soma=Ls * (1. - occ), fibril_occupied_soma=Ls * occ, in_autolysosomes_soma=z[IX['AL_soma']],
                   in_acidified_vacuoles_in_transit=z[IX['AMa_proc']] + z[IX['Xa']], free_process=z[IX['Lys_proc']],
                   damaged=z[IX['Lys_damaged']])
        pop['lysosome_equivalents_total'] = sum(pop.values())
        pop['acidified_compartments_soma'] = Ls + z[IX['AL_soma']]      # excludes damaged (leaky) lysosomes
        return {k: float(v) for k, v in pop.items()}

    def lc3(self, y, weights=None):
        """[E7] LC3 observers. A relocation or a fusion without digestion changes none of the totals.

        count_all        all LC3-carrying vacuoles of the cell (9 pools): counting puncta in the whole cell.
        nonacidified     vacuoles not yet fused with a lysosome: GFP+RFP+ in a tandem reporter.
        acidified        vacuoles fused with a lysosome (AMa_proc, Xa, AL_soma): RFP-only in a tandem reporter.
        mass             sum of weight x pool, an explicit model of the LC3-II immunoblot signal; the default weight 1
                         for every pool means "equal LC3-II per vacuole until the autolysosome is digested" (assumption).
        """
        z = np.where(np.asarray(y, float) > 0., y, 0.)
        v = {n: float(z[IX[n]]) for n in VACUOLES}
        w = {n: 1. for n in VACUOLES}
        if weights:
            unknown = set(weights) - set(VACUOLES)
            if unknown or any((not math.isfinite(x)) or x < 0 for x in weights.values()):
                raise ValueError('LC3 weights: known vacuole pools and finite non-negative numbers only')
            w.update(weights)
        acid = ('AMa_proc', 'Xa', 'AL_soma')
        return dict(count_all=sum(v.values()), acidified=sum(v[n] for n in acid),
                    nonacidified=sum(v[n] for n in VACUOLES if n not in acid),
                    tip=v['AP_tip'] + v['AM_tip'], process=v['AP_proc'] + v['AM_proc'] + v['AMa_proc'],
                    proximal=v['Xn'] + v['Xa'], soma=v['AV_soma'] + v['AL_soma'],
                    mass=sum(w[n] * v[n] for n in VACUOLES),
                    LC3_proxy_v2_legacy=sum(v[n] for n in ('AP_tip', 'AM_tip', 'AP_proc', 'AM_proc', 'Xn', 'AV_soma'))
                    + v['AL_soma'])

    def observe(self, y, u):
        """Outputs. Ratios are NaN when their denominator pool is empty (listed in UNDEFINED_WHEN_EMPTY)."""
        f = self.fluxes(y, u)
        z = np.where(np.asarray(y, float) > 0., y, 0.)
        act = self.actions(z[IX['T']], z[IX['F']])
        nan = float('nan')
        axon = z[[2, 3, 4]].sum()
        retro = f['ret_unfused'] + f['ret_nonacid'] + f['ret_acid']
        out = dict(self.lc3(y))
        out.update({'lysosomes_' + k: v for k, v in self.lysosome_populations(y).items()})
        out.update(
            aggregate_availability=self.aggregate_availability(y),
            free_lysosome_factor_soma=z[IX['Lys_soma']] * (1. - act['occupancy']) / self.Ls_ref,
            free_lysosome_factor_proc=z[IX['Lys_proc']] / self.Lp_ref,
            AV_axon_per_100um=axon / self.p.process_length_um * 100.,
            acidified_fraction_proximal=z[6] / (z[5] + z[6]) if z[5] + z[6] > 0 else nan,
            AL_to_free_lysosomes_soma=(z[8] / (z[IX['Lys_soma']] * (1. - act['occupancy']))
                                       if z[IX['Lys_soma']] * (1. - act['occupancy']) > 0 else nan),
            unfused_soma_to_AL=z[7] / z[8] if z[8] > 0 else nan,
            soma_entry_per_s=f['entry_nonacid'] + f['entry_acid'], retrograde_vacuole_flux_per_s=retro,
            lysosome_return_free_per_s=f['lys_back'], lysosome_return_in_vacuoles_per_s=f['entry_acid'],
            AL_degradation_per_s=f['digest_AL'], K_to_lysosome_per_s=f['K_to_lysosome'],
            K_hydrolysis_per_s=f['K_hydrolysis'],
            K_surface=z[IX['K_surface']], K_endosome=z[IX['K_endosome']], K_late=z[IX['K_late']], K_lys=z[IX['K_lys']],
            T=z[IX['T']], Q=z[IX['Q']], F=z[IX['F']],
            # outputs only: not fed back anywhere and not verified as a feedback (see reply, E10)
            m_V=act['m_V'], m_size=act['m_size'], pi_AIS=act['pi_AIS'], m_fus=act['m_fus'], m_mot=act['m_mot'])
        return {k: float(v) for k, v in out.items()}


UNDEFINED_WHEN_EMPTY = ('acidified_fraction_proximal', 'AL_to_free_lysosomes_soma', 'unfused_soma_to_AL')


# ---- [E4] independent checks ----
def class_sums():
    """Conserved classes against ROUTES: for every flux the change of each class total must equal the declared one."""
    bad = []
    for cname, (members, allowed) in CLASSES.items():
        for f in FLUXES:
            got = sum(c for s, c in ROUTES[f].items() if s in members)
            if got != allowed.get(f, 0):
                bad.append((cname, f, got, allowed.get(f, 0)))
    return bad


def flux_balance_point(d):
    """Residual of d(state) - S d(ledger) for one derivative vector, per physical state (absolute, per s)."""
    d = np.asarray(d, float)
    return d[:NP] - S_MATRIX @ d[NP:]


def flux_balance(y, y0):
    """Per-state balance along a trajectory: (y - y0)[state] - S (y - y0)[ledgers], relative to each state's scale.

    Returns the worst relative residual of every physical state, the smallest ledger increment (irreversible fluxes
    must never run backwards) and the smallest physical state.
    """
    y, y0 = np.atleast_2d(np.asarray(y, float)), np.asarray(y0, float)
    if not np.isfinite(y).all():
        raise FloatingPointError('non-finite trajectory')
    dy = y - y0
    res = dy[:, :NP] - dy[:, NP:] @ S_MATRIX.T
    turnover = abs(dy[:, NP:]) @ abs(S_MATRIX.T)
    scale = np.maximum(np.maximum(abs(y0[:NP]), 1.), turnover.max(0))
    per_state = {n: float(np.max(abs(res[:, i])) / scale[i]) for i, n in enumerate(PHYSICAL)}
    absolute = {n: float(np.max(abs(res[:, i]))) for i, n in enumerate(PHYSICAL)}
    steps = np.diff(np.vstack([y0[NP:], y[:, NP:]]), axis=0)
    return dict(per_state_rel=per_state, per_state_abs=absolute, worst_rel=max(per_state.values()),
                min_ledger_increment=float(steps.min()) if steps.size else 0.,
                min_ledger_value_change=float(dy[:, NP:].min()), min_physical_state=float(y[:, :NP].min()))


def describe():
    return dict(version=VERSION, physical=list(PHYSICAL), ledgers=list(LEDGERS), units=UNITS, routes=ROUTES,
                classes={k: dict(members=list(m), allowed=a) for k, (m, a) in CLASSES.items()},
                host_signals=list(HOST_SIGNALS), controls=list(CONTROLS), parameters=asdict(EndolysosomeParameters()))
