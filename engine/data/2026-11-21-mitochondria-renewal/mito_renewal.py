"""[claude] 2026-11-21. N06.2.4 standalone candidate: mitochondrial renewal and quality.

Soma, process and terminal each hold a mitochondrial protein mass split into
functional (H), damaged in-network (D), segregated after asymmetric fission
(SH collateral functional, SD damaged), and engulfed awaiting the lysosome (A),
plus organelle counts for the network (n) and the segregated units (nS).
One somatic state B is the lagged biogenesis drive.

Units: mass in zmol of amino-acid residues (1 zmol = 1 uM*um^3 = 602.214 molecules),
counts in organelles, time in seconds, volumes in um^3, concentrations in uM.

The module NEVER debits ATP, GTP or amino acids.  It returns requests and return
flows with an owner label; the host pays each flow once and passes back a
biogenesis grant in [0, 1].  Capacity is a multiplier for an existing,
substrate-limited OXPHOS flux of the host: it cannot create ATP by itself.

Not a calibrated human motor-neuron model.  Every number is either a cited
measurement in another system or an explicit scenario; see assumptions.json.
"""
from dataclasses import dataclass, asdict, replace
import numpy as np
from scipy.optimize import least_squares, root

SIDES = ('soma', 'process', 'terminal')
POOLS = ('H', 'D', 'SH', 'SD', 'A', 'n', 'nS')
NP = len(POOLS)
MASS_POOLS = (0, 1, 2, 3, 4)
LEDGERS = ('biogenesis_residues', 'proteolysis_residues', 'lysosome_delivery_residues',
           'damage_formed_residues', 'aa_return_residues', 'ATP_request_zmol',
           'GTP_request_zmol', 'translation_ATP_info_zmol', 'translation_GTP_info_zmol',
           'net_transport_in_residues')
NL = len(LEDGERS)
NSTATE = 3 * NP + 1
NTOTAL = NSTATE + 3 * NL
NAMES = tuple(f'mito_{s}_{p}' for s in SIDES for p in POOLS) + ('mito_biogenesis_drive',) \
    + tuple(f'mito_{s}_ledger_{k}' for s in SIDES for k in LEDGERS)
ZMOL = 602.214076
DAY = 86400.
HOUR = 3600.
TINY = 1e-300

# Who pays each flow when the candidate is connected (plan IDs of the neuron plan).
OWNERS = {
    'biogenesis_residues': 'N09.1.2 amino-acid pool: one residue per residue, debited once by the host',
    'translation_ATP_info': 'N09.1.2 translation: already paid there if synthesis is routed through it; '
                            'informational, never add to ATP_request',
    'translation_GTP_info': 'N09.1.2 translation: same rule as translation_ATP_info',
    'ATP_request': 'N06.2.2 ATP ledger: import + matrix proteolysis + engulfment + motor transport; new flows',
    'GTP_request': 'N09.1.2 GTP pool: fission and fusion GTPases; new flow',
    'aa_return': 'N09.1.3 cytosolic amino-acid return from matrix proteolysis',
    'lysosome_delivery': 'N11.1.1 lysosomal peptide queue: the host lysosome releases amino acids, '
                         'the module does not return them a second time',
    'capacity_factor': 'N06.2.1/N06.2.3 multiplier of the existing ETC/OXPHOS capacity; no ATP source',
}


@dataclass(frozen=True)
class MitoRenewalParameters:
    enabled: bool = True
    # --- geometry and scale: owned by the host geometry (N03.1.1) ---
    volume_um3: tuple = (1451.05, 4.736, 1.0)
    process_length_um: float = 100.
    organelle_target: tuple = (725.5, 12.9, 1.0)
    organelle_volume_um3: float = 0.1
    residue_conc_uM: float = 2.7e6
    # --- ageing / damage ---
    protein_half_life_d: float = 5.28
    oxidative_gain: float = 1.
    flux_gain: float = 0.5
    calcium_damage_per_d: float = 0.5
    calcium_half_uM: float = 1.
    calcium_hill: float = 2.
    capacity_drag: float = 0.5
    ros_feedback: float = 1.
    # --- removal inside the organelle ---
    proteolysis_per_d: float = 1.
    proteolysis_aa_yield: float = 0.9
    # --- fission / fusion / segregation ---
    fission_per_h: float = 0.5
    fission_size_exponent: float = 1.
    fusion_per_h: float = 0.16
    segregation_max: float = 0.1
    segregation_half_fraction: float = 0.1
    sorting_damaged: float = 0.5
    sorting_collateral: float = 0.1
    refusion_selectivity: float = 0.2
    # --- mitophagy ---
    engulfment_per_h: float = 1.
    distal_engulfment_factor: float = 0.05
    lysosome_per_d: float = 1.
    distal_lysosome_factor: float = 0.1
    # --- transport through the process ---
    speed_anterograde_um_s: float = 0.6
    speed_retrograde_um_s: float = 0.7
    motile_fraction: float = 0.2
    flux_ratio_anterograde_retrograde: float = 2.1
    damaged_anterograde_factor: float = 0.5
    damaged_retrograde_factor: float = 1.5
    autophagosome_motile_fraction: float = 0.5
    # --- biogenesis ---
    local_biogenesis_fraction: tuple = (1., 0.1, 0.1)
    biogenesis_lag_h: float = 24.
    biogenesis_mass_gain: float = 2.
    biogenesis_energy_gain: float = 1.
    biogenesis_max_drive: float = 3.
    # --- energy gate of ATP-dependent steps ---
    ATP_reference_uM: float = 2700.
    ATP_half_uM: float = 300.
    # --- prices (requests only; the host pays) ---
    import_ATP_per_residue: float = 1.
    proteolysis_ATP_per_residue: float = 0.2
    engulfment_ATP_per_residue: float = 0.05
    fission_GTP_per_event: float = 100.
    fusion_GTP_per_event: float = 100.
    motors_per_organelle: float = 2.
    motor_ATP_per_um: float = 125.
    translation_ATP_per_residue: float = 1.
    translation_GTP_per_residue: float = 2.

    def check(self):
        d = asdict(self)
        for k, v in d.items():
            a = np.atleast_1d(np.asarray(v, float))
            if not np.isfinite(a).all() or (a < 0).any():
                raise ValueError(f'Invalid mitochondrial renewal parameter {k}={v}')
        for k in ('volume_um3', 'organelle_target', 'local_biogenesis_fraction'):
            if len(d[k]) != 3:
                raise ValueError(f'{k} needs three compartments')
        positive = ('process_length_um', 'organelle_volume_um3', 'residue_conc_uM', 'protein_half_life_d',
                    'fission_per_h', 'fusion_per_h', 'segregation_half_fraction', 'engulfment_per_h',
                    'lysosome_per_d', 'speed_anterograde_um_s', 'speed_retrograde_um_s', 'motile_fraction',
                    'flux_ratio_anterograde_retrograde', 'biogenesis_lag_h', 'biogenesis_max_drive',
                    'ATP_reference_uM', 'ATP_half_uM', 'calcium_half_uM', 'proteolysis_per_d')
        for k in positive:
            if d[k] <= 0:
                raise ValueError(f'{k} must be positive')
        if min(d['volume_um3']) <= 0 or min(d['organelle_target']) <= 0:
            raise ValueError('volumes and organelle targets must be positive')
        for k in ('capacity_drag', 'proteolysis_aa_yield', 'segregation_max', 'sorting_damaged',
                  'sorting_collateral', 'refusion_selectivity', 'motile_fraction',
                  'autophagosome_motile_fraction', 'distal_engulfment_factor', 'distal_lysosome_factor'):
            if d[k] > 1:
                raise ValueError(f'{k} is a fraction')
        return self


# Low / default / high used by the sensitivity screen.  These are scenario grids,
# not measured intervals of healthy human motor neurons.
RANGES = dict(
    protein_half_life_d=[3.22, 5.28, 7.54, 25.7],
    oxidative_gain=[0., 1., 3.], flux_gain=[0., .5, 2.],
    calcium_damage_per_d=[0., .5, 5.], calcium_half_uM=[.5, 1., 2.],
    capacity_drag=[0., .5, 1.], ros_feedback=[0., 1., 3.],
    proteolysis_per_d=[.3, 1., 3.], proteolysis_aa_yield=[.5, .9, 1.],
    fission_per_h=[.16, .5, .96], fission_size_exponent=[0., 1., 2.], fusion_per_h=[.05, .16, .5],
    segregation_max=[.03, .1, .3], segregation_half_fraction=[.03, .1, .3],
    sorting_damaged=[.2, .5, .9], sorting_collateral=[0., .1, .3], refusion_selectivity=[0., .2, 1.],
    engulfment_per_h=[.3, 1., 3.], distal_engulfment_factor=[.05, .3, 1.],
    lysosome_per_d=[1. / 3., 1., 4.], distal_lysosome_factor=[0., .1, 1.],
    speed_anterograde_um_s=[.25, .6, 1.], speed_retrograde_um_s=[.25, .7, 1.4],
    motile_fraction=[.1, .2, .4], flux_ratio_anterograde_retrograde=[1.3, 2.1, 2.7],
    damaged_anterograde_factor=[0., .5, 1.], damaged_retrograde_factor=[1., 1.5, 3.],
    autophagosome_motile_fraction=[.2, .5, .9],
    local_biogenesis_fraction_distal=[.05, .1, .3],
    biogenesis_lag_h=[6., 24., 72.], biogenesis_mass_gain=[0., 2., 10.],
    biogenesis_energy_gain=[0., 1., 5.], biogenesis_max_drive=[1.5, 3., 5.],
    ATP_half_uM=[100., 300., 1000.],
    organelle_volume_um3=[.05, .1, .3], residue_conc_uM=[1.8e6, 2.7e6, 3.6e6],
    import_ATP_per_residue=[0., 1., 3.], proteolysis_ATP_per_residue=[0., .2, 2.],
    engulfment_ATP_per_residue=[0., .05, .5], fission_GTP_per_event=[10., 100., 1000.],
    fusion_GTP_per_event=[10., 100., 1000.], motors_per_organelle=[1., 2., 8.],
)


def with_distal_biogenesis(p, value):
    return replace(p, local_biogenesis_fraction=(1., float(value), float(value)))


@dataclass(frozen=True)
class Inputs:
    """Host signals, one value per compartment (soma, process, terminal)."""
    ATP_uM: tuple = (2700., 2700., 2700.)
    oxidative_load: tuple = (1., 1., 1.)       # relative to the resting host state
    respiratory_flux: tuple = (1., 1., 1.)     # relative to the resting host state
    calcium_uM: tuple = (.1, .1, .1)
    energy_stress: tuple = (0., 0., 0.)        # >= 0, zero at rest
    transport_support: tuple = (1., 1., 1.)    # 0..1 from the host transport block
    lysosome_support: tuple = (1., 1., 1.)     # 0..1 from the host lysosome block
    gtp_support: tuple = (1., 1., 1.)          # 0..1 GTP availability for the fission/fusion GTPases

    def arrays(self):
        return tuple(np.asarray(getattr(self, k), float) for k in
                     ('ATP_uM', 'oxidative_load', 'respiratory_flux', 'calcium_uM',
                      'energy_stress', 'transport_support', 'lysosome_support', 'gtp_support'))


REST = Inputs()
FULL_GRANT = np.ones(3)


@dataclass(frozen=True)
class Reference:
    """Derived constants of one parameter set: resting steady state and closures."""
    k_damage_s: float
    biogenesis_ref_zmol_s: float
    k_export_s: float
    k_return_terminal_s: float
    n_ref: tuple
    M_ref: tuple
    state: tuple
    functional_ref: tuple
    residual: float
    solution: tuple
    feasible: bool
    summary: dict


def reference_mass(p):
    return np.asarray(p.organelle_target, float) * p.organelle_volume_um3 * p.residue_conc_uM


def _rates(p):
    f = p.motile_fraction
    va, vr, ratio = p.speed_anterograde_um_s, p.speed_retrograde_um_s, p.flux_ratio_anterograde_retrograde
    fa = ratio * vr * f / (va + ratio * vr)
    fr = f - fa
    L = p.process_length_um
    return dict(k_ant=fa * va / L, k_ret=fr * vr / L, fa=fa, fr=fr,
                k_auto=p.autophagosome_motile_fraction * vr / L,
                k_prot=p.proteolysis_per_d / DAY, k_fis=p.fission_per_h / HOUR, k_fus=p.fusion_per_h / HOUR,
                k_eng=p.engulfment_per_h / HOUR * np.array([1., p.distal_engulfment_factor, p.distal_engulfment_factor]),
                k_lys=p.lysosome_per_d / DAY * np.array([1., p.distal_lysosome_factor, p.distal_lysosome_factor]),
                k_ca=p.calcium_damage_per_d / DAY)


def energy_gate(p, atp):
    a = np.maximum(np.asarray(atp, float), 0.)
    return (a / (p.ATP_half_uM + a)) / (p.ATP_reference_uM / (p.ATP_half_uM + p.ATP_reference_uM))


def _split(y):
    z = np.asarray(y[:3 * NP], float).reshape(3, NP)
    return tuple(z[:, i] for i in range(NP)) + (float(y[3 * NP]),)


def functional(p, H, D):
    net = H + D
    phi = D / np.maximum(net, TINY)
    return H * (1. - p.capacity_drag * phi), phi


def flows(y, inputs, grants, p, c):
    """All fluxes at one instant.  c carries k_damage_s, biogenesis_ref_zmol_s,
    k_export_s, k_return_terminal_s, n_ref, M_ref, functional_ref (Reference or dict)."""
    get = (lambda k: getattr(c, k)) if isinstance(c, Reference) else c.__getitem__
    H, D, SH, SD, A, n, nS, B = _split(y)
    atp, ox, flux, ca, stress, tsup, lsup, gsup = inputs.arrays() if isinstance(inputs, Inputs) else inputs
    grants = np.asarray(grants, float)
    r = _rates(p)
    M_ref = np.asarray(get('M_ref'), float)
    n_ref = np.asarray(get('n_ref'), float)
    E = energy_gate(p, atp)
    T = E * np.clip(tsup, 0., 1.)
    net = H + D
    phi = D / np.maximum(net, TINY)
    hill = np.maximum(ca, 0.) ** p.calcium_hill
    k_dam = get('k_damage_s') * np.maximum(0., 1. + p.oxidative_gain * (ox - 1.) + p.flux_gain * (flux - 1.)) \
        + r['k_ca'] * hill / (p.calcium_half_uM ** p.calcium_hill + hill)
    r_dam = k_dam * H
    r_prot = r['k_prot'] * E * D
    m_org = p.organelle_volume_um3 * p.residue_conc_uM
    size = net / np.maximum(n, TINY) / m_org
    G = np.clip(gsup, 0., 1.)
    k_fis = r['k_fis'] * G * np.maximum(size, 0.) ** p.fission_size_exponent
    q = p.segregation_max * phi / (p.segregation_half_fraction + phi)
    fission_events = k_fis * n
    r_segD = q * p.sorting_damaged * k_fis * D
    r_segH = q * p.sorting_collateral * k_fis * H
    dens = n / n_ref
    fusion_events = r['k_fus'] * G * n * dens
    k_ref = p.refusion_selectivity * r['k_fus'] * G * dens
    r_refH, r_refD, refusion_events = k_ref * SH, k_ref * SD, k_ref * nS
    k_eng = r['k_eng'] * E
    r_engH, r_engD, engulf_events = k_eng * SH, k_eng * SD, k_eng * nS
    r_lys = r['k_lys'] * E * np.clip(lsup, 0., 1.) * A
    alpha = np.asarray(p.local_biogenesis_fraction, float)
    # synthesis and import need ATP where they happen: no biogenesis without energy
    bio_request = get('biogenesis_ref_zmol_s') / M_ref[0] * alpha * M_ref * max(B, 0.) * E
    bio = bio_request * np.clip(grants, 0., 1.)
    # transport: soma <-> process <-> terminal, charged to the source compartment
    ka, kr, kx, kt, kA = r['k_ant'], r['k_ret'], get('k_export_s'), get('k_return_terminal_s'), r['k_auto']
    da, dr = p.damaged_anterograde_factor, p.damaged_retrograde_factor
    out_H = np.array([kx * T[0] * H[0], (ka + kr) * T[1] * H[1], kt * T[2] * H[2]])
    out_D = np.array([kx * T[0] * da * D[0], (ka * da + kr * dr) * T[1] * D[1], kt * T[2] * dr * D[2]])
    in_H = np.array([kr * T[1] * H[1], kx * T[0] * H[0] + kt * T[2] * H[2], ka * T[1] * H[1]])
    in_D = np.array([kr * dr * T[1] * D[1], kx * T[0] * da * D[0] + kt * T[2] * dr * D[2], ka * da * T[1] * D[1]])
    per = n / np.maximum(net, TINY)        # organelles per unit network mass in each source
    tr_H, tr_D = in_H - out_H, in_D - out_D
    out_n = (out_H + out_D) * per
    in_n = np.array([(kr * T[1] * H[1] + kr * dr * T[1] * D[1]) * per[1],
                     (kx * T[0] * H[0] + kx * T[0] * da * D[0]) * per[0]
                     + (kt * T[2] * H[2] + kt * T[2] * dr * D[2]) * per[2],
                     (ka * T[1] * H[1] + ka * da * T[1] * D[1]) * per[1]])
    tr_n = in_n - out_n
    out_A = np.array([0., kA * T[1] * A[1], kA * T[2] * A[2]])
    in_A = np.array([kA * T[1] * A[1], kA * T[2] * A[2], 0.])
    tr_A = in_A - out_A
    # derivatives
    dH = bio - r_dam - r_segH + r_refH + tr_H
    dD = r_dam - r_prot - r_segD + r_refD + tr_D
    dSH = r_segH - r_refH - r_engH
    dSD = r_segD - r_refD - r_engD
    dA = r_engH + r_engD - r_lys + tr_A
    dn = (1. - q) * fission_events - fusion_events + tr_n
    dnS = q * fission_events - refusion_events - engulf_events
    F, _ = functional(p, H, D)
    F_ref = np.asarray(get('functional_ref'), float)
    deficit = 1. - F.sum() / F_ref.sum() if F_ref.sum() > 0 else 0.
    B_target = float(np.clip(1. + p.biogenesis_mass_gain * deficit + p.biogenesis_energy_gain * max(stress[0], 0.),
                             0., p.biogenesis_max_drive))
    dB = (B_target - B) / (p.biogenesis_lag_h * HOUR)
    # requests: molecules/s -> zmol/s where needed
    step_rate = 0.5 * (p.speed_anterograde_um_s + p.speed_retrograde_um_s) * p.motor_ATP_per_um
    motor = np.zeros(3)
    motor[1] = (n[1] * p.motile_fraction + A[1] / m_org * p.autophagosome_motile_fraction) \
        * T[1] * p.motors_per_organelle * step_rate / ZMOL
    atp_parts = dict(import_ATP=p.import_ATP_per_residue * bio,
                     proteolysis_ATP=p.proteolysis_ATP_per_residue * r_prot,
                     engulfment_ATP=p.engulfment_ATP_per_residue * (r_engH + r_engD),
                     transport_ATP=motor)
    gtp = (p.fission_GTP_per_event * fission_events
           + p.fusion_GTP_per_event * (fusion_events + refusion_events)) / ZMOL
    return dict(
        d=np.concatenate([np.stack([dH, dD, dSH, dSD, dA, dn, dnS], axis=1).ravel(), [dB]]),
        biogenesis_request=bio_request, biogenesis=bio, damage=r_dam, proteolysis=r_prot,
        lysosome_delivery=r_lys, aa_return=p.proteolysis_aa_yield * r_prot,
        segregation=r_segH + r_segD, refusion=r_refH + r_refD, engulfment=r_engH + r_engD,
        fission_events=fission_events, fusion_events=fusion_events + refusion_events,
        transport_mass=tr_H + tr_D + tr_A, transport_count=tr_n,
        anterograde_count=np.array([out_n[0], (ka * T[1] * (H[1] + da * D[1])) * per[1], 0.]),
        retrograde_count=np.array([0., (kr * T[1] * (H[1] + dr * D[1])) * per[1], out_n[2]]),
        ATP_parts=atp_parts, ATP_request=sum(atp_parts.values()), GTP_request=gtp,
        translation_ATP_info=p.translation_ATP_per_residue * bio,
        translation_GTP_info=p.translation_GTP_per_residue * bio,
        k_damage=k_dam, segregation_probability=q, drive_target=B_target, energy_gate=E)


def pack(f):
    """Derivative of the NTOTAL vector (states then cumulative ledgers) from one flows() result."""
    out = np.zeros(NTOTAL)
    out[:NSTATE] = f['d']
    led = np.stack([f['biogenesis'], f['proteolysis'], f['lysosome_delivery'], f['damage'], f['aa_return'],
                    f['ATP_request'], f['GTP_request'], f['translation_ATP_info'], f['translation_GTP_info'],
                    f['transport_mass']], axis=1)
    out[NSTATE:] = led.ravel()
    return out


def rhs(t, y, inputs, grants, p, ref):
    """Time derivative of the NTOTAL vector.  A disabled module does nothing."""
    if not p.enabled:
        return np.zeros(NTOTAL)
    return pack(flows(y, inputs, grants, p, ref))


def prepare(p, x0=None, rest=None):
    """Resting steady state with the network mass and organelle number at their
    targets.  Solves for the damage rate (so that the mean residence time of a
    residue equals the measured protein half-life / ln 2), the somatic
    biogenesis rate, the soma export and terminal return rate constants and
    the fusion encounter scale.  These are closures, not fitted human data."""
    p.check()
    M = reference_mass(p)
    nt = np.asarray(p.organelle_target, float)
    target_tau = p.protein_half_life_d * DAY / np.log(2.)
    k0 = 1. / target_tau
    r = _rates(p)
    # [claude] 2026-11-28 candidate (M2): explicit resting inputs; None keeps the module default REST.
    inputs = (REST if rest is None else rest).arrays()

    def unpack(x):
        e = np.exp(x)
        const = dict(k_damage_s=e[0], biogenesis_ref_zmol_s=e[1], k_export_s=e[2],
                     k_return_terminal_s=e[3], n_ref=e[4:7], M_ref=M, functional_ref=M)
        z = np.zeros((3, NP))
        z[:, 0:5] = e[7:22].reshape(3, 5) * M[:, None]
        z[:, 5] = nt
        z[:, 6] = e[22:25] * nt
        return const, np.concatenate([z.ravel(), [1.]])

    def residual(x):
        const, y = unpack(x)
        f = flows(y, inputs, FULL_GRANT, p, const)
        d = f['d'][:3 * NP].reshape(3, NP)
        res = []
        for i in range(3):
            res += list(d[i, 0:5] / (M[i] * k0))
            res += [d[i, 5] / (nt[i] * k0), d[i, 6] / (nt[i] * k0)]
        z = y[:3 * NP].reshape(3, NP)
        res += list((z[:, 0] + z[:, 1]) / M - 1.)
        removal = (f['proteolysis'] + f['lysosome_delivery']).sum()
        res.append(z[:, :5].sum() / max(removal, TINY) / target_tau - 1.)
        return np.asarray(res)

    if x0 is None:
        guess_state = np.tile(np.log([.9, .1, 1e-3, 1e-3, 1e-2]), 3)
        x0 = np.concatenate([np.log([k0, k0 * M[0], r['k_ant'] * M[1] / M[0], r['k_ant'] * M[1] / M[2]]),
                             np.log(nt * r['k_fus'] / r['k_fis']), guess_state, np.log([1e-2] * 3)])
    x0 = np.clip(np.array(x0, float), -80., 40.)
    best_x, best_r = x0, np.inf
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        try:
            sol = root(residual, x0, method='hybr', tol=1e-13)
            if np.isfinite(sol.fun).all():
                best_x, best_r = sol.x, float(np.max(np.abs(sol.fun)))
        except (FloatingPointError, ValueError):
            pass
        if not best_r < 1e-9:
            for scale in (1., .3, 3.):
                start = np.array(x0, float)
                start[7:22] += np.log(scale) * np.tile([0., 1., 1., 1., 1.], 3)
                sol = least_squares(residual, start, method='trf', x_scale='jac', bounds=(-80., 40.),
                                    xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
                r_now = float(np.max(np.abs(sol.fun)))
                if r_now < best_r:
                    best_x, best_r = sol.x, r_now
                if best_r < 1e-9:
                    break
    const, y = unpack(best_x)
    z = y[:3 * NP].reshape(3, NP)
    F, phi = functional(p, z[:, 0], z[:, 1])
    const['functional_ref'] = F
    f = flows(y, inputs, FULL_GRANT, p, const)
    res = float(np.max(np.abs(residual(best_x))))
    removal = f['proteolysis'] + f['lysosome_delivery']
    vol = np.asarray(p.volume_um3, float)
    summary = dict(
        damage_fraction=phi.tolist(), functional_mass_zmol=F.tolist(), network_mass_zmol=M.tolist(),
        total_mass_zmol=z[:, :5].sum(axis=1).tolist(),
        segregated_fraction_of_total=((z[:, 2] + z[:, 3]) / z[:, :5].sum(axis=1)).tolist(),
        engulfed_fraction_of_total=(z[:, 4] / z[:, :5].sum(axis=1)).tolist(),
        mitophagy_share_of_removal=float(f['lysosome_delivery'].sum() / removal.sum()),
        apparent_half_life_d=float(np.log(2.) * z[:, :5].sum() / removal.sum() / DAY),
        damage_half_time_d=float(np.log(2.) / const['k_damage_s'] / DAY),
        biogenesis_zmol_s=f['biogenesis'].tolist(),
        biogenesis_uM_residue_s=(f['biogenesis'] / vol).tolist(),
        local_share_of_biogenesis=(f['biogenesis'] / f['biogenesis'].sum()).tolist(),
        net_anterograde_mass_zmol_s=float(f['transport_mass'][1] + f['transport_mass'][2]),
        soma_export_organelles_per_min=float(f['anterograde_count'][0] * 60.),
        process_return_organelles_per_min=float(f['retrograde_count'][1] * 60.),
        anterograde_to_retrograde_count_ratio=float(f['anterograde_count'][0] / max(f['retrograde_count'][1], TINY)),
        fission_events_per_organelle_h=(f['fission_events'] / nt * HOUR).tolist(),
        fusion_events_per_organelle_h=(f['fusion_events'] / nt * HOUR).tolist(),
        ATP_request_uM_s=(f['ATP_request'] / vol).tolist(),
        ATP_parts_uM_s={k: (v / vol).tolist() for k, v in f['ATP_parts'].items()},
        GTP_request_uM_s=(f['GTP_request'] / vol).tolist(),
        translation_ATP_info_uM_s=(f['translation_ATP_info'] / vol).tolist(),
        translation_GTP_info_uM_s=(f['translation_GTP_info'] / vol).tolist(),
        aa_return_uM_s=(f['aa_return'] / vol).tolist(),
        lysosome_delivery_uM_s=(f['lysosome_delivery'] / vol).tolist())
    return Reference(k_damage_s=float(const['k_damage_s']), biogenesis_ref_zmol_s=float(const['biogenesis_ref_zmol_s']),
                     k_export_s=float(const['k_export_s']), k_return_terminal_s=float(const['k_return_terminal_s']),
                     n_ref=tuple(map(float, const['n_ref'])), M_ref=tuple(map(float, M)),
                     state=tuple(map(float, y)), functional_ref=tuple(map(float, F)), residual=res,
                     solution=tuple(map(float, best_x)),
                     feasible=bool(res < 1e-7), summary=summary)


def initial_state(ref):
    y = np.zeros(NTOTAL)
    y[:NSTATE] = ref.state
    return y


def observe(y, inputs, grants, p, ref):
    """Outputs for the host.  With the module disabled the capacity factor is
    exactly one and every request is zero."""
    vol = np.asarray(p.volume_um3, float)
    if not p.enabled:
        zero = np.zeros(3)
        return dict(capacity_factor=np.ones(3), damage_fraction=zero, ros_factor=np.ones(3),
                    requests_uM_s={k: zero.copy() for k in ('biogenesis_residues', 'ATP_request', 'GTP_request',
                                                             'translation_ATP_info', 'translation_GTP_info')},
                    returns_uM_s={k: zero.copy() for k in ('aa_return', 'lysosome_delivery')})
    H, D, SH, SD, A, n, nS, B = _split(y)
    F, phi = functional(p, H, D)
    f = flows(y, inputs, grants, p, ref)
    m_org = p.organelle_volume_um3 * p.residue_conc_uM
    return dict(
        capacity_factor=F / np.asarray(ref.functional_ref),
        damage_fraction=phi, ros_factor=1. + p.ros_feedback * (phi - np.asarray(ref.summary['damage_fraction'])),
        network_mass_rel=(H + D) / np.asarray(ref.M_ref),
        total_mass_rel=(H + D + SH + SD + A) / np.asarray(ref.summary['total_mass_zmol']),
        organelles=n, segregated_units=nS, mean_size_rel=(H + D) / np.maximum(n, TINY) / m_org,
        biogenesis_drive=B,
        requests_uM_s=dict(biogenesis_residues=f['biogenesis_request'] / vol, ATP_request=f['ATP_request'] / vol,
                           GTP_request=f['GTP_request'] / vol,
                           translation_ATP_info=f['translation_ATP_info'] / vol,
                           translation_GTP_info=f['translation_GTP_info'] / vol),
        returns_uM_s=dict(aa_return=f['aa_return'] / vol, lysosome_delivery=f['lysosome_delivery'] / vol),
        flows=f)


def mass_total(y):
    z = np.asarray(y[:3 * NP], float).reshape(3, NP)
    return float(z[:, :5].sum())


def ledger(y):
    z = np.asarray(y[NSTATE:NTOTAL], float).reshape(3, NL)
    return {k: z[:, i].copy() for i, k in enumerate(LEDGERS)}
