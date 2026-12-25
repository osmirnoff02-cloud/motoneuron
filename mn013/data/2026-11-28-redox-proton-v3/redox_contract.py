"""[claude] 2026-11-28, N06.2.3: corrected explicit redox candidate (version 3) written as a contract for the carbon block.

Answers remarks R1, R2, R3 and R6 of the review by Codex (research/2026-11-28-energy-N0623-review-for-claude.md).
Pure functions on plain floats and arrays, no solver, no project imports: the bench of this folder
(bench_v3.py) calls exactly these functions, so its tests exercise the contract itself.

What changed against version 2 (data/2026-11-22-redox-proton-coupling, kept unchanged):
  R1  glycolysis is gated by the available cytosolic NAD+ (one flux, one stoichiometry): at NAD+ = 0 it stops, so
      cytosolic NADH cannot leave [0, N_cyto]; every other bounded pool already had an inward field (tests).
  R2  two reference pool sets, never mixed:
        'conserving'  pools whose carbon and reducing pairs equal the old C3 store -> transfer of a saved state
        'donor'       donor concentrations -> a separately declared initial model with larger stores
      plus a store-conserving map for any saved C3 value and its inverse for switching the branch off.
  R3  names, offsets, schema version, identities and observers of the appended block (the old C3 state, its
      ledgers and their history stay; the old C3 slot is emptied by the transfer and then has zero derivative).
  R6  the mitochondrial pool is an EFFECTIVE pool of reducing equivalents (4 NADH + 1 FADH2 per pyruvate, every
      pair pumps the same protons); it is named so and flagged as not comparable with measured NADH/NAD+.

Nothing in the shared model is changed by this file. Not a human motor-neuron calibration.
"""
from dataclasses import dataclass, asdict

import numpy as np

SCHEMA_KEY = 'shared_carbon15_redox_v3_candidate'
SCHEMA_VERSION = 3
SIDES = ('soma', 'process')                      # the terminal keeps the legacy branch
POOLS = ('pyruvate_uM', 'lactate_uM', 'cyto_NADH_uM', 'mito_reducing_equivalents_effective_uM')
LEDGERS = ('LDH_net_reference_uM', 'shuttle_pairs_reference_uM')
NAMES = tuple('carbon_%s_%s' % (s, n) for s in SIDES for n in POOLS) + tuple('carbon_%s_%s' % (s, n) for s in SIDES for n in LEDGERS)
NPOOL, NLEDGER = len(POOLS), len(LEDGERS)
NEW_STATES = len(NAMES)                          # 12: appended after the existing carbon block


def pool_offset(side, pool):
    """Offset inside the appended block."""
    return NPOOL * SIDES.index(side) + POOLS.index(pool)


def ledger_offset(side, ledger):
    return NPOOL * len(SIDES) + NLEDGER * SIDES.index(side) + LEDGERS.index(ledger)


@dataclass(frozen=True)
class RedoxParameters:
    """Scenario numbers; units uM and s. Sources, ranges and status: assumptions.json of this folder."""
    name: str = 'conserving'
    pools: str = 'conserving'              # 'conserving' | 'donor'
    donor_pyruvate_uM: float = 98.8        # used only by pools='donor'
    donor_cyto_NADH_uM: float = 4.14       # used only by pools='donor'
    N_cyto_uM: float = 212.0               # total cytosolic NAD(H), Jolivet 2015
    mito_pool_rest_uM: float = 314.7       # effective pool at rest, per mitochondrial water (donor notebook)
    mito_pool_total_uM: float = 726.0      # its capacity (donor NAD total)
    volume_ratio: float = 6.96             # cytosol / mitochondria
    K_LDH: float = 303.3                   # [lac][NAD]/([pyr][NADH]) at equilibrium
    LDH_disequilibrium: float = 0.05
    Km_pyruvate_uM: float = 40.0
    K_NAD_mito_uM: float = 409.0
    K_pool_ETC_uM: float = 44.4            # half-saturation of proton pumping by the effective pool
    K_NAD_glycolysis_uM: float = 9.476     # NEW (R1): donor neuronal GAPDH Km for NAD+, KmnadGpdh_n = 0.00947604 mM; 0 switches the gate off
    pairs_per_pyruvate: float = 5.0
    supply_activation: float = 0.0

    def validate(self):
        if self.pools not in ('conserving', 'donor'):
            raise ValueError('pools')
        if not (0.0 < self.LDH_disequilibrium < 1.0) or self.K_NAD_glycolysis_uM < 0.0:
            raise ValueError('LDH_disequilibrium in (0, 1); K_NAD_glycolysis_uM >= 0')
        if not (0.0 < self.mito_pool_rest_uM < self.mito_pool_total_uM):
            raise ValueError('mito pool')


def sat(x, k):
    x = max(x, 0.0)
    return x / (k + x) if (k + x) > 0.0 else 1.0


def reference_pools(p, C3_ref):
    """(pyruvate, lactate, cyto NADH, mito pool) at the reference state.

    conserving: pyruvate + lactate = C3_ref (carbon) and 5 pyr + 6 lac + NADHc + pool/volume_ratio = 6 C3_ref (pairs),
    with the declared LDH disequilibrium. The two store equations give pyruvate = NADHc + pool/volume_ratio; the
    LDH relation then fixes NADHc (bisection, one root because the left side grows monotonically)."""
    p.validate()
    m = p.mito_pool_rest_uM / p.volume_ratio
    if p.pools == 'donor':
        nc, pyr = p.donor_cyto_NADH_uM, p.donor_pyruvate_uM
        lac = p.K_LDH * (1.0 - p.LDH_disequilibrium) * pyr * nc / (p.N_cyto_uM - nc)
        return pyr, lac, nc, p.mito_pool_rest_uM
    if m >= C3_ref:
        raise ValueError('the effective mitochondrial pool alone exceeds the old C3 store: no conserving set')

    def g(x):
        return p.K_LDH * (1.0 - p.LDH_disequilibrium) * (x + m) * x / (p.N_cyto_uM - x) - (C3_ref - x - m)
    lo, hi = 0.0, min(p.N_cyto_uM, C3_ref - m) * (1.0 - 1e-12)
    if g(hi) <= 0.0:
        raise ValueError('no conserving set inside the cytosolic NAD pool')
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    nc = 0.5 * (lo + hi)
    pyr = nc + m
    return pyr, C3_ref - pyr, nc, p.mito_pool_rest_uM


# columns of the constants array of one compartment
(K_NC, K_NM, K_VR, K_KLDH, K_kLDH, K_kEXP, K_VIN, K_VSH, K_KMPYR, K_KNAD, K_KPOOL, K_SN0, K_KG, K_GATE0, K_RC0, K_RM0,
 K_PPP, K_ACT, K_PYR0, K_LAC0, K_NC0, K_NM0, K_HPAIR, K_W, K_C3REF) = range(25)
CONSTANT_NAMES = ('N_cyto_uM', 'mito_pool_total_uM', 'volume_ratio', 'K_LDH', 'k_LDH_per_uM_s', 'k_export_per_s', 'V_pyruvate_oxidation',
                  'V_shuttle', 'Km_pyruvate_uM', 'K_NAD_mito_uM', 'K_pool_ETC_uM', 'pool_saturation_at_rest', 'K_NAD_glycolysis_uM',
                  'NAD_gate_saturation_at_rest', 'cyto_ratio_at_rest', 'mito_ratio_at_rest', 'pairs_per_pyruvate', 'supply_activation',
                  'pyruvate_rest_uM', 'lactate_rest_uM', 'cyto_NADH_rest_uM', 'mito_pool_rest_uM', 'protons_per_pair', 'water_ratio', 'C3_reference_uM')


def constants(w, G, X, p, C3_ref, protons_per_O2=20.0):
    """Constants of one compartment, normalised ONCE at the reference of the carbon block.
    w water ratio (carbon_reference column 0), G resting glycolysis (column 3), X resting C3 oxidation (column 26),
    C3_ref the reference C3 pool (column 7). Never re-normalised at a later, depleted state."""
    pyr, lac, nc, nm = reference_pools(p, C3_ref)
    nad_c, nad_m = p.N_cyto_uM - nc, p.mito_pool_total_uM - nm
    export0 = 2.0 * G - X
    gap = pyr * nc - lac * nad_c / p.K_LDH
    if export0 <= 0.0 or gap <= 0.0 or lac <= 0.0:
        raise ValueError('reference must export lactate through a forward LDH')
    k = np.zeros(25)
    k[K_NC], k[K_NM], k[K_VR], k[K_KLDH] = p.N_cyto_uM, p.mito_pool_total_uM, p.volume_ratio, p.K_LDH
    k[K_kLDH] = export0 / (w * gap)
    k[K_kEXP] = export0 / (w * lac)
    k[K_VIN] = X / (sat(pyr, p.Km_pyruvate_uM) * sat(nad_m, p.K_NAD_mito_uM))
    k[K_RC0], k[K_RM0] = nc / nad_c, nad_m / nm
    k[K_VSH] = 4.0 * X                               # both shuttle factors are 1/2 at the reference
    k[K_KMPYR], k[K_KNAD], k[K_KPOOL] = p.Km_pyruvate_uM, p.K_NAD_mito_uM, p.K_pool_ETC_uM
    k[K_SN0] = sat(nm, p.K_pool_ETC_uM)
    k[K_KG] = p.K_NAD_glycolysis_uM
    k[K_GATE0] = sat(nad_c, p.K_NAD_glycolysis_uM) if p.K_NAD_glycolysis_uM > 0.0 else 1.0
    k[K_PPP], k[K_ACT] = p.pairs_per_pyruvate, p.supply_activation
    k[K_PYR0], k[K_LAC0], k[K_NC0], k[K_NM0] = pyr, lac, nc, nm
    k[K_HPAIR], k[K_W], k[K_C3REF] = protons_per_O2 / 2.0, w, C3_ref
    return k


def fluxes(k, gly_ungated, pyr, lac, nc, nm, adp_drive=1.0):
    """Fluxes of one compartment in the amount units of the carbon block.
    gly_ungated: the glycolysis flux of the existing law before the NAD+ gate.
    Returns (gate, gly, ldh, export, shuttle, pyruvate oxidation, substrate factor of proton pumping)."""
    pyr = max(pyr, 0.0); lac = max(lac, 0.0); nc = max(nc, 0.0); nm = max(nm, 0.0)
    nad_c = max(k[K_NC] - nc, 0.0); nad_m = max(k[K_NM] - nm, 0.0)
    gate = sat(nad_c, k[K_KG]) / k[K_GATE0] if k[K_KG] > 0.0 else 1.0
    gly = gly_ungated * gate
    ldh = k[K_W] * k[K_kLDH] * (pyr * nc - lac * nad_c / k[K_KLDH])
    export = k[K_W] * k[K_kEXP] * lac
    act = adp_drive ** k[K_ACT] if k[K_ACT] != 0.0 else 1.0
    rc = nc / max(nad_c, 1e-12); rm = nad_m / max(nm, 1e-12)
    shuttle = k[K_VSH] * rc / (k[K_RC0] + rc) * rm / (k[K_RM0] + rm) * act
    oxid = k[K_VIN] * sat(pyr, k[K_KMPYR]) * sat(nad_m, k[K_KNAD]) * act
    substrate = sat(nm, k[K_KPOOL]) / k[K_SN0]
    return gate, gly, ldh, export, shuttle, oxid, substrate


def derivatives(k, gly, ldh, export, shuttle, oxid, pumped_protons):
    """d/dt of (pyruvate, lactate, cyto NADH, effective mito pool); pumped_protons is the final proton pumping rate."""
    w = k[K_W]
    return ((2.0 * gly - ldh - oxid) / w, (ldh - export) / w, (2.0 * gly - ldh - shuttle) / w,
            (k[K_PPP] * oxid + shuttle - pumped_protons / k[K_HPAIR]) / (w / k[K_VR]))


def stores(k, C3, pyr, lac, nc, nm):
    """(C3 equivalents, reducing pairs) per unit water of the compartment. Old C3 = lactate equivalent, 6 pairs."""
    n = k[K_PPP]
    return C3 + pyr + lac, (n + 1.0) * C3 + n * pyr + (n + 1.0) * lac + nc + nm / k[K_VR]


def is_conserving(k, tol=1e-9):
    return abs(k[K_PYR0] - (k[K_NC0] + k[K_NM0] / k[K_VR])) <= tol * k[K_C3REF] and abs(k[K_PYR0] + k[K_LAC0] - k[K_C3REF]) <= tol * k[K_C3REF]


def transfer(k, C3):
    """Store-conserving transfer of a saved C3 value into the new pools; valid for the conserving set only.
    s = min(1, C3/C3_ref); pyruvate, cyto NADH and the mito pool are their reference values times s, lactate takes
    the rest. Carbon and pairs are conserved exactly for every C3 >= 0; the reference state maps onto itself."""
    if not is_conserving(k):
        raise ValueError('the donor pool set is a separate initial model, not a transfer of a saved state')
    C3 = max(C3, 0.0)
    s = min(1.0, C3 / k[K_C3REF])
    pyr, nc, nm = k[K_PYR0] * s, k[K_NC0] * s, k[K_NM0] * s
    return dict(C3=0.0, pyruvate=pyr, lactate=C3 - pyr, cyto_NADH=nc, mito_pool=nm, scale=s)


def new_initial_model(k, C3):
    """Donor (or any non-conserving) set: pools start at their reference; the additions are returned, never hidden."""
    before = stores(k, C3, 0.0, 0.0, 0.0, 0.0)
    after = stores(k, 0.0, k[K_PYR0], k[K_LAC0], k[K_NC0], k[K_NM0])
    return dict(C3=0.0, pyruvate=k[K_PYR0], lactate=k[K_LAC0], cyto_NADH=k[K_NC0], mito_pool=k[K_NM0],
                added_C3_equivalents_uM=after[0] - before[0], added_carbon_atoms_uM=3.0 * (after[0] - before[0]),
                added_reducing_pairs_uM=after[1] - before[1])


def switch_off(k, C3, pyr, lac, nc, nm):
    """Back to the legacy branch: all three-carbon units return to C3; the pairs that the legacy pool cannot hold
    are reported (zero right after a transfer, non-zero after dynamics)."""
    c, pairs = stores(k, C3, pyr, lac, nc, nm)
    return dict(C3=c, reducing_pairs_not_representable_uM=pairs - (k[K_PPP] + 1.0) * c)


def identities(k, d, protons_per_C3=60.0):
    """Residuals of the balance identities of one compartment over any interval.
    d: increments of C3, pyruvate, lactate, cyto_NADH, mito_pool (pools) and glycolysis_C6, oxidized_C3, exported_C3,
    LDH_net, shuttle_pairs, ETC_protons (ledgers of the same interval). The first two hold across a
    store-conserving transfer; the pool-by-pool ones start at the first state AFTER the transfer."""
    w, vr, n, hp = k[K_W], k[K_VR], k[K_PPP], k[K_HPAIR]
    return dict(
        C3_equivalents=w * (d['C3'] + d['pyruvate'] + d['lactate']) - 2.0 * d['glycolysis_C6'] + d['oxidized_C3'] + d['exported_C3'],
        reducing_pairs=(w * ((n + 1.0) * d['C3'] + n * d['pyruvate'] + (n + 1.0) * d['lactate'] + d['cyto_NADH']) + (w / vr) * d['mito_pool']
                        - 2.0 * (n + 1.0) * d['glycolysis_C6'] + d['ETC_protons'] / hp + (n + 1.0) * d['exported_C3']),
        pyruvate=w * d['pyruvate'] - 2.0 * d['glycolysis_C6'] + d['LDH_net'] + d['oxidized_C3'],
        lactate=w * d['lactate'] - d['LDH_net'] + d['exported_C3'],
        cyto_NADH=w * d['cyto_NADH'] - 2.0 * d['glycolysis_C6'] + d['LDH_net'] + d['shuttle_pairs'],
        mito_pool=(w / vr) * d['mito_pool'] - n * d['oxidized_C3'] - d['shuttle_pairs'] + d['ETC_protons'] / hp,
        legacy_ETC_fuel_NOT_AN_IDENTITY_HERE=d['ETC_protons'] - protons_per_C3 * d['oxidized_C3'])


def bounds_violation(k, pyr, lac, nc, nm):
    """Largest excursion outside the admissible region, uM (0 inside)."""
    return float(max(0.0, -np.min(pyr), -np.min(lac), -np.min(nc), -np.min(nm), np.max(nc) - k[K_NC], np.max(nm) - k[K_NM]))


OBSERVERS = (
    dict(name='pyruvate_uM', unit='uM, cytosolic water', literal=True, note='lumped cytosolic pyruvate'),
    dict(name='lactate_uM', unit='uM, cytosolic water', literal=True, note='lumped cytosolic lactate'),
    dict(name='C3_equivalents_uM', unit='uM', literal=False, note='old C3 + pyruvate + lactate: the quantity continuous across the transfer; the old C3 observer keeps its name and reads 0 after the transfer'),
    dict(name='cyto_NADH_uM', unit='uM of a 212 uM total', literal=True, note='cytosolic NADH of the donor model; total NAD(H) is a model constant, not a motor-neuron measurement'),
    dict(name='cyto_NAD_gate', unit='1 at rest', literal=False, note='NAD+ availability factor applied to glycolysis'),
    dict(name='mito_reducing_equivalents_effective_uM', unit='uM per mitochondrial water of a 726 uM capacity', literal=False,
         note='EFFECTIVE pool: 4 NADH + 1 FADH2 per pyruvate and the shuttle pair, all oxidised at the same protons per pair. NOT comparable with measured NADH/NAD+ or NAD(P)H autofluorescence'),
    dict(name='mito_pool_fraction', unit='fraction of capacity', literal=False, note='same caveat'),
    dict(name='LDH_mass_action_over_K', unit='1 at equilibrium', literal=False, note='[lac][NAD]/([pyr][NADH]) / K_LDH'),
)

DONOR_MAP = (
    dict(here='pyruvate', donor='u_pyr_c_n, 0.0988 mM (Blue Brain notebook)', transferred='rest value in the donor set only'),
    dict(here='cyto NADH / total', donor='u_nadh_c_n 0.00414 mM; N = 0.212 mM (Jolivet 2015)', transferred='total; rest value in the donor set only'),
    dict(here='effective mito pool / capacity', donor='u_nadh_m_n 0.3147 mM; NADtot 0.726 mM, matrix water', transferred='numbers reused for an EFFECTIVE pool (NADH + FADH2 lumped): not the literal donor NADH balance'),
    dict(here='LDH', donor='reversible mass action, 1/KeLDH_n = 303.3', transferred='form and constant; capacity from our resting export'),
    dict(here='pyruvate oxidation', donor='Jolivet vMitoin: V Pyr/(Pyr+K) NAD/(NAD+K), K 0.04, K_NAD 0.409 mM', transferred='form and constants; 5 pairs per pyruvate here against 4 NADH there'),
    dict(here='shuttle', donor='Jolivet vShuttle with ratios NADH/NAD (cytosol) and NAD/NADH (mitochondria)', transferred='ratio form; half-saturation set at our rest instead of the donor constants'),
    dict(here='NAD+ gate of glycolysis', donor='GAPD_n of the notebook: KmnadGpdh_n = 0.00947604 mM', transferred='only the NAD+ saturation term; NADH product inhibition (KmnadhGapdh_n 0.008175 mM) and the triose steps are not represented'),
    dict(here='respiration, ATP, oxygen', donor='Jolivet vMitoout, O2 balance 0.6 O2 per NADH', transferred='NOT transferred: the proton reserve, synthase and oxygen pool of the shared model are used; 20 H+ per O2 stays a scenario value'),
)


def describe(k):
    return dict(zip(CONSTANT_NAMES, (float(v) for v in k)))


def contract():
    return dict(schema_key=SCHEMA_KEY, schema_version=SCHEMA_VERSION, compartments=list(SIDES), new_states=NEW_STATES, names=list(NAMES),
                offsets={n: i for i, n in enumerate(NAMES)}, pools=list(POOLS), ledgers=list(LEDGERS), observers=list(OBSERVERS),
                donor_map=list(DONOR_MAP), parameters=asdict(RedoxParameters()), constant_columns=list(CONSTANT_NAMES))
