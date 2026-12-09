"""[codex] 2026-12-01. Explicit Yellen correspondence scenario; no solver calls.

Fresh-input transformation only. Brain-region estimates are not human MN
calibration. Preserve total adenylates, total creatine, inherited AK equilibrium
and independent kinetic constants. The host constructs PCr from CK equilibrium.
"""
from copy import deepcopy
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path
import math

ROOT = Path(__file__).resolve().parents[2]
PROFILE = 'yellen2026_brain_estimate'
CK_KOBS = 100.0
YELLEN_RANGES = {'CK_Kobs': [100.0], 'PCr_Cr_ratio': [1/3, 1.0, 3.0]}
SOURCE = 'letters/2026-11-30-yellen-reply-received.md'


def evidence():
    return dict(profile=PROFILE, author='Gary Yellen', event_date='2026-11-30',
        record_date='2026-12-01', source=SOURCE,
        source_sha256='dc694f29d6f7e0d0e4a0d2233909d0b26826d05f783ef69a0c747f883890095c',  # Identity of the publication-normalized, withheld evidence record.
        original_source_sha256='b4ce67e865be1eb56c530aef812e82c26feac7bf265e2c6f8bf125312754aee7',
        source_access='Private correspondence is not distributed; explicit numerical assumptions are available in this module. The hashes identify provenance only.',
        evidence_kind='Expert correspondence; no raw data supplied',
        system='Brain neuronal regions in general; species and specific neurons unspecified',
        conditions='Physiological conditions, exact pH/Mg/temperature not supplied',
        human_motor_neuron_calibrated=False,
        interpretation='Kobs ~100 and PCr/Cr ~1; 1/3..3 is our exploratory interpretation, not a confidence interval',
        chemical_pool='Accessible cytosolic nucleotide sums in host convention, not tissue-extract totals; transfer assumption',
        owners='Gary Yellen supplied advice but explicitly lacks requested measurements; owner of matched MN data unknown')


def inputs(options, *, pcr_cr_ratio=1.0):
    """Return (new full-host kwargs, source/assumption record), without running.

    Use before any state/reference preparation. Historical checkpoint migration
    is intentionally unsupported. Respiratory reserve and frozen carbon capacity
    references stay inherited. The host derives OX half-ADP from reserve and ADP0.
    """
    if not isinstance(options, dict):
        raise TypeError('Full-host input dictionary required')
    for key in ('checkpoint', 'initial_state', 'prepared_state', 'initial_condition',
                'restart', 'config', 'state', 'baseline', 'fingerprint'):
        if options.get(key) is not None:
            raise ValueError('Yellen scenario requires fresh inputs, not '+key)
    ratio = float(pcr_cr_ratio)
    if isinstance(pcr_cr_ratio, bool) or not math.isfinite(ratio) or ratio <= 0:
        raise ValueError('Finite positive PCr/Cr ratio required')
    en = options['energy_parameters']
    ck = options['creatine_parameters']
    en.validate()
    ck.vector()
    if PROFILE in en.provenance or PROFILE in ck.provenance:
        raise ValueError('Scenario already applied; reconstruct from original inputs')
    old = asdict(en)
    reserve = float(options.get('respiratory_reserve', 2.0))  # existing host default
    if not math.isfinite(reserve) or reserve <= 1:
        raise ValueError('Existing host respiratory reserve must exceed one')
    total = math.fsum((en.ATP0_uM, en.ADP0_uM, en.AMP0_uM))
    kak = en.ATP0_uM * en.AMP0_uM / en.ADP0_uM**2
    atp_adp = CK_KOBS * ratio
    adp = total / (atp_adp + 1.0 + kak / atp_adp)
    atp, amp = atp_adp * adp, kak * adp / atp_adp
    if not all(math.isfinite(v) and v > 0 for v in (kak, atp_adp, atp, adp, amp)):
        raise ValueError('Nonphysical derived adenylate pools')
    src = evidence()
    tag = PROFILE+'; expert estimate, not human-MN measurement; '+src['source_sha256']
    # Existing frozen redox wrappers delegate attributes and are not deepcopy-
    # compatible. Keep all unrelated owners by identity; replace only our fields.
    out = dict(options)
    out['energy_parameters'] = replace(en, ATP0_uM=atp, ADP0_uM=adp,
        AMP0_uM=amp, ox_half_ADP_uM=(reserve-1)*adp,
        provenance=en.provenance+'; '+tag)
    out['creatine_parameters'] = replace(ck, reverse_equilibrium_factor=1/CK_KOBS,
        provenance=ck.provenance+'; '+tag)
    out['energy_parameters'].validate()
    out['creatine_parameters'].vector()
    pcr = [v*ratio/(1+ratio) for v in ck.total_creatine_uM]
    record = dict(source=src, CK_Kobs=CK_KOBS, reverse_equilibrium_factor=1/CK_KOBS,
        PCr_Cr_ratio=ratio, ATP_ADP_ratio=atp_adp,
        ATP0_uM=atp, ADP0_uM=adp, AMP0_uM=amp, AK_Kobs=kak,
        total_adenylate_uM=total, total_creatine_uM=list(ck.total_creatine_uM),
        respiratory_reserve=reserve,
        effective_ox_half_ADP_before_uM=(reserve-1)*en.ADP0_uM,
        effective_ox_half_ADP_after_uM=(reserve-1)*adp,
        expected_PCr0_uM=pcr, expected_Cr0_uM=[v-p for v,p in zip(ck.total_creatine_uM,pcr)],
        before=dict(energy=old, creatine=asdict(ck)),
        initialization='New construction baseline only; no rewriting old states or resetting during integration',
        kinetic_policy='CK forward/rate_scale, gly ADP affinity, reserve, demands and carbon capacity references inherited. Host derives OX half-ADP=(reserve-1)*ADP0; normalization uses new initial pools. CK reverse coefficient follows new equilibrium. None are new measured kinetics.',
        compartment_policy='Same provisional ratio for soma/process/terminal, not measured compartment differences',
        energy_policy='Adenylate and creatine moieties conserved; energy charge and phosphoryl distribution differ between candidates',
        validation=dict(algebra_checked=False, full_host_prepared=False, trajectory_run=False,
                        whole_network_rest_validated=False, human_calibrated=False))
    previous = deepcopy(out.get('control_context'))
    # Do not label Yellen's unconditioned approximate K as the old Wiseman result.
    context = dict(author='codex', date='2026-12-01',
        profile=out.get('profile','Burley'), healthy_human_calibrated=False,
        status='Yellen conditional energy scenario; no trajectory validation',
        energy=deepcopy(record), prior_control_context=previous)
    out['control_context'] = context
    return out, record


def validate(options, context):
    """Reject stale labelled inputs before the host invokes a solver."""
    en, ck = options.get('energy_parameters'), options.get('creatine_parameters')
    labelled = any(PROFILE in getattr(p, 'provenance', '') for p in (en, ck))
    declared = isinstance(context, dict) and context.get('energy', {}).get('source', {}).get('profile') == PROFILE
    if not labelled and not declared:
        return
    if not labelled or not declared or en is None or ck is None:
        raise ValueError('Yellen inputs require matching parameters and control_context')
    rec = context['energy']
    if rec['source'] != evidence():
        raise ValueError('Yellen evidence record changed; rebuild explicit fresh inputs')
    expected = {'ATP0_uM': rec['ATP0_uM'], 'ADP0_uM': rec['ADP0_uM'], 'AMP0_uM': rec['AMP0_uM']}
    if any(getattr(en,k) != v for k,v in expected.items()):
        raise ValueError('Yellen pools differ from declared construction')
    if ck.reverse_equilibrium_factor != 1/CK_KOBS or list(ck.total_creatine_uM) != rec['total_creatine_uM']:
        raise ValueError('Yellen CK/creatine parameters differ from declared construction')
    if float(options.get('respiratory_reserve',2.0)) != rec['respiratory_reserve'] or en.ox_half_ADP_uM != rec['effective_ox_half_ADP_after_uM']:
        raise ValueError('Yellen reserve/derived OX affinity differs from declared construction')
    if not math.isclose(en.ATP0_uM/en.ADP0_uM, CK_KOBS*rec['PCr_Cr_ratio'], rel_tol=1e-12):
        raise ValueError('Yellen ratios are inconsistent')
