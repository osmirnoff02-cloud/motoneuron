"""[codex] 2026-12-10. Default research entry point for the extended neuron.

The historical model_api.run_integrated_neuron remains the control.
prepare_inputs only assembles arguments. It does not initialize or solve a neuron.
"""
from dataclasses import replace
from pathlib import Path

import numpy as np

DEFAULT_PROFILE = 'extended'
REVISION = 'MN01.1'
from atad3a_oe import atad3a_oe_reference, compare_atad3a_oe
# Source and units in research_profiles.json. This is a provisional
# normalization from the earlier REST-FIX-005 model, not a new equilibrium.
CALPAIN_REFERENCE = 0.03969158729888337
CAPTURE_RATE = 2.e-5
DISAGGREGATION_PER_S = 1.e-5  # reversible, 2026-10-23. Scenario only.
KCC2_CAPACITY = 100.  # uM/s, low end of B4's conditional WT compatibility grid
GLYR_EVENT_NS = 1.


def _api():
    # Resolve the actual common model, even if an older module with the same
    # basename was imported by a historical driver first.
    from model_contracts import load_module
    return load_module(Path(__file__).with_name('model_api.py'), '_research_integrated_20261210')


def _edges(segments):
    sg = np.asarray(segments, dtype=float)
    if sg.ndim != 2 or not len(sg) or sg.shape[1] < 2:
        raise ValueError('Nonempty segment table with time edges required')
    edges = sg[:, :2].copy()
    if (not np.isfinite(edges).all() or np.any(edges[:, 1] <= edges[:, 0])
            or not np.array_equal(edges[:-1, 1], edges[1:, 0])):
        raise ValueError('Contiguous finite increasing segment edges required')
    return edges


def _capacities(options):
    # Passive Cl starts at ECl=V0. Match only its initial cotransport balance,
    # 2*J_NKCC1=J_KCC2. Neither V nor Na/K is clamped by this construction.
    c = np.asarray(options['profile_c'], float)
    v = c[5] if options['profile'] == 'Burley' else c[2]
    ek, ena = c[4], c[3]
    k_drive, n_drive = v - ek, (ena + ek)/2. - v
    if not (np.isfinite([v, ek, ena]).all() and k_drive > 0. and n_drive > 0.):
        raise ValueError('Supply cotransport_capacity_uM_s for this reversal-potential profile')
    nkcc = KCC2_CAPACITY * (k_drive/(k_drive+40.)) / (2.*n_drive/(n_drive+40.))
    return np.tile([KCC2_CAPACITY, nkcc], (2, 1))


def _branched_reference(branch, old, new):
    # Declare a new electrical reference on a copy, before the host validates
    # the complete profile, geometry and code hashes. Never edit a checkpoint.
    ref = branch.electrical_reference
    if old.g_vgcc_nS != ref['VGCC_nS'] or old.g_sk_nS != ref['SK_nS']:
        raise ValueError('The supplied branched reference does not match its source conductances')
    if old.g_vgcc_nS == new.g_vgcc_nS:
        return branch
    changed = dict(ref, VGCC_nS=new.g_vgcc_nS,
                   provenance=ref['provenance'] + ' / extended profile ' + REVISION
                   + ' / new absolute VGCC conductance before baseline preparation')
    return replace(branch, electrical_reference=changed)


def _nct(api, original):
    high = api.high_nuclear_ran_scenario()
    if original is None:
        return high
    # Retain background-specific receptor and cargo rates. Change the whole
    # fitted Ran set together, including NTF2 and the competing cargo pool.
    keys = ('Ran_total_uM', 'NTF2_total_uM', 'competitor_total_uM',
            'initial_nuclear_RanGTP_fraction', 'RCC1_exchange_uM_inv_s',
            'RanGAP_s_inv', 'passive_Ran_permeability_s_inv')
    return replace(original, **{key: getattr(high, key) for key in keys},
                   provenance=original.provenance + ' / ' + high.provenance)


def _nct_schedule(api, edges, supplied):
    width = len(api.NUCLEAR_TRANSPORT_DIMER_CONTROL_NAMES)
    result = np.column_stack((edges, np.ones((len(edges), width))))
    if supplied is not None:
        raw = np.asarray(supplied, float)
        if (raw.ndim != 2 or raw.shape[1] not in (9, 12, 16, 17)
                or not np.array_equal(raw[:, :2], edges)):
            raise ValueError('NCT controls must match all segment edges and a supported layout')
        result[:, :raw.shape[1]] = raw
    return result


def _glycine(edges, opening):
    result = np.column_stack((edges, np.zeros(len(edges))))
    if opening is not None:
        raw = np.asarray(opening, float)
        if (raw.shape != result.shape or not np.array_equal(raw[:, :2], edges)
                or not np.isfinite(raw).all() or np.any((raw[:, 2] < 0.) | (raw[:, 2] > 1.))):
            raise ValueError('GlyR opening requires matching start/end and a fraction in [0,1]')
        result[:, 2] = GLYR_EVENT_NS * raw[:, 2]
    return result


def _extended(api, segments, base, overrides, glycine_open_schedule):
    edges = _edges(segments)
    ones = np.ones(len(edges))
    out = dict(base)
    # Keep explicit nonzero rates and explicit profile_overrides (including off).
    # The historical control path never enters _extended.
    aggregation=base.get('aggregation_parameters')
    if aggregation is not None and aggregation.disaggregation_per_s==0.:
        out['aggregation_parameters']=replace(aggregation,
            disaggregation_per_s=DISAGGREGATION_PER_S,
            provenance=aggregation.provenance+' / K4 reversible, scenario only')
    branch = base.get('branched_transport_parameters')
    fb = base.get('connected_parameters') or api.ConnectedParameters()
    rna = base.get('rna_calcium_parameters') or api.RNACalciumParameters()
    # Promote inactive legacy fields only, preserving nonzero experimental values.
    new_fb = replace(fb, g_vgcc_nS=fb.g_vgcc_nS or .03,
                     spectrin_to_delivery_loss_gain=fb.spectrin_to_delivery_loss_gain or .5)
    out['connected_parameters'] = overrides.get('connected_parameters', new_fb)
    out['rna_calcium_parameters'] = replace(
        rna, gaba_nS=rna.gaba_nS or .1, nmda_nS=rna.nmda_nS or .003,
        cav12_fraction=rna.cav12_fraction or .5,
        calcium_removal_gain=rna.calcium_removal_gain or 1.)
    if branch is not None:
        out['branched_transport_parameters'] = _branched_reference(branch, fb, out['connected_parameters'])
    out['nuclear_transport_parameters'] = _nct(api, base.get('nuclear_transport_parameters'))
    out['nuclear_transport_schedule'] = _nct_schedule(api, edges, base.get('nuclear_transport_schedule'))
    out['passive_chloride_parameters'] = base.get('passive_chloride_parameters') or api.PassiveChlorideParameters()
    out['ion_background_parameters'] = base.get('ion_background_parameters') or api.IonBackgroundParameters()
    if base.get('pump_leak_closure_fraction') is None:
        out['pump_leak_closure_fraction'] = .5
    rest_ecl = overrides.get('chloride_rest_ecl_mV', base.get('chloride_rest_ecl_mV'))
    if rest_ecl is not None and (base.get('cotransport_capacity_uM_s') is not None or
                                  overrides.get('cotransport_capacity_uM_s') is not None):
        raise ValueError('Chloride rest derives its own KCC2 and NKCC1 capacities')
    if rest_ecl is None and base.get('cotransport_capacity_uM_s') is None and 'cotransport_capacity_uM_s' not in overrides:
        out['cotransport_capacity_uM_s'] = _capacities(base)
    if glycine_open_schedule is not None and (base.get('glycine_schedule') is not None
                                               or 'glycine_schedule' in overrides):
        raise ValueError('Specify GlyR opening or open conductance, not both')
    # Enable mechanisms, do not create an agonist pulse, add a seed, inhibit
    # transcription or damage the pore on top of the calpain feedback.
    defaults = dict(
        calpain_npc_scenario='uniform', calpain_activity_rest=CALPAIN_REFERENCE,
        calpain_turnover_share=.2, stmn2_delivery_scenario='n4_loss',
        stmn2_use_spectrin=True, stmn2_delivery_schedule=np.column_stack((edges, ones)),
        unc13a_parameters={},
        tardbp_transcription_schedule=np.column_stack((edges, ones)),
        tdp_seeded_capture_schedule=np.column_stack((edges, CAPTURE_RATE*ones, ones)),
        ghk_receptors=True, cav12_factors=(1., 1., 1.), injected_current_carrier='K',
        axial_nernst_planck=branch is None,
        glycine_schedule=_glycine(edges, glycine_open_schedule),
        ais_myelin_readout=dict(ais={}, fiber_d_um=10., node_temperature_C=37.,
                                myelin_scenario='normal'))
    for name, value in defaults.items():
        if out.get(name) is None:
            out[name] = value
    out.update(overrides)
    if out.get('calpain_npc_scenario') is None:
        out.pop('calpain_turnover_share', None)
        out.pop('calpain_activity_rest', None)
    if out.get('stmn2_delivery_scenario') is None:
        out.pop('stmn2_delivery_schedule', None)
        out.pop('stmn2_use_spectrin', None)
    if not out['ghk_receptors']:
        if glycine_open_schedule is not None or base.get('glycine_schedule') is not None or overrides.get('glycine_schedule') is not None:
            raise ValueError('GlyR requires GHK')
        out.pop('glycine_schedule', None)
    if branch is not None and out['axial_nernst_planck']:
        raise ValueError('The branched host already owns longitudinal transport')
    if out['ion_background_parameters'].passive_fraction != 1.:
        raise ValueError('Explicit chloride requires fully passive background Na/K leaks')
    # [codex] 2026-12-11. Never impose the population estimate in healthy rest.
    panel = out.pop('kcnq2_kv7', None)
    if panel is not None:
        import kcnq2_kv7 as kcnq2
        out = kcnq2.inputs(api, segments, out, **panel)
    return out


def nav_inactivation_targets():
    """Return the protocol and grouped references without starting a neuron."""
    from model_contracts import load_module
    nav = load_module(Path(__file__).with_name("nav_inactivation.py"), "_k7_nav_inactivation")
    return nav.targets()


def nav_inactivation_assay(profile_p):
    """Observe isolated fast Na gates from effective profile_p or config['HH_parameters']."""
    from model_contracts import load_module
    nav = load_module(Path(__file__).with_name("nav_inactivation.py"), "_k7_nav_inactivation")
    return dict(nav.assay(profile_p), model_revision=REVISION)


NAP_HCN_REVISION = '2026-12-18.n0433-r2'


def nap_hcn_profile(*, zero=False):
    """Optional profile_overrides for the K7 scenario or its zero-conductance control."""
    if type(zero) is not bool:
        raise TypeError("zero must be boolean")
    densities = {'g_nap_nS_pF': [0.006, 0.006], 'g_h_nS_pF': [0.02, 0.02]}
    if zero:
        densities = {key: [0., 0.] for key in densities}
    return dict(nap_hcn_parameters=densities)


def prepare_inputs(segments, *, model_profile=DEFAULT_PROFILE, profile_overrides=None,
                   glycine_open_schedule=None, **base):
    """Return new effective input mapping. This function never calls the solver.

    Pass the same original model options to both profiles. Explicit changes to
    the extended scenario go in profile_overrides. Control passes base through.
    """
    if model_profile not in ('extended', 'control'):
        raise ValueError('Choose extended or control')
    if model_profile == 'control':
        if any(base.get(x) is not None for x in ('nap_hcn_parameters','nap_open_schedule','h_open_schedule')):
            raise ValueError('NaP/HCN requires the extended profile')
        if base.get('kcnq2_kv7') is not None:
            raise ValueError('The joint KCNQ2/Kv7 panel belongs to extended; use its native arm as control')
        base.pop('kcnq2_kv7', None)
        if profile_overrides or glycine_open_schedule is not None:
            raise ValueError('Control uses the original inputs without extended overrides')
        return dict(base)
    api = _api()
    overrides = dict(profile_overrides or {})
    if 'branched_transport_parameters' in overrides or 'checkpoint' in overrides:
        raise ValueError('Pass geometry and checkpoint as original model inputs')
    effective = _extended(api, segments, base, overrides, glycine_open_schedule)
    import nap_hcn_host as branch
    requested = branch.take_options(effective.copy())
    if requested is not None:
        branch.read_parameters(requested["nap_hcn_parameters"])
        for name in branch.OPTIONS[1:]:
            if requested.get(name) is not None:
                effective[name] = branch.open_schedule(np.asarray(segments), requested[name], name)
    return effective


def stmn2_regrowth_references():
    """Return published group measurements, separately from model predictions."""
    from stmn2_contacts import observed_groups
    return observed_groups()


def stmn2_contact_interval(**parameters):
    """Advance one structural observation window with a new independent reach probability."""
    from stmn2_contacts import contact_interval
    return contact_interval(**parameters)


def stmn2_regrowth_observation(treated, control, **assay):
    """Read an explicit, paired 24/48 h virtual axotomy assay without changing either trajectory."""
    from stmn2_contacts import observe
    return observe(treated, control, **assay)


def muscle_observation(result, **options):
    """One-way M3 cable. Continuation is separate from the neuron checkpoint."""
    from model_contracts import load_module
    module = load_module(Path(__file__).with_name("muscle_readout.py"), "_muscle_readout_k4")
    return module.observe(result, **options)


def astrocyte_response(blocks, scenario="SV"):
    """Run a single continuous G2 analysis from one or more collect results."""
    from astrocyte_readout import response
    return response(blocks,scenario)


def run_integrated_neuron(segments, *, astrocyte_readout=None, n0433_rest_folder=None, model_profile=DEFAULT_PROFILE, profile_overrides=None,
                          glycine_open_schedule=None, stmn2_readout=None, muscle_readout=None, **base):
    """Research entry point. Extended by default. Control uses the unchanged host."""
    if muscle_readout is not None and not isinstance(muscle_readout, dict):
        raise TypeError("muscle_readout must be a dictionary or None")
    api = _api()
    treatment = base.pop('pharmacology', None)
    options = prepare_inputs(segments, model_profile=model_profile, profile_overrides=profile_overrides,
                             glycine_open_schedule=glycine_open_schedule, **base)
    if "_pharm_dynamic" in options:
        raise ValueError("Use the pharmacology entry point")
    if treatment is not None:
        if model_profile != "extended" or n0433_rest_folder is not None:
            raise ValueError("Treatment requires extended outside the rest calibration")
        import pharmacology as ph
        segments, options, ph_report = ph.ph2.compile_inputs(
            ph, segments, options, treatment, muscle=muscle_readout is not None,
            astro=astrocyte_readout in ("S","SV","SM"))
    observer_ph = ph_report["observer_effects"] if treatment is not None else {}
    if "_astrocyte_g2" in options:
        raise ValueError("Use astrocyte_readout")
    if astrocyte_readout is not None:
        if model_profile != "extended":
            raise ValueError("G2 requires extended K4")
        from astrocyte_readout import Collector
        collector = Collector(astrocyte_readout,REVISION)
        options["_astrocyte_g2"] = collector
    if n0433_rest_folder is None:
        result = api.run_integrated_neuron(segments, **options)
    else:
        if model_profile != 'extended' or options.get('branched_transport_parameters') is None:
            raise ValueError('Guarded K4 rest requires a branched extended model')
        import n0433_rest
        result = n0433_rest.run(api, segments, options, n0433_rest_folder)
    if 'kcnq2_splice_observation' in result:
        panel = dict(profile_overrides or {}).get('kcnq2_kv7', base.get('kcnq2_kv7'))
        if panel is not None:
            result['kcnq2_splice_observation']['gate_profile'] = panel.get('gate', 'telezhkin')
            result['kcnq2_splice_observation']['probe_protocol'] = dict(
                api._kv7_followup10().evidence()['readout'])
    if treatment is not None:
        result['pharmacology'] = ph_report
    result['research_profile'] = dict(name=model_profile, revision=REVISION,
                                      extended_overrides=sorted(profile_overrides or {}),
                                      branched=options.get('branched_transport_parameters') is not None,
                                      axial_nernst_planck=bool(options.get('axial_nernst_planck')),
                                      calibrated_human_rest=False)
    if stmn2_readout is not None:
        # Explicit observation only. No intervention, state, checkpoint or balance changes.
        result['stmn2_regrowth_observation'] = stmn2_regrowth_observation(result, **stmn2_readout)
    if muscle_readout is not None:
        result["muscle"] = muscle_observation(result,
            ph_quantal=observer_ph.get("muscle.nAChR", 1.), **muscle_readout)
    if options.get('nap_hcn_parameters') is not None:
        result['research_profile']['nap_hcn_revision'] = NAP_HCN_REVISION
    if astrocyte_readout is not None:
        result["astrocyte_observation"] = collector.finish(result, observer_ph)
    return result


def run_control_neuron(segments, **base):
    """Historical model, without any injected research defaults."""
    return run_integrated_neuron(segments, model_profile='control', **base)


def kcnq2_experiment_arms(**parameters):
    """Return per-phase recipes for extended inputs under the kcnq2_kv7 key."""
    from kcnq2_kv7 import experiment_arms
    return experiment_arms(**parameters)


def kcnq2_population_summary(**measurements):
    """Pool RNA by transcript abundance and electrical measurements by cell count."""
    from kcnq2_kv7 import population_summary
    return population_summary(**measurements)


def kcnq2_kv7_probe(result, time_s, *, early_s, late_s, sample=-1):
    """Idealized Kv7-only tail at a sampled state. Not an ODE intervention."""
    from kcnq2_kv7 import ideal_probe
    return ideal_probe(_api(), result, time_s, early_s=early_s, late_s=late_s, sample=sample)
