"""[codex] 2026-12-01. Sourced electrical inputs and isolated Kv7 algebra.

No integration or fitting. Measured targets and explicit transfer assumptions
remain distinct. Historical defaults and checkpoints are not rewritten.
"""
from copy import deepcopy
from dataclasses import asdict, replace
from pathlib import Path
import hashlib
import json
import math
import numpy as np

B = Path(__file__).resolve().parent
ROOT = B.parents[1]
MARKER = 'wainger2014_tableS2'


def evidence():
    return json.loads((B/'evidence.json').read_text(encoding='utf-8'))


def wainger2014_reference(group='control_11a_18a'):
    d = evidence()['wainger2014']
    if group not in d['sample_sizes']:
        raise ValueError('Unknown Wainger group: '+repr(group))
    d['group'] = group
    d['n_cells'] = d['sample_sizes'][group]
    d['targets'] = {r['name']: dict(unit=r['unit'], **r['groups'][group]) for r in d.pop('rows')}
    return d


def telezhkin2012_reference():
    return evidence()['telezhkin2012']


def telezhkin_deactivation_protocol():
    return evidence()['telezhkin2026_protocol']


def _finite(value, name, minimum=None, maximum=None):
    if isinstance(value, (bool, str)):
        raise ValueError(name+' must be numeric')
    value = float(value)
    if not math.isfinite(value) or (minimum is not None and value < minimum) or (maximum is not None and value > maximum):
        raise ValueError('Invalid '+name)
    return value


def telezhkin2012_dic8_open_probability(concentration_uM):
    """Equilibrium two-Hill fit, CHO inside-out at 0 mV; no time course."""
    c = _finite(concentration_uM, 'DiC8 concentration', minimum=0.)
    d = telezhkin2012_reference()['dic8_pip2']
    if c == 0.:
        return 0.
    # Log form avoids overflow for finite very high concentrations.
    return sum(a/(1+math.exp(max(-700., min(700., d['Hill']*(math.log(k)-math.log(c))))))
               for a,k in zip(d['amplitudes_Po'],d['EC50_uM']))


def telezhkin2012_conductance(channel_count, *, open_probability):
    """N*gamma and N*gamma*Po. N and Po are explicit assumptions, not fitted."""
    n = _finite(channel_count, 'channel_count', minimum=0.)
    po = _finite(open_probability, 'open_probability', minimum=0., maximum=1.)
    gamma = telezhkin2012_reference()['single_channel']['gamma_pS']/1000.
    return dict(channel_count=n, gamma_nS=gamma, physical_all_open_g_nS=n*gamma,
        open_probability=po, effective_g_nS=n*gamma*po,
        source='10.1085/jgp.201210796 Figure 1, CHO', human_MN_calibrated=False)


def channel_parameters(base, channel_count, *, maximum_open_probability):
    """Explicit gamma-to-host adapter. Host gate is normalized 0..1.

    Thus g_total=N*gamma*Po_max. Po(0 mV)=0.20 is NOT assigned as Po_max.
    Existing slow-current replacement and kinetic assumptions stay explicit.
    """
    d = telezhkin2012_conductance(channel_count, open_probability=maximum_open_probability)
    out = replace(base, g_total_nS=d['effective_g_nS'], provenance=base.provenance+
        '; Telezhkin2012 CHO gamma=9.2 pS; explicit assumed N='+str(d['channel_count'])+
        ', Po_max='+str(d['open_probability'])+'; normalized host gate, not human calibration')
    out.validate()
    return out


def wainger_inputs(api, group='control_11a_18a', *, kinetic_scaffold='Burley', recording_mode='rest'):
    """Build NEW host kwargs. No checkpoint or prepared branched geometry.

    C/Rin/RMP are jointly applied; HH densities, ion pools/reversals and absolute
    conductances are inherited, not fitted. Equivalent geometry is isotropically
    scaled under the existing 1 uF/cm2 convention. Group means are not one cell.
    """
    if recording_mode not in ('rest','evoked'):
        raise ValueError('recording_mode must be rest or evoked')
    ref = wainger2014_reference(group)
    out = api.energy_terminal_inputs(kinetic_scaffold)
    old = np.array(out['profile_c'],float)
    c = np.r_[old[:5], 0., 0.]
    t = ref['targets']
    c[:3] = [t['capacitance']['mean'], t['input_resistance']['mean']/1000., t['resting_potential']['mean']]
    c[5] = c[2] if recording_mode == 'rest' else ref['conditions']['evoked_holding_mV']
    c[6] = c[2]  # explicit small-signal voltage assumption, not source measurement
    from model_contracts import load_module
    hh = load_module(ROOT/'data/2026-10-14-ipsc-electrical-multisource/electrical_model.py', '_wainger_hh01')
    leak, reversal, hold = map(float, hh.derived(out['profile_p'],c))
    if not all(map(math.isfinite,(leak,reversal,hold))) or leak <= 0.:
        raise ValueError('Wainger '+group+' with '+kinetic_scaffold+
            ' gives nonpositive effective leak; targets retained, kinetic refit required before a runnable profile')
    g = out['geometry']
    g.validate()
    if not math.isclose(g.soma_area_um2+g.process_area_um2,old[0]*100.,rel_tol=1e-12):
        raise ValueError('Inherited capacitance/geometry mismatch')
    scale = math.sqrt(c[0]/old[0])
    geometry = replace(g, soma_area_um2=g.soma_area_um2*scale**2,
        soma_volume_um3=g.soma_volume_um3*scale**3, soma_length_um=g.soma_length_um*scale,
        soma_diameter_um=g.soma_diameter_um*scale, process_length_um=g.process_length_um*scale,
        process_radius_um=g.process_radius_um*scale, connection_length_um=g.connection_length_um*scale,
        connection_radius_um=g.connection_radius_um*scale,
        provenance=g.provenance+'; '+MARKER+'; isotropic equivalent-cylinder scaling, assumed specific capacitance 1 uF/cm2; no measured Wainger morphology')
    geometry.validate()
    out.update(profile_c=c, geometry=geometry,
        editing_parameters=replace(out['editing_parameters'],volume_um3=geometry.soma_volume_um3))
    record = dict(profile=MARKER, group=group, kinetic_scaffold=kinetic_scaffold,
        recording_mode=recording_mode, source=ref,
        evidence_sha256=hashlib.sha256((B/'evidence.json').read_bytes()).hexdigest(),
        original_profile_c=old.tolist(), profile_c=c.tolist(), profile_p=out['profile_p'].tolist(),
        geometry=asdict(geometry), editing_volume_um3=geometry.soma_volume_um3,
        derived_leak=dict(density_mS_per_cm2=leak,reversal_mV=reversal,holding_current_pA=hold),
        geometry_length_scale=scale, specific_capacitance_uF_per_cm2=1.,
        Rin_reference_assumption='Small-signal at source group mean RMP',
        absolute_conductances_changed=False, ionic_recipes_applied=False,
        kinetic_fit=False, whole_network_rest_validated=False, neuron_runs=0, human_calibrated=False)
    out['control_context'] = dict(author='codex',date='2026-12-01',profile=kinetic_scaffold,
        healthy_human_calibrated=False,status='Wainger electrical targets with inherited kinetics; no simulation validation',
        electrical_source_reference=deepcopy(record))
    return out, record


def _record(context):
    # Other input transforms may preserve the earlier context under this key.
    seen = set()
    while isinstance(context,dict) and id(context) not in seen:
        seen.add(id(context))
        if 'electrical_source_reference' in context:
            return context['electrical_source_reference']
        context = context.get('prior_control_context')
    return None


def validate(options, context):
    record = _record(context)
    labelled = MARKER in getattr(options.get('geometry'),'provenance','')
    if record is None and not labelled:
        return
    if record is None or not labelled:
        raise ValueError('Wainger inputs require matching electrical provenance')
    if record['evidence_sha256'] != hashlib.sha256((B/'evidence.json').read_bytes()).hexdigest():
        raise ValueError('Wainger evidence changed; rebuild fresh inputs')
    for key in ('profile_c','profile_p'):
        if not np.array_equal(options.get(key),record[key]):
            raise ValueError('Wainger '+key+' changed after preparation')
    if asdict(options['geometry']) != record['geometry'] or options['editing_parameters'].volume_um3 != record['editing_volume_um3']:
        raise ValueError('Wainger geometry/volume changed after preparation')
    if options.get('profile','Burley') != record['kinetic_scaffold']:
        raise ValueError('Wainger kinetic scaffold differs from record')


def annotate(result, context):
    record = _record(context)
    if record is None:
        return result
    result['wainger2014_electrical_reference'] = deepcopy(record)
    passport = result['control_passport']
    passport['inherited_kinetic_source_cell'] = passport.get('source_cell')
    passport['inherited_source_recording_conditions'] = passport.get('source_recording_conditions')
    passport['inherited_source_comparisons'] = passport.get('comparisons')
    passport['source_cell'] = dict(system=record['source']['system'], group=record['group'],
        n_cells=record['source']['n_cells'], source=record['source']['doi'])
    passport['source_recording_conditions'] = deepcopy(record['source']['conditions'])
    passport['comparisons'] = []
    passport['electrical_source_reference'] = deepcopy(record)
    passport['warnings'].append('Wainger Table S2 electrical targets; inherited '+record['kinetic_scaffold']+
        ' kinetics/ionic chemistry. Group means and scaled equivalent geometry; no matched whole-cell calibration.')
    return result
