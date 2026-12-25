"""[codex] 2026-12-10. N03.2.2, read-only projections from a common neuron result.
No NEURON, separate solver, duplicate membrane current or added ATP demand.
"""
from pathlib import Path
import math
import numpy as np
from model_contracts import load_module

SOURCE = Path(__file__).resolve().parents[1] / '2026-11-30-AIS-N0322'


def prepare(*, ais=None, fiber_d_um=None, node_temperature_C=None, myelin_scenario='normal'):
    """Validate before any future integration. MRG temperature must be explicit."""
    if ais is None and fiber_d_um is None:
        raise ValueError('Request AIS parameters or MRG geometry')
    ready = {}
    if ais is not None:
        mod = load_module(SOURCE / 'ais.py', '_n0322_ais')
        keys = {'start_um', 'ais_um', 'd_ais', 'd_axon', 'L_axon', 'na_ratio',
                'axon_ratio', 'ka_fraction', 'ka_loss', 'kv7_place', 'vm_shift',
                'shift_profile', 'shift_h'}
        if not isinstance(ais, dict) or set(ais) - keys:
            raise ValueError('Unsupported AIS projection parameters')
        spec = mod.make_spec(**ais)
        ready['ais'] = {k: spec[k] for k in sorted(keys)}
    if fiber_d_um is not None:
        mod = load_module(SOURCE / 'myelin.py', '_n0322_myelin')
        factors = mod.check_inputs(fiber_d_um, node_temperature_C, myelin_scenario, 1)
        ready['myelin'] = dict(geometry=mod.geometry(fiber_d_um), scenario=myelin_scenario,
                                temperature_C=node_temperature_C, node_factors=factors)
    elif node_temperature_C is not None or myelin_scenario != 'normal':
        raise ValueError('Node settings require fiber_d_um')
    return ready


def observe(result, prepared):
    cfg = result['config']
    z = np.asarray(result['state'])
    cols = list(result['columns'])
    def column(name):
        return z[:, cols.index(name)]
    output = dict(settings=prepared, mode='read_only', feedback=False)
    if 'ais' in prepared:
        mod = load_module(SOURCE / 'ais.py', '_n0322_ais')
        s, g = prepared['ais'], cfg['geometry']
        # Treat host process as the dendritic reference. The candidate axon
        # enters an area-normalized projection only, never the host capacitance.
        areas = dict(soma=g['soma_area_um2'],
                     dend=2.*math.pi*g['process_radius_um']*g['process_length_um'],
                     prox=math.pi*s['d_ais']*s['start_um'], ais=math.pi*s['d_ais']*s['ais_um'],
                     axon=math.pi*s['d_axon']*s['L_axon'])
        mult = dict(Na=mod.na_multipliers(areas, s['na_ratio'], s['axon_ratio']),
                    Ka=mod.ka_multipliers(areas, s['ka_fraction'], s['ka_loss']),
                    Kv7=mod.kv7_multipliers(areas, s['kv7_place']))
        total = sum(areas.values())
        shares = {channel: {k: m[k]*a/total for k, a in areas.items()} for channel, m in mult.items()}
        shift = [mod.shift_at(x, s['vm_shift'], s['shift_profile']) for x in (0., 1.)]
        output['ais'] = dict(areas_um2=areas, density_ratio=mult, budget_fraction=shares,
                             projection_scope=dict(
                                 area_basis='soma + host process + candidate proximal segment, AIS and distal axon',
                                 Ka='shares include ka_loss; their sum can be below one',
                                 Kv7='placement of a hypothetical host surface pool in relative model units',
                                 shifts='geometric endpoints (x=0 and 1), mV'),
                             activation_shift_ends_mV=shift,
                             inactivation_shift_ends_mV=shift if s['shift_h']=='both' else [0., 0.],
                             WT_KCNQ_surface_to_AIS_proxy=shares['Kv7']['ais'] * (
                                 column('KCNQ_WT_soma_surface') + column('KCNQ_WT_process_surface')))
    if 'myelin' in prepared:
        mod = load_module(SOURCE / 'myelin.py', '_n0322_myelin')
        temp = prepared['myelin']['temperature_C']
        # Instantaneous gate targets under the host process voltage, not node voltage.
        voltages = column('process_voltage_mV')
        if not len(voltages):
            raise ValueError('MRG readout requires a process voltage sample')
        values = []
        for i, voltage in enumerate(voltages):
            try:
                values.append(mod.py_rates(float(voltage), temp))
            except ValueError as error:
                raise ValueError(f'MRG readout: invalid process_voltage_mV at sample {i}') from error
        output['node_gate_targets_at_process_voltage'] = {
            k: np.array([row[k] for row in values]) for k in values[0]}
        output['host_ion_temperature_C'] = cfg['ions']['temperature_C']
    return output
