"""[codex] 2026-12-11. KCNQ2 source, Kv7 gates and two proposed MN comparisons.

N07.1.3 / N10.2.3 / N04.2.2. No solver, automatic experiment or fitted human
single-cell distribution. The host owns all fluxes and the segment clock.
"""
from dataclasses import replace
from math import isfinite
from numbers import Real

import numpy as np


# Joseph Fig. 5e ratio of means, only a sensitivity hypothesis for fractions.
RESIDUAL = 23.089045 / 37.4817425
# First field: 0 = native TDP rule, 1 = fixed split of NEW RNA only,
# 2 = TDP-dependent rule with a different saturated source fraction.
SOURCES = {
    'native': (0, 0.),
    'tdp_50': (2, .50),
    'fig1c': (1, .32),
    'legacy_max': (1, .3639),
    'high': (1, .50),
    'partial': (1, .50 * RESIDUAL),
    'partial_32': (1, .32 * RESIDUAL),
    'mixed_low': (1, .20),
    'mixed_high': (1, .80),
}


def schedule(segments, source, baseline):
    """A name for all segments or one name per segment. 'full' restores basal input."""
    edges = np.asarray(segments, float)[:, :2]
    names = [source] * len(edges) if isinstance(source, str) else list(source)
    if len(names) != len(edges) or not names:
        raise ValueError('Supply one KCNQ2 source per segment')
    rows = []
    for name in names:
        if name == 'full':
            rows.append((1, baseline))
        elif name in SOURCES:
            rows.append(SOURCES[name])
        else:
            raise ValueError('Unknown KCNQ2 source: ' + str(name))
    return np.column_stack((edges, np.asarray(rows, float)))


class Program:
    """Segment-local parameters for append_cycle, never for baseline or clearance."""

    def __init__(self, segments, raw, kp):
        a = np.array(raw, dtype=float, copy=True)
        if (a.shape != (len(segments), 4) or not np.isfinite(a).all()
                or not np.array_equal(a[:, :2], segments[:, :2])):
            raise ValueError('Expected aligned KCNQ2 [start_s, end_s, mode, fraction] rows')
        self.rows = a
        self.vectors = np.tile(kp, (len(a), 1))
        for v, (_, _, mode, target) in zip(self.vectors, a):
            if mode == 0 and target == 0:
                continue
            if not 0. <= target <= .95:
                raise ValueError('KCNQ2 source outside the inherited 0..0.95 bounds')
            if mode == 1:
                # p[0]*(1+(p[1]-1)*deficit**p[3]) becomes exactly target.
                # Only the split changes. kr, sum of sources, transport and
                # actual RNA-dependent WT retention remain owned by kcnq_rhs.
                v[0], v[1] = target, 1.
            elif mode == 2 and target >= kp[0]:
                v[1] = target / kp[0]
            else:
                raise ValueError('Invalid KCNQ2 mode, native placeholder or saturation target')

    def observe(self, z, idx, f0, rna_offset):
        # Segment boundaries use the incoming segment's source. Existing RNA
        # remains continuous. The first two classes here are WT and delta.
        v = self.vectors[idx, :4]
        nuclear = np.maximum(z[:, 6] + z[:, 7], 0.) * np.clip(z[:, 320], 0., 1.) / f0
        deficit = np.clip((1. - nuclear) / (1. - v[:, 2]), 0., 1.)
        source = np.minimum(.95, v[:, 0] * (1. + (v[:, 1] - 1.) * deficit ** v[:, 3]))
        out = dict(schedule=self.rows.copy(), mode_names=('native', 'fixed', 'tdp_saturation'),
                   nuclear_TDP_relative=nuclear, source_delta_fraction=source,
                   wt_surface_soma_process=z[:, [346, 348]], delta_ER=z[:, 350],
                   protein_units='relative pools', human_calibrated=False)
        if rna_offset is None:
            out['cytoplasmic_free'] = _pool(z[:, 342:344], 'relative RNA')
        else:
            # RNA-export layout: classes 2/3, eight columns per class.
            # The first five are physical pools. The last three are ledgers.
            start = rna_offset + 2 * 8
            rna = z[:, start:start+16].reshape(len(z), 2, 8)
            unit = 'uM per somatic cytoplasmic reference volume'
            out.update(nuclear=_pool(rna[:, :, :3].sum(axis=2), unit),
                       cytoplasmic=_pool(rna[:, :, 3:5].sum(axis=2), unit),
                       cytoplasmic_free=_pool(rna[:, :, 4], unit),
                       whole_cell=_pool(rna[:, :, :5].sum(axis=2), unit))
        return out


def _pool(pair, unit):
    total = pair.sum(axis=1)
    f = np.divide(pair[:, 1], total, out=np.full_like(total, np.nan), where=total > 0)
    return dict(wt=pair[:, 0], delta=pair[:, 1], total=total, delta_fraction=f, unit=unit)


def inputs(api, segments, parent, *, source, effective_g_nS, gate='telezhkin',
           slow_fraction=None, wt_retention_gain=None):
    """Build one arm. TDP-43 perturbation is always a separate host schedule."""
    if parent.get('kcnq2_splice_schedule') is not None or parent.get('kv7_biexponential') is not None:
        raise ValueError('Start each KCNQ2/Kv7 arm with the unmodified parent inputs')
    if (isinstance(effective_g_nS, bool) or not isinstance(effective_g_nS, Real)
            or not isfinite(effective_g_nS) or effective_g_nS < 0):
        raise ValueError('Expected finite nonnegative effective Kv7 conductance in nS')
    k = parent.get('kcnq_parameters') or api.NuclearKCNQTransportParameters()
    if wt_retention_gain is not None:
        if (isinstance(wt_retention_gain, bool) or not isinstance(wt_retention_gain, Real)
                or not isfinite(wt_retention_gain) or wt_retention_gain < 0):
            raise ValueError('Expected nonnegative WT retention gain')
        k = replace(k, wt_retention_gain=float(wt_retention_gain))
    k.validate()
    p = parent.get('absolute_kcnq_parameters')
    if p is None:
        raise ValueError('Supply parent absolute Kv7 parameters including the chosen slow-K replacement')
    out = dict(parent, kcnq_parameters=k,
               kcnq2_splice_schedule=schedule(segments, source, k.baseline_delta_fraction))
    if gate == 'jones_native':
        return api._kv7_followup10().inputs(api,out,slow_fraction=slow_fraction,effective_g_nS=effective_g_nS,kinetic_profile=gate)
    if gate == 'telezhkin':
        return api.kv7_followup_inputs(out, slow_fraction=slow_fraction, effective_g_nS=effective_g_nS)
    if slow_fraction is not None:
        raise ValueError('A slow fraction only belongs to the two-component gate')
    if gate not in ('original', 'fast_only'):
        raise ValueError('Choose original, fast_only or telezhkin')
    # Same activation as the two-component arm for fast_only, so replacing
    # the original G-V curve is distinguishable from adding a slow tail.
    evidence = api._kv7_followup10().evidence()
    curve = evidence['reference' if gate == 'original' else 'activation']
    timing = evidence['kinetics']
    low_s = curve['low_s'] if gate == 'original' else timing['fast_s']
    coupling = parent.get('kcnq_coupling_parameters') or api.KCNQCouplingParameters()
    out['kcnq_coupling_parameters'] = replace(
        coupling, vhalf_mV=curve['vhalf_mV'], slope_mV=curve['slope_mV'],
        provenance='KCNQ2/Kv7 matched effective g, ' + gate + ' activation')
    out['absolute_kcnq_parameters'] = replace(
        p, g_total_nS=float(effective_g_nS), gate_scheme='voltage_anchors_v2',
        gate_low_voltage_mV=timing['low_mV'], gate_high_voltage_mV=timing['high_mV'],
        gate_on_s=timing['common_high_s'], gate_off_s=low_s,
        provenance='KCNQ2/Kv7 matched effective g, ' + gate + ' monoexponential gate')
    return out


def experiment_arms(*, effective_g_nS, gate, slow_fraction=None, wt_retention_gain=None):
    """Input recipes only. No assumed TDP dose, durations, checkpoint or solver.
    Each recipe describes the indicated phase, not an entire trajectory.
    """
    shared = dict(effective_g_nS=effective_g_nS, gate=gate, slow_fraction=slow_fraction,
                  wt_retention_gain=wt_retention_gain)

    def arm(source):
        return dict(shared, source=source)

    return dict(
        correction=dict(control=arm('native'), mild_loss=arm('native'),
                        altered_saturation=arm('tdp_50'), isolated_32=arm('fig1c'),
                        isolated_legacy_max=arm('legacy_max'), high_before_fork=arm('high'),
                        after_same_high_state=dict(untreated=arm('high'), partial=arm('partial'),
                                                   restored=arm('full'))),
        heterogeneity=dict(uniform=arm('high'), low=arm('mixed_low'), high=arm('mixed_high'),
                           cell_weights=(.5, .5)))


def population_summary(*, cell_weights, total_rna, delta_fraction, firing_hz, threshold_pA):
    """Matched independent cells or subgroup representatives at a common endpoint.
    Supply one observed RNA compartment in consistent per-cell amount units.
    """
    w, r, f, hz, threshold = (np.asarray(a, float) for a in
                              (cell_weights, total_rna, delta_fraction, firing_hz, threshold_pA))
    if (w.ndim != 1 or not len(w) or any(a.shape != w.shape for a in (r, f, hz, threshold))
            or not np.isfinite([w, r, f, hz, threshold]).all() or np.any(w < 0)
            or w.sum() <= 0 or np.any(r < 0) or np.dot(w, r) <= 0
            or np.any((f < 0) | (f > 1)) or np.any(hz < 0) or np.any(threshold < 0)):
        raise ValueError('Expected aligned cell weights, measured RNA, frequencies and thresholds')
    w = w / w.sum()
    return dict(pooled_delta_fraction=float(np.dot(w*r, f) / np.dot(w, r)),
                cell_mean_fraction=float(w @ f), firing_cell_fraction=float(w @ (hz > 0)),
                mean_hz_including_silent=float(w @ hz), mean_threshold_pA=float(w @ threshold),
                threshold_pA=threshold.copy(), cell_weights=w, network_model=False)

def ideal_probe(api, result, time_s, *, early_s, late_s, sample=-1):
    """Analytic deactivation of the host's available Kv7 conductance only.

    The voltage command is ideal in both compartments. Hold at steady state,
    keep EK and surface pools fixed during the step. The blocked reference is
    zero Kv7, not a simulated concentration-response to a drug.
    """
    cfg = result['config']
    readout = api._kv7_followup10().evidence()['readout']
    hold, step = readout['hold_mV'], readout['step_mV']
    t = np.asarray(time_s, float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or t[0] < 0.
            or t[-1] > readout['duration_s'] or np.any(np.diff(t) <= 0.)):
        raise ValueError('Provide increasing times within the 4 s step')
    absolute = cfg['absolute_kcnq']['parameters']
    if (absolute.get('gate_scheme') != 'voltage_anchors_v2'
            or absolute['gate_low_voltage_mV'] != step or absolute['gate_high_voltage_mV'] != hold):
        raise ValueError('Use a joint Kv7 arm with matched voltage anchors')
    gate = cfg['kcnq_coupling']
    def equilibrium(mv):
        return 1. / (1. + np.exp((gate['vhalf_mV'] - mv) / gate['slope_mV']))
    decay = np.exp(-t / absolute['gate_off_s'])
    if 'kv7_biexponential' in cfg:
        slow = cfg['kv7_biexponential']
        w = slow['slow_fraction']
        decay = (1. - w) * decay + w * np.exp(-t / slow['slow_off_s'])
    q = equilibrium(step) + (equilibrium(hold) - equilibrium(step)) * decay
    z = np.asarray(result['state'])[sample]
    geo = cfg['geometry']
    area = np.array([geo['soma_area_um2'], 2. * np.pi * geo['process_radius_um'] * geo['process_length_um']])
    # The same surface ratio and area allocation as absolute_current_coupling.
    ratios = np.array([row['surface_ratio'][sample] for row in result['absolute_kcnq_observation']])
    g = absolute['g_total_nS'] * ratios * area / area.sum()
    theta = .08617333262145 * (273.15 + cfg['ions']['temperature_C'])
    ek = theta * np.log(z[[202, 222]] / z[[200, 220]])
    current = q * np.dot(g, step - ek)
    cm = float(cfg['HH_context'][0])
    measurement = api.kv7_xe991_relaxation(t, current, np.zeros_like(current),
                                            cm_pF=cm, early_s=early_s, late_s=late_s)
    return dict(time_s=t, snapshot_s=float(result['time_s'][sample]),
                hold_mV=hold, step_mV=step, duration_s=readout['duration_s'],
                early_s=tuple(early_s), late_s=tuple(late_s), cm_pF=cm,
                kv7_pA=current, kv7_pA_per_pF=current / cm, E_K_mV=ek,
                available_effective_g_nS=g, ideal_block_contrast=measurement,
                scope='Frozen-state analytic Kv7 step, full ideal block. Not measured XE991 or a whole-cell voltage clamp.')
