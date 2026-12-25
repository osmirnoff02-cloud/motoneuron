"""[codex] 2026-12-10. Optional Kv7 sensitivity profile, no simulation on import."""
from dataclasses import dataclass, replace
from pathlib import Path
from math import exp, isfinite
import json
import numpy as np

EVIDENCE = Path(__file__).with_name('kv7_followup_evidence.json')
NAMES = ('KCNQ_soma_slow_gate', 'KCNQ_process_slow_gate')


def evidence(kinetic_profile='telezhkin'):
    e=json.loads(EVIDENCE.read_text(encoding='utf-8'))
    if kinetic_profile=='jones_native':
        e['kinetic_source']='MN01.2-Jones-Native'
        e['kinetics'].update(fast_s=.0403,slow_s=.1724,slow_fraction=.553,
          source='Jones Native, one sensory cell, 10-600 ms, constant background',weight='fixed jointly with timing')
    elif kinetic_profile!='telezhkin':
        raise ValueError('unknown kinetic profile')
    return e


def _number(value, label):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) or not isfinite(value):
        raise ValueError(f'{label} must be a finite number')
    return float(value)


@dataclass(frozen=True)
class BiexponentialKv7:
    """q = (1-w)*fast + w*slow stays in the original current-owning slots."""
    slow_fraction: float
    nominal_g_nS: float
    basis: str
    kinetic_profile: str = 'telezhkin'

    def validate(self, absolute, coupling):
        if absolute is None or coupling is None:
            raise ValueError('Kv7 follow-up requires absolute current and explicit coupling')
        w = _number(self.slow_fraction, 'slow_fraction')
        g = _number(self.nominal_g_nS, 'nominal_g_nS')
        if not 0 < w < 1 or g < 0 or self.basis not in ('nominal', 'effective'):
            raise ValueError('Use 0 < slow_fraction < 1, nonnegative g and an explicit conductance basis')
        e = evidence(self.kinetic_profile)
        if self.kinetic_profile=='jones_native' and w!=.553:
            raise ValueError('Jones timing and weight must travel together')
        a, k = e['activation'], e['kinetics']
        absolute.validate()
        coupling.vector()
        if (coupling.vhalf_mV, coupling.slope_mV) != (a['vhalf_mV'], a['slope_mV']):
            raise ValueError('Kv7 activation changed after building the follow-up')
        if (absolute.gate_scheme, absolute.gate_low_voltage_mV, absolute.gate_high_voltage_mV,
            absolute.gate_off_s, absolute.gate_on_s) != (
                'voltage_anchors_v2', k['low_mV'], k['high_mV'], k['fast_s'], k['common_high_s']):
            raise ValueError('Kv7 fast component changed after building the follow-up')
        if not np.isclose(absolute.g_total_nS, g * a['pmax'], rtol=1e-13, atol=0):
            raise ValueError('Kv7 effective g must include exactly one Pmax factor')
        if not (0 < a['pmax'] <= 1 and 0 < k['fast_s'] < k['slow_s'] and k['common_high_s'] > 0):
            raise ValueError('Invalid activation or time constants')
        return e

    def attach(self, base, absolute, coupling, cm_pF):
        e = self.validate(absolute, coupling)
        cm = _number(cm_pF, 'cell capacitance')
        if cm <= 0:
            raise ValueError('Positive cell capacitance required')
        # Equilibrium at each compartment's own baseline voltage. Never reset on restart.
        gates = base[362:364]
        if gates.shape != (2,) or not np.all((gates >= 0) & (gates <= 1)):
            raise ValueError('Invalid baseline Kv7 gates')
        info = dict(version=e['id'],kinetic_profile=self.kinetic_profile, offset=len(base), basis=self.basis,
                    nominal_g_nS=float(self.nominal_g_nS), pmax=e['activation']['pmax'],
                    effective_g_nS=absolute.g_total_nS, Cm_pF=cm,
                    effective_g_pS_per_pF=1000 * absolute.g_total_nS / cm,
                    slow_fraction=float(self.slow_fraction), slow_off_s=e['kinetics']['slow_s'],
                    interpolation='common_high_cubic_v1')
        return np.concatenate((base, gates)), info


def inputs(api, options, *, slow_fraction, nominal_g_nS=None, effective_g_nS=None, kinetic_profile='telezhkin'):
    """Return fresh integrated-neuron inputs. Choose fixed N*gamma OR fixed effective g."""
    if (nominal_g_nS is None) == (effective_g_nS is None):
        raise ValueError('Specify exactly one of nominal_g_nS and effective_g_nS')
    if options.get('kv7_biexponential') is not None:
        raise ValueError('Build each scenario from the unchanged parent options')
    e = evidence(kinetic_profile)
    a, k = e['activation'], e['kinetics']
    if nominal_g_nS is not None:
        nominal = _number(nominal_g_nS, 'nominal_g_nS')
        effective, basis = nominal * a['pmax'], 'nominal'
    else:
        effective = _number(effective_g_nS, 'effective_g_nS')
        nominal, basis = effective / a['pmax'], 'effective'
    profile = BiexponentialKv7(_number(slow_fraction, 'slow_fraction'), nominal, basis, kinetic_profile)
    p = options.get('absolute_kcnq_parameters')
    if p is None:
        raise ValueError('Start with absolute-Kv7 options including the existing pump/leak closure')
    p = replace(p, g_total_nS=effective, gate_scheme='voltage_anchors_v2',
                gate_low_voltage_mV=k['low_mV'], gate_high_voltage_mV=k['high_mV'],
                gate_off_s=k['fast_s'], gate_on_s=k['common_high_s'],
                provenance='Kv7 follow-up v1. Effective g includes Pmax. Fast anchors here, slow kinetics in kv7_biexponential.')
    c = replace(options.get('kcnq_coupling_parameters') or api.KCNQCouplingParameters(),
                vhalf_mV=a['vhalf_mV'], slope_mV=a['slope_mV'], provenance=a['source'])
    profile.validate(p, c)
    return dict(options, absolute_kcnq_parameters=p, kcnq_coupling_parameters=c, kv7_biexponential=profile)


def reference_inputs(api, options):
    """Separate old-curve 11.1 nS comparator. No Pmax scaling and no slow states."""
    if options.get('kv7_biexponential') is not None or options.get('absolute_kcnq_parameters') is None:
        raise ValueError('Use unmodified absolute-Kv7 parent options')
    e = evidence()
    r, k = e['reference'], e['kinetics']
    p = replace(options['absolute_kcnq_parameters'], g_total_nS=r['effective_g_nS'],
                gate_scheme='voltage_anchors_v2', gate_on_s=k['common_high_s'], gate_off_s=r['low_s'],
                gate_low_voltage_mV=k['low_mV'], gate_high_voltage_mV=k['high_mV'], provenance=r['source'])
    c = replace(options.get('kcnq_coupling_parameters') or api.KCNQCouplingParameters(),
                vhalf_mV=r['vhalf_mV'], slope_mV=r['slope_mV'], provenance=r['source'])
    p.validate()
    c.vector()
    return dict(options, absolute_kcnq_parameters=p, kcnq_coupling_parameters=c)


def finish(full_z, result, kp, absolute, info):
    """Add two genuine ODE states before organelle/branch tails. Times in seconds.

    dQ = (target-Q)/tau_fast + w*(target-slow)*(1/tau_slow - 1/tau_fast).
    Equivalent to integrating both gates separately, without dividing by (1-w).
    Q drives BOTH voltage and K balances through the original current owner.
    """
    off = info['offset']
    if len(result) != off:
        raise ValueError('Kv7 slow-state offset does not match the host derivative')
    low, high = absolute.gate_low_voltage_mV, absolute.gate_high_voltage_mV
    out = np.empty(off + 2, dtype=float)
    out[:off] = result
    for j in range(2):
        v = full_z[185 + 7*j]
        target = 1 / (1 + exp(-max(-700., min(700., (v-kp[16])/kp[17]))))
        x = max(0., min(1., (v-low)/(high-low)))
        blend = x*x*(3 - 2*x)
        tf = (1-blend)*absolute.gate_off_s + blend*absolute.gate_on_s
        ts = (1-blend)*info['slow_off_s'] + blend*absolute.gate_on_s
        gap = target - full_z[off+j]
        out[off+j] = gap / ts
        out[362+j] = ((target-full_z[362+j])/tf +
                      info['slow_fraction']*gap*(1/ts - 1/tf))
    return out


def gate_error(states, info):
    z = np.atleast_2d(states)
    off, w = info['offset'], info['slow_fraction']
    slow = z[:, off:off+2]
    fast_part = z[:, 362:364] - w*slow
    if not np.isfinite(slow).all() or not np.isfinite(fast_part).all():
        raise ValueError('Nonfinite Kv7 state')
    return float(max(0., -slow.min(), slow.max()-1, -fast_part.min(), fast_part.max()-(1-w)))


def xe991_relaxation(time_s, control_pA, xe991_pA, *, cm_pF, early_s, late_s):
    """Paired cell traces. Time zero is the -20 to -60 mV step. Outward current positive.

    Both supplied intervals are half-open, after the capacitive transient.
    Published windows are unknown. No hidden default or ideal-block assumption.
    """
    t, ctrl, drug = (np.asarray(x, dtype=float) for x in (time_s, control_pA, xe991_pA))
    cm = _number(cm_pF, 'cell capacitance')
    if (cm <= 0 or t.ndim != 1 or ctrl.shape != t.shape or drug.shape != t.shape
            or not np.isfinite([t, ctrl, drug]).all() or np.any(np.diff(t) <= 0)):
        raise ValueError('Use paired finite pA samples, positive pF and increasing time in seconds')
    a, b = early_s
    c, d = late_s
    if not 0 < a < b <= c < d <= evidence()['readout']['duration_s']:
        raise ValueError('Supply ordered nonoverlapping windows inside the 4 s step')
    early, late = (t >= a) & (t < b), (t >= c) & (t < d)
    if not early.any() or not late.any():
        raise ValueError('Missing current samples in a requested window')
    before, after = (float(x[early].mean() - x[late].mean()) for x in (ctrl, drug))
    return dict(control_relaxation_pA=before, xe991_relaxation_pA=after,
                sensitive_pA=before-after, sensitive_pA_per_pF=(before-after)/cm)
