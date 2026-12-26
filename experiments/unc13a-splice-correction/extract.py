"""Extract compact observations from the archived UNC13A series report.

The native report is outside this package. This script documents how
data/visits.json was derived from it. It writes only to a new directory.
"""
import argparse
import hashlib
import json
from pathlib import Path

ARMS = ('control', 'KD', 'corrected', 'delayed')
VISITS = (0, 6, 12, 24, 48, 72, 78, 84, 96, 120, 144, 168, 240)
DELIVERY = (2, 4, 8)
PULSES = (.1, .2, .3, .4, .5)
REPORT_SHA256 = 'bcd8bc844f74ed30cc88c0df51e5ffdd4c2c8c868aa41330f519e36264d23e3f'


def require(ok, why):
    if not ok:
        raise ValueError(why)


def arm_row(hours, name, arm):
    state = arm['before_train']
    require(state['body_protein'] == arm['body_protein'], 'Body protein record')
    require(state['terminal_protein'] == arm['terminal_protein'], 'Terminal protein record')
    pulses = [v['expected_quanta'] for v in arm['pulses']]
    require(len(pulses) == 5, 'Five imposed pulses')
    start = state['time_s']
    require(all(abs(v['time_s'] - start - t) < 1e-6 for v, t in zip(arm['pulses'], PULSES)),
            'Pulse times')
    require(all(v['origin'] == 'imposed_terminal_AP' for v in arm['pulses']), 'Pulse origin')
    require(pulses[0] == arm['first_quanta'], 'First pulse record')
    require(sum(pulses) == arm['train_quanta'], 'Train record')
    somatic = arm['propagated']
    quanta = [v['expected_quanta'] for v in somatic['release']]
    for times in somatic['spikes_s'].values():
        require(all(0. < a < b < .5 for a, b in zip(times, times[1:])), 'Spike times within the test')
    return dict(
        hours=hours, arm=name, node=arm['node'],
        productive_RNA=state['productive_RNA'], cryptic_RNA=state['cryptic_RNA'],
        body_protein=state['body_protein'], terminal_protein=state['terminal_protein'],
        competent_quanta=state.get('competent_quanta'), blocked_quanta=state.get('blocked_quanta'),
        pulses=pulses,
        somatic=dict(soma_spikes=len(somatic['spikes_s']['soma']),
                     process_spikes=len(somatic['spikes_s']['process']),
                     soma_spike_times_s=somatic['spikes_s']['soma'],
                     process_spike_times_s=somatic['spikes_s']['process'],
                     quanta=quanta, baseline_mV=somatic['baseline_mV']))


def extract(report):
    raw = Path(report).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == REPORT_SHA256, 'Unexpected report')
    data = json.loads(raw)
    require(data['model_release'] == 'expected vesicles and ACh quantal equivalents', 'Release unit')
    series = {}
    nodes = set()
    for result in data['results']:
        tau = result['tau_h']
        require([v['hours'] for v in result['visits']] == list(VISITS), 'Visit schedule')
        rows = []
        for visit in result['visits']:
            require(tuple(visit['arms']) == ARMS, 'Arms')
            for name in ARMS:
                rows.append(arm_row(visit['hours'], name, visit['arms'][name]))
        nodes.update(v['node'] for v in rows)
        checks = result['restart']
        series[tau] = dict(
            delivery_tau_h=tau, rows=rows,
            archived=dict(recovery=result['recovery'], lag_from_body_h=result['lag_from_body_h'],
                          relative_to_control=result['relative_to_control']),
            restart=dict(comparison=checks['comparison'],
                         refined_minus_default_each_quanta=checks['refined_minus_default_each_quanta']))
    require(tuple(sorted(series)) == DELIVERY, 'Delivery times')
    return dict(
        source=dict(report_sha256=REPORT_SHA256, report_bytes=len(raw),
                    release_unit='expected vesicles, ACh quantal equivalents',
                    state_nodes=len(nodes)),
        arms=list(ARMS), visits_h=list(VISITS), pulse_times_s=list(PULSES),
        series=[series[v] for v in DELIVERY])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = extract(args.report)
    args.output.mkdir(parents=True, exist_ok=False)
    text = json.dumps(data, indent=1, allow_nan=False) + '\n'
    (args.output / 'visits.json').write_bytes(text.encode('utf8'))
    print(json.dumps(dict(rows=sum(len(v['rows']) for v in data['series']), bytes=len(text))))


if __name__ == '__main__':
    main()
