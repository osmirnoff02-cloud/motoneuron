"""Reproduce the UNC13A splice-correction analysis from compact observations. No model execution."""
import argparse
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SITE = ROOT / 'website/public/research/unc13a'
ARMS = ('control', 'KD', 'corrected', 'delayed')
TREATED = ARMS[1:]
ARCHIVED = ('body_protein', 'terminal_protein', 'first_quanta', 'train_quanta')
EXTRA = ('productive_RNA', 'somatic_quanta')
COLORS = dict(KD='#a3215b', corrected='#2b4aa0', delayed='#126857')
LABELS = dict(KD='Deficit, no correction', corrected='Correction from the start',
              delayed='Correction from 72 h')


def require(ok, why):
    if not ok:
        raise ValueError(why)


def load(name):
    return json.loads((HERE / 'data' / (name + '.json')).read_bytes())


def measures(row):
    return dict(productive_RNA=row['productive_RNA'], body_protein=row['body_protein'],
                terminal_protein=row['terminal_protein'], first_quanta=row['pulses'][0],
                train_quanta=sum(row['pulses']), somatic_quanta=sum(row['somatic']['quanta']))


def recovery(times, values, intervention):
    """Two successive visits inside (0.9, 1.1] of control after a deficit at the intervention."""
    at = [v for t, v in zip(times, values) if t == intervention]
    if len(at) != 1 or at[0] > .9:
        return dict(status='no documented deficit at intervention')
    previous = None
    for t, v in zip(times, values):
        if t <= intervention:
            continue
        if .9 < v <= 1.1:
            if previous is not None:
                return dict(status='recovered', first_observed_h=previous, confirmed_h=t,
                            since_intervention_h=previous - intervention)
            previous = t
        else:
            previous = None
    return dict(status='right censored', last_h=times[-1])


def spike_timing(rows, visits):
    """Shift of the somatic spikes against the control of the same visit, in ms."""
    at = {(v['hours'], v['arm']): v['somatic']['soma_spike_times_s'] for v in rows}
    shift = lambda h, arm, i: round((at[h, arm][i] - at[h, 'control'][i]) * 1e3, 6)
    spread = max(max(at[h, a][i] for a in TREATED) - min(at[h, a][i] for a in TREATED)
                 for h in visits for i in range(4))
    return dict(
        spikes_per_test=4,
        control_fourth_spike_ms=[round(at[h, 'control'][3] * 1e3, 6) for h in visits],
        fourth_spike_shift_ms={arm: [shift(h, arm, 3) for h in visits] for arm in TREATED},
        largest_shift_ms=max(abs(shift(h, arm, i)) for h in visits for arm in TREATED for i in range(4)),
        largest_spread_between_treated_arms_ms=round(spread * 1e3, 6))


def hill(share, fit):
    """Response at a protein share, relative to the response at a share of 1."""
    k, n = fit['K'], fit['n']
    return (1. + k**n) / (1. + (k / share)**n)


def verify(protocol, data):
    visits, taus = protocol['visits_h'], protocol['delivery_tau_h']
    require(data['visits_h'] == visits and data['arms'] == list(ARMS), 'Schedule or arms')
    require([v['delivery_tau_h'] for v in data['series']] == taus, 'Delivery times')
    require(data['pulse_times_s'] == protocol['terminal_train']['pulse_times_s'], 'Pulse times')
    require(data['source']['report_sha256'] == protocol['source_report']['sha256'], 'Source report')
    nodes = set()
    for series in data['series']:
        rows = series['rows']
        require([(v['hours'], v['arm']) for v in rows] == [(h, a) for h in visits for a in ARMS],
                'Row order')
        for row in rows:
            require(len(row['pulses']) == 5 and all(v > 0 for v in row['pulses']), 'Terminal train')
            require(row['somatic']['soma_spikes'] == row['somatic']['process_spikes'] == 4
                    and len(row['somatic']['quanta']) == 4, 'Somatic test')
            for key in ('soma_spike_times_s', 'process_spike_times_s'):
                times = row['somatic'][key]
                require(len(times) == 4 and all(0. < a < b < .5 for a, b in zip(times, times[1:])),
                        'Spike times')
            for key in ('productive_RNA', 'body_protein', 'terminal_protein'):
                require(0. <= row[key] <= 1. + 1e-9, 'Relative pool outside range')
            nodes.add(row['node'])
        start = rows[:4]
        require(len({v['node'] for v in start}) == 1, 'Shared start')
        control = [measures(v) for v in rows if v['arm'] == 'control']
        for key in control[0]:
            values = [v[key] for v in control]
            require(max(values) - min(values) <= 1e-6 * max(values), 'Control drift in ' + key)
        require(series['restart']['comparison'] == 'passed', 'Restart check')
        require(max(abs(v) for v in series['restart']['refined_minus_default_each_quanta']) < 1e-6,
                'Refined repeat')
    require(len(nodes) == data['source']['state_nodes'] == 132, 'State nodes')


def analyse():
    protocol, data, reference = load('protocol'), load('visits'), load('reference')
    verify(protocol, data)
    visits, delay = protocol['visits_h'], protocol['arms']['delayed']['correction_from_h']
    out = {}
    for series in data['series']:
        tau = series['delivery_tau_h']
        by = {(v['hours'], v['arm']): measures(v) for v in series['rows']}
        relative = {arm: {key: [by[h, arm][key] / by[h, 'control'][key] for h in visits]
                          for key in ARCHIVED + EXTRA} for arm in TREATED}
        for arm in TREATED:
            for key in ARCHIVED:
                require(relative[arm][key] == series['archived']['relative_to_control'][arm][key],
                        'Archived ratio differs')
        found = {key: recovery(visits, relative['delayed'][key], delay) for key in ARCHIVED + EXTRA}
        require({k: found[k] for k in ARCHIVED} == series['archived']['recovery'], 'Archived recovery differs')
        body = found['body_protein']['first_observed_h']
        lag = {key: found[key]['first_observed_h'] - body for key in ARCHIVED}
        require(lag == series['archived']['lag_from_body_h'], 'Archived lag differs')
        low = {key: min((v, h) for h, v in zip(visits, relative['delayed'][key]) if h >= delay)
               for key in ('terminal_protein', 'train_quanta')}
        out[tau] = dict(
            relative_to_control=relative, recovery=found, lag_from_body_h=lag,
            delayed_minimum={k: dict(hours=h, value=v) for k, (v, h) in low.items()},
            control=by[visits[0], 'control'],
            paired_pulse_ratio={arm: [row['pulses'][1] / row['pulses'][0]
                                      for row in series['rows'] if row['arm'] == arm] for arm in ARMS},
            somatic_spikes=spike_timing(series['rows'], visits),
            refined_minus_default_max_quanta=max(
                abs(v) for v in series['restart']['refined_minus_default_each_quanta']))
    main = out[protocol['primary_delivery_tau_h']]['relative_to_control']
    fits = reference['zarebidaki_2020']['fits']
    illustration = []
    for hours in (72, 240):
        share = main['KD']['terminal_protein'][visits.index(hours)]
        illustration.append(dict(
            hours=hours, terminal_protein=round(share, 6), linear_rule=round(share, 6),
            saturating_pool=round(hill(share, fits['readily_releasable_pool']), 6),
            saturating_evoked=round(hill(share, fits['evoked_EPSC']), 6)))
    results = dict(
        model=protocol['model'], model_build=protocol['model_build'],
        source_report_sha256=protocol['source_report']['sha256'],
        visits_h=visits, correction_from_h=delay,
        series={str(k): v for k, v in out.items()},
        static_illustration=dict(
            note='Published mouse fits applied to the simulated protein share. Not a model run.',
            rows=illustration),
        limits=['linear target of the pool rule is an assumption', 'no human calibration',
                'comparisons with control mix solver configurations',
                'recovery times are limited by the visit schedule'])
    return protocol, data, reference, out, results


def table(protocol, data, out):
    visits = protocol['visits_h']
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator='\n')
    names = ('productive_RNA', 'body_protein', 'terminal_protein', 'first_quanta', 'train_quanta',
             'somatic_quanta')
    writer.writerow(['delivery_tau_h', 'hours', 'arm', 'cryptic_RNA', *names, 'soma_spikes',
                     'soma_fourth_spike_ms', *('rel_' + v for v in names)])
    for series in data['series']:
        tau = series['delivery_tau_h']
        for row in series['rows']:
            m = measures(row)
            i = visits.index(row['hours'])
            rel = ([1.] * len(names) if row['arm'] == 'control' else
                   [out[tau]['relative_to_control'][row['arm']][k][i] for k in names])
            writer.writerow([tau, row['hours'], row['arm'], repr(row['cryptic_RNA']),
                             *(repr(m[k]) for k in names), row['somatic']['soma_spikes'],
                             f"{row['somatic']['soma_spike_times_s'][3] * 1e3:.6f}",
                             *(f'{v:.6f}' for v in rel)])
    return buf.getvalue().encode()


def figure(title, visits, curves, delay, floor=.3):
    width, height, left, top = 760, 420, 70, 60
    x = lambda h: left + h / visits[-1] * 620
    y = lambda v: top + (1.05 - v) / (1.05 - floor) * 300
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
             'font-family="Arial, sans-serif" font-size="14">',
             '<rect width="100%" height="100%" fill="#fffdf9"/>',
             f'<text x="{left}" y="30" font-size="17" font-weight="bold">{title}</text>', '<g>']
    for v in (.4, .6, .8, 1.):
        parts.append(f'<line x1="{left}" x2="{left + 620}" y1="{y(v):.2f}" y2="{y(v):.2f}" stroke="#ded6cf"/>')
        parts.append(f'<text x="{left - 10}" y="{y(v) + 5:.2f}" text-anchor="end">{v * 100:.0f}%</text>')
    parts.append(f'<line x1="{left}" x2="{left + 620}" y1="{y(.9):.2f}" y2="{y(.9):.2f}" '
                 'stroke="#5b5056" stroke-dasharray="3 4"/>')
    parts.append(f'<text x="{left + 620}" y="{y(.9) - 6:.2f}" text-anchor="end" fill="#5b5056">90% of control</text>')
    parts.append(f'<line x1="{x(delay):.2f}" x2="{x(delay):.2f}" y1="{top}" y2="{top + 300}" '
                 'stroke="#126857" stroke-dasharray="6 4"/>')
    parts.append(f'<text x="{x(delay) + 6:.2f}" y="{top + 14}" fill="#126857">correction starts</text>')
    for h in (0, 24, 48, 72, 96, 120, 144, 168, 240):
        parts.append(f'<text x="{x(h):.2f}" y="{top + 322}" text-anchor="middle">{h}</text>')
    parts.append(f'<text x="{left + 310}" y="{top + 346}" text-anchor="middle">Hours</text>')
    for i, (name, values) in enumerate(curves.items()):
        points = ' '.join(f'{x(h):.2f},{y(v):.2f}' for h, v in zip(visits, values))
        parts.append(f'<polyline fill="none" stroke="{COLORS[name]}" stroke-width="2.5" points="{points}"/>')
        for h, v in zip(visits, values):
            parts.append(f'<circle cx="{x(h):.2f}" cy="{y(v):.2f}" r="3" fill="{COLORS[name]}"/>')
        parts.append(f'<text x="{left + 14}" y="{top + 246 + 18 * i}" fill="{COLORS[name]}">{LABELS[name]}</text>')
    return ('\n'.join(parts + ['</g></svg>', ''])).encode()


def render():
    protocol, data, reference, out, results = analyse()
    visits, delay = protocol['visits_h'], protocol['arms']['delayed']['correction_from_h']
    main = out[protocol['primary_delivery_tau_h']]['relative_to_control']
    keys = ('productive_RNA', 'body_protein', 'terminal_protein', 'first_quanta', 'train_quanta',
            'somatic_quanta')
    graph = dict(
        visits_h=visits, correction_from_h=delay,
        series={str(tau): {arm: {k: [round(v * 100, 4) for v in out[tau]['relative_to_control'][arm][k]]
                                 for k in keys} for arm in TREATED} for tau in out},
        halo=reference['keuss_2026']['halo_tdp43_time_course'])
    dump = lambda v: (json.dumps(v, allow_nan=False, separators=(',', ':')) + '\n').encode()
    return {'visits.csv': table(protocol, data, out),
            'results.json': dump(results),
            'study.json': dump(graph),
            'release.svg': figure('Release over five terminal pulses · % of control · delivery 4 h',
                                  visits, {k: main[k]['train_quanta'] for k in TREATED}, delay),
            'protein.svg': figure('UNC13A at the terminal · % of control · delivery 4 h',
                                  visits, {k: main[k]['terminal_protein'] for k in TREATED}, delay)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--output', type=Path)
    args = parser.parse_args()
    files = render()
    if args.check:
        for key, buf in files.items():
            path = (SITE if key == 'study.json' else HERE / 'report') / key
            require(path.read_bytes() == buf, 'Different result in ' + key)
        print('Verified 156 observations, three delivery times, tables, figures and website values.')
    else:
        dest = args.output.resolve()
        require(not dest.is_relative_to(ROOT) or dest.is_relative_to(ROOT / 'outputs'),
                'Use a new directory under outputs or outside the repository')
        dest.mkdir(parents=True, exist_ok=False)
        for key, buf in files.items():
            (dest / key).write_bytes(buf)
        print('Wrote', len(files), 'analysis files to', dest)
