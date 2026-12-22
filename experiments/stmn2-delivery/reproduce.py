"""Reproduce the eight analyses from compact observations. No model execution."""
import argparse
import csv
import io
import json
import math
import statistics
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RNA, BODY, AX = 'STMN2_mRNA', 'STMN2_body_proxy', 'STMN2_axon_proxy'
GROWTH = 'regrowth_support_index'
MARKERS = (RNA, 'cryptic_change', BODY, AX)
POWERS = (.5, 1., 2.)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def load(name):
    return json.loads((HERE / 'data' / (name + '.json')).read_bytes())


def verify_schedule(settings, data):
    with (HERE / 'data/blocks.csv').open(encoding='utf8', newline='') as f:
        rows = {int(v['block']): v for v in csv.DictReader(f)}
    require(set(rows) == set(range(1, 361)), 'Block sequence')
    require(sum(int(v['end_h']) - int(v['start_h']) for v in rows.values()) == 8784,
            'Integrated hours')
    require(len({v['seal_sha256'] for v in rows.values()}) == 360, 'Repeated block')
    require(settings['preliminary'] and not settings['admitted'], 'Series status')
    paths = data['paths']
    require(set(sum(paths.values(), [])) == set(rows), 'Incomplete coverage')
    for name, chain in paths.items():
        parent = start = 0
        last = dict(control=42, production=30, transport=14, both=14).get(name, 28)
        for n in chain:
            v = rows[n]
            if name.startswith('isolated_'):
                last = 42
                pair = [1, settings['delivery'][name[9:]] if start < 336 else 1]
            elif name.startswith('restore_'):
                pair = settings['formation']['both'] if start < 336 else settings['restoration'][name[8:]]
            else:
                pair = settings['formation'][name]
            require([float(v[k]) for k in ('production', 'delivery')] == pair, f'Inputs at {n}')
            require(float(v['max_step_s']) == (150 if n in (8, 20) else 300)
                    and int(v['rejected']) == 0, f'Step history at {n}')
            require(int(v['parent']) == parent and int(v['start_h']) == start, f'Join at {n}')
            parent, start = n, int(v['end_h'])
        require(start == last * 24 and len(data['summaries'][name]['daily'][RNA]) == last+1,
                f'Duration of {name}')


def anchors(ref):
    out = {}
    for name, g in ref['beccari']['human'].items():
        rows = g['fate_pct']
        a = out[name] = {key: statistics.fmean(row[i]/math.fsum(row) for row in rows)
                         for i, key in enumerate(('regeneration', 'stall', 'fragmentation'))}
        for h in ('24', '48'):
            a['mean_positive_'+h+'h_um'] = g[h]['mean_um']
        for distance, n in g['48']['reach_n'].items():
            a['reach_'+distance] = n/g['48']['n']
    return out


def mix(a, field, weight):
    return (1-weight)*a['KO'][field]+weight*a['WT'][field]


def assay48(a, x24, x48, distance):
    # Separate exponents for fate and for the distribution of positive lengths.
    keys = ('regeneration', 'mean_positive_48h_um', 'reach_'+distance)
    shapes = []
    for p, q in product(POWERS, repeat=2):
        obs = [mix(a, k, w) for k, w in zip(keys, (x24**p, x48**q, x48**q))]
        ratios = [val/a['WT'][k] for val, k in zip(obs, keys)]
        ratios.append(obs[0]*obs[2]/(a['WT'][keys[0]]*a['WT'][keys[2]]))
        shapes.append(ratios)
    counts = {str(m): [sum(min(v[:n]) >= 1-m for v in shapes) for n in (3, 4)]
              for m in (.1, .05, .2)}
    return dict(ratios=shapes, counts=counts)


def scores(a, lo, hi, mean24, mean48):
    if lo < 0 or hi > 1:
        return None
    return {s: assay48(a, mean24, mean48, s) for s in ('250', '500')}


def assay24(a, window):
    if window['min_axonal'] < 0 or window['max_axonal'] > 1:
        return None
    result = {}
    for key, label in [('regeneration', 'growth'), ('mean_positive_24h_um', 'length')]:
        result[label] = [mix(a, key, window['mean_exposure']**p)/a['WT'][key] for p in POWERS]
    return result


def sustained(last, n, step_h, initial, missing=()):
    first = 1+last
    if first >= n:
        return ['not_sustained', None]
    if initial is None or any(i >= first for i in missing):
        return ['incomplete_window_coverage', None]
    if first == 0:
        return ['already_at_target', 0.]
    return ['reached' if initial < .9 else 'reentered', first*step_h]


def events(series, assays):
    n = len(series['daily'][RNA])-14
    result = {}
    for k, runs in series['below90'].items():
        result[k] = sustained(runs[-1][-1] if runs else -1, 288*(n-1)+1, 1/12, series['daily'][k][14])
    for k in ('growth', 'length'):
        v = [min(assays[str(d)][k]) if assays[str(d)] else None for d in range(14, n+14)]
        last = max((i for i, z in enumerate(v) if z is not None and z < .9), default=-1)
        result[k] = sustained(last, n, 24, v[0], [i for i, z in enumerate(v) if z is None])
    return result


def rho(x, y):
    def rank(values):
        order = sorted(values)
        return [order.index(v)+(order.count(v)-1)/2 for v in values]
    if min(len(set(x)), len(set(y))) < 2:
        return None
    return statistics.correlation(rank(x), rank(y))


def panel(series, assays, day):
    labels = [name for name in series if day in assays[name]
              and not (day == '14' and name.startswith('restore_'))]
    keep = [name for name in labels if assays[name][day]]
    stats = {}
    for k in MARKERS:
        x = [series[name]['windows'][day]['mean_markers'][k] for name in keep]
        stats[k] = dict(span=max(x)-min(x), distinct=len(set(x)))
        for readout in ('growth', 'length'):
            y = [min(assays[name][day][readout]) for name in keep]
            stats[k][readout] = rho(x, y)
    return dict(included=keep, excluded=[k for k in labels if k not in keep], stats=stats)


def diagnose(p, series, ref):
    d = series['production']['daily']
    x = d['nuclear_TDP'][14]
    b = p['autoregulation']
    low, high = b['minimum_capacity'], b['maximum_capacity']
    gain = low+(high-low)/(1+(high-1)/(1-low)*x**b['hill'])
    cfg = p['stmn2_parameters']
    h = cfg['tdp_hill']
    k = cfg['tdp_half_relative']**h

    def productive(t):
        return (1+k)*t**h/(t**h+k)

    gaps = {day: [None if observed is None else 100*d[key][int(day)]-observed
                  for key, observed in zip((RNA, BODY), vals)]
            for day, vals in ref['gray']['fig1A_pct'].items()}
    return dict(gap_pp=gaps, day14_gain=gain, approximate_capacity=.25*gain,
                productive_at_day14=productive(x), illustrative_at_023=productive(.23),
                separate_chip_RNA_gap_pp=100*(d[RNA][14]-ref['gray']['fig2D_ratios']['TDP43_KD']['FL_RNA']))


def analyse():
    data, p, ref = map(load, ('inputs', 'protocol', 'reference'))
    verify_schedule(p, data)
    s = data['summaries']
    a = anchors(ref)
    grid = {k: scores(a, 0, 1, *v['means']) for k, v in data['B'].items()}
    injury, half, windows, delays = {}, {}, {}, {}
    for name, v in s.items():
        injury[name] = {d: scores(a, *w) for d, w in v['injuries'].items()}
        windows[name] = {d: assay24(a, w) for d, w in v['windows'].items()}
        if 'below90' in v:
            delays[name] = events(v, windows[name])
            limit = (len(v['daily'][RNA])-15)*288
            half[name] = {k: (None if runs and runs[-1][1] == limit else
                              (runs[-1][1]+1)/12 if runs else 0)
                          for k, runs in v['belowHalf'].items()}
    panels = {str(day): panel(s, windows, str(day)) for day in (14, 15, 17, 21, 28, 35, 42)}
    # A reports the printed percentages. The interpolations normalize each
    # differentiation to unit mass first, compensating for decimal rounding.
    observed = {}
    for name, g in ref['beccari']['human'].items():
        observed[name] = dict(a[name])
        for i, field in enumerate(('regeneration', 'stall', 'fragmentation')):
            observed[name][field] = statistics.fmean(row[i] for row in g['fate_pct'])/100
    result = dict(anchors=observed, normalized=a, grid=grid, injuries=injury, sustained_half_h=half,
                  comparison=diagnose(p, s, ref), assays24=windows, sustained90=delays, panels=panels)
    return s, result, ref


def figure(title, lines, dot=None, start=0):
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 376" role="img">',
             f'<title>{title}</title>', '<rect width="100%" height="100%" fill="#fcf8f4"/>',
             '<g font-family="Arial,sans-serif" font-size="14" fill="#271c28">',
             f'<text x="25" y="33" font-size="21" font-weight="bold">{title}</text>']
    end = len(lines[0][1])-1

    def x(day):
        return 68+(day-start)*664/(end-start)

    def y(z):
        return 296-212*z

    for v in range(0, 101, 25):
        h = y(v/100)
        parts += [f'<path d="M68 {h}h664" stroke="#d4cdc5"/>',
                  f'<text x="56" y="{h+5}" text-anchor="end">{v}%</text>']
    for i in range(start, end+1, 5 if end == 30 else 2):
        parts.append(f'<text x="{x(i):.2f}" y="319" text-anchor="middle">{i}</text>')
    parts.append('<text x="400" y="354" text-anchor="middle">Day from start of perturbation</text>')
    for i, (label, vals, color, pattern) in enumerate(lines):
        coords = ' '.join(f'{x(d):.2f},{y(vals[d]):.2f}' for d in range(start, end+1))
        parts += [f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="3" stroke-dasharray="{pattern}"/>',
                  f'<text x="{68+i*155}" y="60" fill="{color}">{label}</text>']
    if dot:
        for day, v in dot.items():
            parts.append(f'<circle cx="{x(int(day)):.2f}" cy="{y(v[0]/100):.2f}" r="5" fill="#a3215b"/>')
        parts.append('<text x="265" y="60" fill="#a3215b">Gray et al. · approx. % of plotted reference</text>')
    return ('\n'.join(parts+['</g></svg>', ''])).encode()


def render():
    series, results, ref = analyse()
    table = io.StringIO()
    writer = csv.writer(table, lineterminator='\n')
    columns = list(series['control']['daily'])
    writer.writerow(['arm', 'day']+columns)
    for name, row in series.items():
        for i, vals in enumerate(zip(*(row['daily'][k] for k in columns), strict=True)):
            writer.writerow([name, i, *vals])
    gray = ref['gray']
    daily = {n: {k: [round(x*100, 6) for x in vals] for k, vals in v['daily'].items()
                 if k in (RNA, BODY, AX, GROWTH, 'nuclear_TDP', 'intact_TDP_U_plus_P')}
             for n, v in series.items()}
    graph = dict(daily=daily, fig1A=gray['fig1A_pct'], fig1D=gray['fig1D_pct'])
    lines = [('Model · control %', series['production']['daily'][RNA], '#126857', 'none')]
    restoration = [(label, series['restore_'+key]['daily'][AX], color, pattern)
                   for key, label, color, pattern in [
                       ('both', 'Both', '#126857', 'none'), ('transport', 'Delivery only', '#2b4aa0', '9 3'),
                       ('production', 'Production only', '#a3215b', '4 3'), ('neither', 'Neither', '#5b5056', '2 5')]]
    return {'daily.csv': table.getvalue().encode(),
            'results.json': (json.dumps(results, allow_nan=False, separators=(',', ':'))+'\n').encode(),
            'study.json': (json.dumps(graph, allow_nan=False, separators=(',', ':'))+'\n').encode(),
            'rna.svg': figure('Full-length STMN2 RNA · different interventions', lines, gray['fig1A_pct']),
            'return.svg': figure('Axonal STMN2 proxy · % of control after the day 14 switch', restoration, start=14)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--output', type=Path)
    args = parser.parse_args()
    files = render()
    if args.check:
        for key, buf in files.items():
            path = (ROOT/'website/public/research/stmn2' if key == 'study.json' else HERE/'report')/key
            require(path.read_bytes() == buf, 'Different result in '+key)
        print('Verified 360 blocks, eight analyses, tables, figures and website values.')
    else:
        dest = args.output.resolve()
        require(not dest.is_relative_to(ROOT) or dest.is_relative_to(ROOT/'outputs'),
                'Use a new directory under outputs or outside the repository')
        dest.mkdir(parents=True, exist_ok=False)
        for key, buf in files.items():
            (dest/key).write_bytes(buf)
        print('Wrote', len(files), 'analysis files to', dest)
