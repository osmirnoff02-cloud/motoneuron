"""Extract only analysis inputs from a completed MN01.1 S2 Q5 series.

Use with a local copy of the ORIGINAL native archive. The public analysis
starts with the saved summaries instead. This program never starts a solver.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

DAY = 288  # intervals of five minutes per model day
FIELDS = ['nuclear_TDP', 'STMN2_mRNA', 'STMN2_body_proxy',
          'STMN2_axon_proxy', 'regrowth_support_index']
MARKERS = ['STMN2_mRNA', 'cryptic_change', 'STMN2_body_proxy', 'STMN2_axon_proxy']


def sha(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def load(f):
    return json.loads(f.read_bytes())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def archive(root, output):
    end = load(root / 'preliminary_complete.json')
    require(end['preliminary'] and not end['admitted'] and
            end['plan'] == sha(root / 'plan.json'), 'Wrong protocol')
    for key, digest in end['reports'].items():
        p = (root / key.replace(chr(92), '/')).resolve()
        require(p.is_relative_to(root.resolve()) and sha(p) == digest, 'Changed report')
    blocks = root / 'stmn2/blocks'
    events = [row for row in map(json.loads, (root / 'events.jsonl').read_bytes().splitlines())
              if row['phase'] == 'preliminary_stmn2_verified']
    require(len(events) == len({row['node'] for row in events}) == 360, 'Wrong block count')
    order = {row['node']: i for i, row in enumerate(events, 1)}
    nodes, ledger = {}, []
    for i, row in enumerate(events, 1):
        key = row['node']
        require(len(key) == 64 and all(c in '0123456789abcdef' for c in key), 'Invalid node')
        block = blocks / key
        seal = load(block / 'seal.json')
        require(all(Path(k).name == k and sha(block / k) == h for k, h in seal.items()),
                f'Block {i} integrity')
        req = load(block / 'protocol.json')
        spec = req['spec']
        par = spec['parent']
        profile = spec['profile']
        meta = load(block / 'metrics.json')
        require(meta['checks'] == 578 and
                meta['provenance']['parent_sha256'] == sha(blocks / par / 'seal.json'),
                f'Block {i} parent')
        start = int(meta['initial'] / 3600 - 12)
        stop = int(row['elapsed_h'])
        require(start + meta['duration'] / 3600 == stop, 'Time mismatch')
        with np.load(block / 'trace.npz', allow_pickle=False) as tr:
            t = tr['time_s']
            grid = np.arange((start+12)*3600, (stop+12)*3600+1, 300.)
            idx = np.searchsorted(t, grid)
            require(np.array_equal(t[idx], grid), 'Missing sample')
            y = tr['state'][idx]
            cols = list(tr['columns'])
            require(cols[10:14] == FIELDS[1:], 'Unexpected layout')
            ci = cols.index('STMN2_cryptic_RNA')
            pi = cols.index('STMN2_nuclear_productive_RNA')
            total = y[:, 6] + y[:, 7]
            nodes[key] = np.column_stack((total*y[:, 320], y[:, 10:14], y[:, ci],
                                          y[:, pi], total, y[:, 321], y[:, 50]))
        serial = order.get(par, 0)
        require(serial < i and (serial > 0 or start == 0), 'Bad ancestry')
        ledger.append([i, serial, start, stop, profile.get('tardbp', 1.), profile['delivery'],
                       req['solver']['max_step_s'], meta['solver']['steps'],
                       meta['solver']['rejected'], sha(block / 'seal.json')])
    require(sum(row[3]-row[2] for row in ledger) == 8784, 'Wrong total duration')
    paths = {'control': '4G/control', 'production': '4D/production',
             'transport': '4V/transport', 'both': '4V/both'}
    for name in ('production', 'transport', 'neither', 'both'):
        paths['restore_'+name] = '4V/restore_'+name
    for level in ('0.94', '0.85', '0.5', '0.25', '0.0'):
        paths['isolated_'+level] = '4G/'+level
    chains, values = {}, {}
    for name, stem in paths.items():
        visits = load(root / (stem+'.json'))
        chain = chains[name] = [order[v['node']] for v in visits]
        pieces = []
        for n, v in enumerate(visits):
            arr = nodes[v['node']]
            require(v['seal'] == ledger[chain[n]-1][-1] and
                    ledger[chain[n]-1][1] == (chain[n-1] if n else 0), 'Visit mismatch')
            require(not pieces or np.array_equal(arr[0], pieces[-1][-1]), 'Broken join')
            pieces.append(arr[1:] if n else arr)
        values[name] = np.vstack(pieces)
    require(set(sum(chains.values(), [])) == set(range(1, 361)), 'Incomplete paths')
    output.mkdir(parents=True, exist_ok=False)
    with (output / 'blocks.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow('block parent start_h end_h production delivery max_step_s steps rejected seal_sha256'.split())
        writer.writerows(ledger)
    stats = {name: summarize(name, v, values['control']) for name, v in values.items()}
    # Part B used all native samples over hours 48-96, including off-grid samples.
    b = {}
    for level in ('1.0', '0.94', '0.85', '0.5', '0.25', '0.0'):
        obj = load(root / 'stmn2' / (level+'_achieved.json'))
        trace = obj['trace']
        b[level] = dict(means=[exposure(trace, h) for h in (24, 48)],
                        ranges=obj['achieved'])
    data = dict(receipt=sha(root/'preliminary_complete.json'), paths=chains, B=b, summaries=stats)
    (output / 'inputs.json').write_bytes((json.dumps(data, allow_nan=False, separators=(',', ':'))+'\n').encode())


def exposure(trace, hours):
    areas = []
    for (t, a), (u, b) in zip(trace, trace[1:]):
        h = min(u, hours)-t
        if h <= 0:
            break
        areas.append(h * (a + (b-a)*h/(u-t)/2))
    return math.fsum(areas)/hours


def runs_below(a, target):
    # Inclusive intervals, in five-minute offsets from the day 14 switch.
    flags = np.r_[False, a < target, False]
    edges = np.flatnonzero(flags[:-1] != flags[1:]).reshape(-1, 2)
    return [[int(i), int(j-1)] for i, j in edges]


def summarize(name, path, control):
    c = control[:len(path)]
    end = (len(path)-1)//DAY
    y = path[:, :5] / c[:, :5]
    rows = dict(zip(FIELDS, y.T))
    rows.update(cryptic_pool=path[:, 5], cryptic_control=c[:, 5],
                cryptic_change=path[:, 5]-c[:, 5], productive_nuclear_RNA=path[:, 6]/c[:, 6],
                intact_TDP_U_plus_P=path[:, 7]/c[:, 7], precursor=path[:, 8]/c[:, 8],
                capacity=path[:, 9]/c[:, 9])
    result = dict(daily={k: v[::DAY].tolist() for k, v in rows.items()})
    follow = name.startswith(('restore_', 'isolated_'))
    if follow:
        result['below90'] = {k: runs_below(rows[k][14*DAY:], .90) for k in FIELDS[1:4]}
        result['belowHalf'] = {k: runs_below(rows[k][14*DAY:], (1 + rows[k][14*DAY])/2)
                               for k in FIELDS if rows[k][14*DAY] < 1}
    result['windows'] = windows = {}
    for day in (range(14, end+1) if follow else [14]):
        sl = slice((day-1)*DAY, day*DAY+1)
        axon = y[sl, 3]
        def average(a):
            return float((math.fsum(a[1:-1]) + .5*(a[0]+a[-1]))/DAY)
        windows[str(day)] = dict(mean_markers={k: average(rows[k][sl]) for k in MARKERS},
                                 min_axonal=float(min(axon)), max_axonal=float(max(axon)),
                                 mean_exposure=exposure(list(enumerate_hours(axon)), 24))
    days = [14, 16, 21, 28, 35, 42] if name.startswith('isolated_') else (
        [16, 21, 28] if follow else [2, 7, 14])
    result['injuries'] = injuries = {}
    for day in days:
        a = y[(day-2)*DAY:day*DAY+1, 3]
        trace = list(enumerate_hours(a))
        injuries[str(day)] = [float(min(a)), float(max(a)), exposure(trace, 24), exposure(trace, 48)]
    return result


def enumerate_hours(values):
    return ((i/12., float(z)) for i, z in enumerate(values))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    archive(args.root, args.new_output)
