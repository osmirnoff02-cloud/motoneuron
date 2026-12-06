"""[codex] 2026-12-03. REST-ANALYSIS-001: source-reviewed roles, no trajectory exclusions.

Read-only diagnostic for committed REST-FIX-005 windows. A partial role catalogue
can reject a candidate through reviewed physical drift, but cannot certify rest.
Unknown states remain assessed and listed separately; counters and pulse labels
are retained in integration and balance checks. No model imports or integration.
"""
import argparse
from collections import Counter
from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = Path(__file__).with_name('roles.json')


def digest(data):
    return sha256(data).hexdigest()


def schema_hash(columns):
    return digest(json.dumps(list(columns), ensure_ascii=False, separators=(',', ':')).encode())


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def checked_path(root, name):
    p = (root / name).resolve()
    if not p.is_relative_to(root.resolve()):
        raise ValueError('Artifact escapes run directory')
    return p


def roles(columns, registry):
    if schema_hash(columns) != registry['schema_sha256']:
        raise ValueError('Unreviewed state layout')
    out = ['unreviewed'] * len(columns)
    seen = set()
    for item in registry['entries']:
        i = item['index']
        if i in seen or not 0 <= i < len(columns) or columns[i] != item['name']:
            raise ValueError('Ambiguous role entry')
        if item['role'] not in ('physical', 'counter', 'passive_label'):
            raise ValueError('Unknown role')
        seen.add(i)
        out[i] = item['role']
    return np.asarray(out)


def verify_sources(registry, recorded):
    for name, expected in registry['source_sha256'].items():
        if recorded.get(name) != expected:
            raise ValueError('Reviewed source differs from run: ' + name)
        if digest((ROOT / name).read_bytes()) != expected:
            raise ValueError('Reviewed local source changed: ' + name)


def load_window(run, lo, hi, registry):
    """Snapshot markers once; verify ancestry globally, all artifacts in this window.

    This does not reverify artifacts of blocks outside the requested window.
    Atomic commit markers, not live partial attempts, define the snapshot.
    """
    run = Path(run).resolve()
    protocol_hash = digest((run / 'protocol.json').read_bytes())
    selected, marker_hashes = [], {}
    cursor, predecessor = None, None
    for i, path in enumerate(sorted(run.glob('commit_*.json'))):
        raw = path.read_bytes()
        row = json.loads(raw)
        if row['index'] != i or row['protocol_sha256'] != protocol_hash:
            raise ValueError('Invalid committed history')
        if cursor is not None and (row['start_s'] != cursor or row['input_checkpoint_sha256'] != predecessor):
            raise ValueError('Broken block ancestry')
        cursor = row['end_s']
        predecessor = row['artifacts'][row['checkpoint']]
        # Strict overlap avoids loading an unnecessary neighbouring hour.
        if row['end_s'] > lo and row['start_s'] < hi:
            selected.append((path, row))
            marker_hashes[str(path.relative_to(ROOT))] = digest(raw)
    if not selected:
        raise ValueError('No committed window')
    times, states, columns, configs = [], [], None, []
    for marker, row in selected:
        b = checked_path(run, row['checkpoint']).parent
        trace = cfg = checkpoint = sources = None
        # Hash and parse the SAME bytes to avoid a verify/read race.
        for name, expected in row['artifacts'].items():
            p = checked_path(run, name)
            data = p.read_bytes()
            if digest(data) != expected:
                raise ValueError('Corrupt artifact: ' + str(p))
            if p == b / 'trace.npz':
                with np.load(io.BytesIO(data), allow_pickle=False) as z:
                    trace = (z['time_s'].copy(), z['state'].copy(), z['columns'].tolist())
            elif p == b / 'config.json':
                cfg = json.loads(data)
            elif name == row['checkpoint']:
                checkpoint = json.loads(data)
            elif p.name.endswith('_sources.json'):
                sources = json.loads(data)
        if any(v is None for v in (trace, cfg, checkpoint, sources)):
            raise ValueError('Missing committed trace/config/checkpoint/sources')
        verify_sources(registry, sources)
        t, x, c = trace
        if checkpoint['time_s'] != row['end_s'] or t[0] != row['start_s'] or t[-1] != row['end_s']:
            raise ValueError('Block clock mismatch')
        if columns is None:
            columns = c
            roles(c, registry)
        elif c != columns:
            raise ValueError('Column order changed')
        mc = cfg['shared_redox']['mitochondria']
        configs.append((mc['parameters']['capacity_drag'], mc['reference']['functional_ref']))
        if configs[-1] != configs[0]:
            raise ValueError('Capacity reference changed')
        if times:
            if t[0] != times[-1][-1] or not np.array_equal(x[0], states[-1][-1]):
                raise ValueError('Discontinuous state')
            t, x = t[1:], x[1:]
        times.append(t)
        states.append(x)
    return np.concatenate(times), np.concatenate(states), columns, configs[0], dict(
        run=str(run), protocol_sha256=protocol_hash, selected_marker_sha256=marker_hashes,
        verified_blocks=len(selected), scope='All markers: sequence/ancestry; all artifacts of selected blocks only')


def assess(t, x, columns, registry, lo, hi, floor=1e-6):
    if not np.isfinite([lo, hi, floor]).all() or hi <= lo or floor <= 0:
        raise ValueError('Invalid window or diagnostic scale')
    if x.ndim != 2 or x.shape != (len(t), len(columns)):
        raise ValueError('State dimensions differ')
    if not np.isfinite(t).all() or not np.isfinite(x).all() or np.any(np.diff(t) <= 0):
        raise ValueError('Nonfinite data or nonincreasing clock')
    take = (t >= lo) & (t <= hi)
    tw, a = t[take], x[take]
    if len(tw) < 3 or tw[0] != lo or tw[-1] != hi:
        raise ValueError('Requested window is not fully covered at both endpoints')
    role = roles(columns, registry)
    # Same sample-based metric as the prior report; not a time-weighted replacement.
    mean = a.mean(0)
    tc = (tw - tw.mean()) / 86400.
    slope = (tc[:, None] * (a - mean)).sum(0) / np.dot(tc, tc)
    rng = np.ptp(a, axis=0)
    scale = np.maximum(np.abs(mean), floor)
    relative_slope, relative_range = slope / scale, rng / scale
    fail = (np.abs(relative_slope) > .001) | (relative_range > .01)
    records = []
    for i, name in enumerate(columns):
        assessed = role[i] in ('physical', 'unreviewed')
        records.append(dict(index=i, name=name, role=str(role[i]), assessed=assessed,
            mean=float(mean[i]), absolute_slope_per_day=float(slope[i]),
            absolute_range=float(rng[i]), diagnostic_scale=float(scale[i]),
            small=bool(abs(mean[i]) < floor), trend_pct_day=float(100*relative_slope[i]),
            range_rel=float(relative_range[i]), diagnostic_failing=bool(assessed and fail[i])))
    physical_bad = int((fail & (role == 'physical')).sum())
    return dict(author='codex', date='2026-12-03', method='REST-ANALYSIS-001',
        window_h=[lo/3600., hi/3600.], samples=len(tw), schema_sha256=schema_hash(columns),
        roles=dict(Counter(role.tolist())), assessed=int(np.isin(role, ['physical','unreviewed']).sum()),
        reviewed_physical_failing=physical_bad,
        unreviewed_failing=int((fail & (role == 'unreviewed')).sum()),
        acceptance='not_certified',
        limits=['Role review is partial; unreviewed states are not classified as physical by default.',
                'The 1e-6 scale in each native unit is diagnostic, not a physiological tolerance.',
                'No positive rest certificate, balance re-evaluation, or perturbation test is issued.'],
        criteria=dict(range_rel=.01, abs_trend_per_day=.001, diagnostic_native_unit_floor=floor),
        columns=records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--window-h', type=float, nargs=2, required=True, help='absolute model hours')
    p.add_argument('--registry', type=Path, default=REGISTRY)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    registry_bytes = a.registry.read_bytes()
    registry = json.loads(registry_bytes)
    lo, hi = np.asarray(a.window_h)*3600.
    t, x, cols, capacity_ref, provenance = load_window(a.run, lo, hi, registry)
    out = assess(t, x, cols, registry, lo, hi)
    out['registry_sha256'] = digest(registry_bytes)
    out['analyzer_sha256'] = digest(Path(__file__).read_bytes())
    out['provenance'] = provenance
    z = x[(t >= lo) & (t <= hi)]
    start = cols.index('mito_soma_H')
    q = z[:, start:start+21].reshape(-1,3,7)
    drag, reference = capacity_ref
    capacity = q[:,:,0]*(1-drag*q[:,:,1]/np.maximum(q[:,:,0]+q[:,:,1], 1e-300))/reference
    out['capacity'] = dict(start=capacity[0].tolist(), end=capacity[-1].tolist(),
        minimum=capacity.min(0).tolist(), below_095=bool((capacity < .95).any()))
    with a.output.open('x', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, allow_nan=False, indent=1)
        f.write('\n')
    print(json.dumps({k:out[k] for k in ('window_h','roles','reviewed_physical_failing','acceptance','capacity')}))


if __name__ == '__main__':
    main()
