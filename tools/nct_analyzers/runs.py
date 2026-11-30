"""[claude] 2026-11-28. Readers of saved results with verified passports (N07.2.1).  Read-only; nothing is integrated; importing runs nothing.

  series_run(tag)        a finished job of the 2026-11-21 load x redox x carbon series (prep_*, load_*): trace + done + checkpoint + config
  series_short(combo)    the 0-120 s ordinary / strict pair of the same series
  codex_run(name)        the short traces of data/2026-11-28-nct-integration (Codex): the NPZ carry no names and no config; the passport is
                         restored from the linked checkpoint, the construction record and the text of the run script, with stated limits
  export_metadata(z)     what a future job should save next to a trajectory (passport + name table) from the result of the model call

Every reader checks the link trajectory -> checkpoint -> schema -> configuration and refuses on a mismatch.  The configuration is always the
one saved by the run (or restored with a written rule); the working tree is never used as a source of parameters.
"""
from pathlib import Path
import hashlib
import json
import re
import numpy as np
import schema as sc
from schema import SchemaError
import metrics as mt

B = Path(__file__).resolve().parent
ROOT = B.parents[1]
SERIES = ROOT / 'data' / '2026-11-21-nct-loads-redox-carbon'
RUNS = SERIES / 'runs'
SNAP = ROOT / 'tmp' / 'runtime-nct-loads-20261121_claude'
SNAP_LAYOUT = SNAP / 'data' / 'neuron-model' / 'state_layout_v1.json'
SNAP_API = SNAP / 'data' / 'neuron-model' / 'model_api.py'
SNAP_HOST = SNAP / 'data' / '2026-10-28-takeuchi-balaji' / 'adaptive_recycling_neuron.py'      # the host that computes the configuration fingerprint
LIVE_LAYOUT = ROOT / 'runtime' / 'data' / 'neuron-model' / 'state_layout_v1.json'
LIVE_API = ROOT / 'runtime' / 'data' / 'neuron-model' / 'model_api.py'
LIVE_HOST = ROOT / 'runtime' / 'data' / '2026-10-28-takeuchi-balaji' / 'adaptive_recycling_neuron.py'
CODEX = ROOT / 'data' / '2026-11-28-nct-integration'
HANDOFF_MANIFEST = ROOT / 'data' / '2026-11-26-nct-N0721-handoff' / 'manifest_v2.json'
REGISTRY = B / 'confirmed_schemas.json'
NCT = ('legacy', 'nominal', 'effective')
RES = ('base', 'redox', 'carbon')
COMBOS = tuple('%s_%s' % (n, r) for r in RES for n in NCT)
SUPPORT_NAMES = ('import_binding', 'facilitated_pore', 'RCC1', 'RanGAP_RanBP', 'NTF2_binding', 'CAS_binding', 'passive_pore')
_cache = {}


def rel(path):
    return Path(path).resolve().relative_to(ROOT).as_posix()


def read_json(path):
    return json.loads(Path(path).read_bytes())


def same_parameters(a, b):
    """Equal parameter records; a key stored as None (dataclass default of an unused option) equals an absent key."""
    drop = lambda d: {k: v for k, v in d.items() if v is not None}
    return drop(a) == drop(b)


def solver_summary(s):
    """Solver settings for the passport; a per-state tolerance vector is replaced by its size, range and hash."""
    if not isinstance(s, dict):
        return s
    s = dict(s)
    if isinstance(s.get('atol'), list):
        a = np.array(s['atol'], float)
        s['atol'] = dict(entries=int(len(a)), min=float(a.min()), max=float(a.max()), sha256_of_float64_bytes=hashlib.sha256(a.tobytes()).hexdigest(),
                         note='per-state vector, not copied into the passport')
    return s


def handoff_manifest():
    if 'manifest' not in _cache:
        m = read_json(HANDOFF_MANIFEST)
        _cache['manifest'] = dict(sha256=sc.file_sha256(HANDOFF_MANIFEST), files={f['path']: f['sha256'] for f in m['files']})
    return _cache['manifest']


def snapshot_sources():
    """Hashes of the three snapshot files this reader uses, checked against the source manifest of the series."""
    if 'snapshot' not in _cache:
        man = read_json(SERIES / 'source_manifest.json')
        want = {f['path']: f['sha256'] for f in man['files']}
        out = dict(manifest_sha256=man['manifest_sha256'], root=rel(SNAP), files={})
        for p in (SNAP_LAYOUT, SNAP_API, SNAP_HOST):
            key = p.resolve().relative_to(SNAP).as_posix()
            h = sc.file_sha256(p)
            if want.get(key) != h:
                raise SchemaError('snapshot file %s is not the file of the source manifest of the series' % key)
            out['files'][key] = h
        _cache['snapshot'] = out
    return _cache['snapshot']


def registry():
    if 'registry' not in _cache:
        _cache['registry'] = read_json(REGISTRY) if REGISTRY.exists() else None
    return _cache['registry']


def series_table(kind, schema):
    """Names of one resource branch of the series: route A (saved columns) cross-checked with route B (layout blocks)."""
    key = ('table', kind, schema['sha256'])
    if key not in _cache:
        cols = read_json(RUNS / ('columns_%s.json' % kind))
        a = sc.table_from_saved(schema, cols, SNAP_LAYOUT, SNAP_API)
        b = sc.table_from_schema(schema, SNAP_LAYOUT, SNAP_API, saved_columns=cols)
        if a.physical != b.physical or a.analysis != b.analysis or [(x['name'], x['start'], x['size']) for x in a.blocks] != [(x['name'], x['start'], x['size']) for x in b.blocks]:
            raise SchemaError('routes A and B disagree for the %s schema of the series' % kind)
        a.origin['cross_checked_with_route_B'] = True
        _cache[key] = a
    return _cache[key]


def split_tag(tag):
    m = re.match(r'^(prep|load|short)_(legacy|nominal|effective)_(base|redox|carbon)(?:_(.*))?$', tag)
    if not m:
        raise SchemaError('not a prep / load / short tag of the series: %r' % tag)
    return m.group(1), m.group(2) + '_' + m.group(3), m.group(3), m.group(4)


def series_supports(done):
    """The series passed no transport schedule: all seven supports are 1 for the whole run."""
    keys = done['parameters'].get('other_option_keys') or []
    if any('nuclear_transport' in k and 'schedule' in k for k in keys):
        return None
    return dict(values={k: 1. for k in SUPPORT_NAMES}, source='no transport schedule among the options recorded by the job (parameters.other_option_keys); '
                'the module default is 1 for all supports (transport_codex.controls)')


def contract_of(host):
    key = ('contract', str(host))
    if key not in _cache:
        _cache[key] = sc.fingerprint_contract(host)
    return _cache[key]


def series_forcing(done, stage, kind):
    """External schedules of a job of the series: what was applied from outside over time (not part of the configuration)."""
    ident, rows = done['identity'], done.get('schedule')
    if rows is not None:
        activity = dict(branch=ident.get('branch'), rows=len(rows), sha256=sc.object_digest(rows), AMPA_opening_integral_s=done.get('AMPA_opening_integral_s'),
                        source='schedule stored in the done record of the job')
    else:
        activity = dict(branch='rest', rows=None, sha256=None, AMPA_opening_integral_s=0.,
                        source='job definition (%s): rest; the done record of this job has no schedule' % stage)
    ox = done['parameters'].get('shared_redox_schedule')
    oxidant = dict(factor=None if kind == 'base' else (3. if ident.get('ox') else 1.), rows=None if ox is None else len(ox), sha256=None if ox is None else sc.object_digest(ox))
    return dict(activity=activity, oxidant=oxidant)


def series_resources(done, cfg, kind):
    par = done['parameters'].get('resources')
    return dict(branch=kind, schema_key=(cfg.get('shared_redox') or {}).get('schema_key'), parameters_class=None if par is None else par.get('cls'),
                parameters_sha256=None if par is None else sc.object_digest(par))


def series_run(tag, verify_payload=True, columns=None):
    """A finished prep_* or load_* job of the series as a validated Run.  columns: optional list of analysis names to keep in memory."""
    stage, combo, kind, _ = split_tag(tag)
    if stage == 'short':
        raise SchemaError('use series_short for the short pairs')
    done = read_json(RUNS / (tag + '_done.json'))
    if done.get('completed') is not True:
        raise SchemaError('job %s is not completed' % tag)
    snap = snapshot_sources()
    if done['manifest_sha256'] != snap['manifest_sha256']:
        raise SchemaError('job %s belongs to another source version' % tag)
    cp = read_json(RUNS / (tag + '_checkpoint.json'))
    schema = cp['state_schema']
    table = series_table(kind, schema)
    cfg = read_json(RUNS / ('config_%s.json' % combo))
    if not same_parameters(done['parameters']['nuclear_transport'], cfg['nuclear_transport']):
        raise SchemaError('the saved configuration of %s does not carry the transport parameters recorded by job %s' % (combo, tag))
    # the saved configuration must hash to the fingerprint of THIS job's checkpoint (contract statement of the host of the snapshot)
    fcheck = sc.check_fingerprint(cfg, cp.get('fingerprint'), contract_of(SNAP_HOST), 'config_%s.json' % combo)
    cp_digest = sc.object_digest(cp)
    if done.get('checkpoint_sha256') not in (None, cp_digest):
        raise SchemaError('the checkpoint file of %s is not the checkpoint recorded by its job' % tag)
    path = RUNS / (tag + '_trace.npz')
    notes, limits = [], []
    trajectory = dict(kind='file', path=rel(path), bytes=path.stat().st_size)
    if verify_payload:
        h = sc.file_sha256(path)
        want = handoff_manifest()['files'].get(rel(path))
        if want is None:
            raise SchemaError('trace %s is not in the input manifest' % rel(path))
        if want != h:
            raise SchemaError('trace %s differs from the input manifest' % rel(path))
        trajectory.update(sha256=h, manifest=rel(HANDOFF_MANIFEST), manifest_sha256=handoff_manifest()['sha256'])
    else:
        limits.append('the hash of the trace file was not checked in this call')
    with np.load(path) as n:
        time_s, state = n['time_s'].copy(), n['state'].copy()
    if state.shape[1] != schema['count']:
        raise SchemaError('trace %s has %d columns, the schema of its checkpoint has %d' % (tag, state.shape[1], schema['count']))
    if time_s[-1] != cp['time_s'] or not np.array_equal(state[-1], np.asarray(cp['state'], float)):
        raise SchemaError('the last row of trace %s is not the state of its checkpoint' % tag)
    origin = done.get('start_h', 0.) * 3600.
    if stage == 'load' and time_s[0] != origin:
        raise SchemaError('trace %s does not start at the recorded start time' % tag)
    supports = series_supports(done)
    if supports is None:
        limits.append('a transport schedule was passed to this job; its supports are not restored here')
    passport = sc.build_passport(
        'saved run of the 2026-11-21 series', table, schema, cfg, trajectory, time_s, fingerprint=cp.get('fingerprint'), transport_supports=supports,
        forcing=series_forcing(done, stage, kind), config_complete=True, fingerprint_check=fcheck, fingerprint_scope=sc.FINGERPRINT_SCOPE,
        time_origin_s=origin if stage == 'load' else 0., solver=solver_summary(done.get('solver')),
        sources=dict(snapshot=snap, layout_sha256=table.origin['layout']['sha256'], model_api_sha256=table.origin['model_api']['sha256']),
        checkpoint=dict(path=rel(RUNS / (tag + '_checkpoint.json')), time_s=cp['time_s'], origin_time_s=cp.get('origin_time_s'), fingerprint=cp.get('fingerprint'),
                        digest=cp_digest, start_checkpoint_digest=done['identity'].get('start_checkpoint'), atol_sha256=done['identity'].get('atol'),
                        last_row_equals_checkpoint_state=True),
        resources=series_resources(done, cfg, kind),
        restoration=['schema and fingerprint: checkpoint of the same job', 'configuration: config_%s.json saved by the preparation of the same combination; it hashes to the '
                     'fingerprint of the checkpoint of this job, and its transport parameters equal those recorded by this job' % combo,
                     'names: saved columns of the branch, display renames undone, hash equal to the schema hash',
                     'external schedules: the schedule of the done record (load branches); a preparation stage ran at rest by the job definition'],
        limitations=limits + ['the done record of this job has no state_schema field; the schema comes from its checkpoint'])
    passport['job'] = dict(tag=tag, stage=stage, combination=combo, identity=done['identity'], worst_balance=done.get('worst_balance'), nfev=done.get('nfev'))
    notes += sc.validate(passport, table, time_s, state, check_payload=trajectory.get('sha256'))
    passport['validation_notes'] = notes
    run = mt.Run(passport, table, time_s, state, label=tag)
    return run


def series_short(combo, verify_payload=True):
    """The 0-120 s pair of the series: one NPZ with two arrays.  The job stored the schema but no fingerprint."""
    done = read_json(RUNS / ('short_%s_done.json' % combo))
    snap = snapshot_sources()
    if done.get('completed') is not True or done['manifest_sha256'] != snap['manifest_sha256']:
        raise SchemaError('short pair %s is not a completed job of this source version' % combo)
    schema = done['state_schema']
    cols = read_json(RUNS / ('short_%s_columns.json' % combo))
    table = sc.table_from_saved(schema, cols, SNAP_LAYOUT, SNAP_API)
    cfg = read_json(RUNS / ('config_%s.json' % combo))
    if not same_parameters(done['parameters']['nuclear_transport'], cfg['nuclear_transport']):
        raise SchemaError('configuration of %s does not match the short job' % combo)
    path = RUNS / ('short_%s_traces.npz' % combo)
    trajectory = dict(kind='file', path=rel(path), bytes=path.stat().st_size)
    if verify_payload:
        h = sc.file_sha256(path)
        if handoff_manifest()['files'].get(rel(path)) != h:
            raise SchemaError('trace %s differs from the input manifest' % rel(path))
        trajectory.update(sha256=h, manifest=rel(HANDOFF_MANIFEST))
    out = {}
    with np.load(path) as n:
        time_s = n['time_s'].copy()
        arrays = dict(ordinary=n['ordinary'].copy(), strict=n['strict'].copy())
    for label, state in arrays.items():
        p = sc.build_passport('saved short pair of the 2026-11-21 series', table, schema, cfg, dict(trajectory, array=label), time_s, fingerprint=None,
                              forcing=series_forcing(done, 'short pair 0-120 s', combo.split('_')[1]), config_complete=True, fingerprint_scope=sc.FINGERPRINT_SCOPE,
                              fingerprint_check=sc.check_fingerprint(cfg, None, contract_of(SNAP_HOST)),
                              transport_supports=series_supports(done), time_origin_s=0., solver=solver_summary(done['solver'][label]),
                              sources=dict(snapshot=snap), resources=series_resources(done, cfg, combo.split('_')[1]),
                              restoration=['schema: state_schema of the done record', 'configuration: config_%s.json of the preparation of the same combination' % combo],
                              limitations=['the short job stored no configuration fingerprint; the link to the configuration rests on the equal transport parameters and on the job script'])
        sc.validate(p, table, time_s, state)
        out[label] = mt.Run(p, table, time_s, state, label='short_%s_%s' % (combo, label))
    return out


# ------------------------------------------------------------------------------------------------- short traces of Codex
CODEX_RUNS = dict(live_off=dict(resource='base', competitor=None, construction=None),
                  live_on=dict(resource='base', competitor=1., construction='legacy_base'),
                  live_on_strict=dict(resource='base', competitor=1., construction='legacy_base'),
                  live_on_redox=dict(resource='redox', competitor=1., construction='legacy_redox'),
                  live_on_carbon=dict(resource='carbon', competitor=1., construction='legacy_carbon'))
CODEX_ON = dict(competitor_total_uM=1., other_basal_GTP_use_uM_s=.003354)      # the literal values of full_checks.py (text read, not executed)
KEEP_CONFIG = ('nuclear_transport', 'RNA_export', 'geometry', 'translation_substrates', 'substrate_reference', 'local_translation_effective')


def codex_table(schema):
    key = ('codex_table', schema['sha256'])
    if key not in _cache:
        reg = registry()
        if reg is not None and schema['sha256'] in reg['schemas']:
            _cache[key] = sc.table_from_registry(schema, reg)
        else:
            _cache[key] = sc.table_from_schema(schema, LIVE_LAYOUT, LIVE_API)
    return _cache[key]


def codex_run(name):
    """A short trace of data/2026-11-28-nct-integration with a RESTORED passport.  What is restored and how is written into the passport."""
    if name not in CODEX_RUNS:
        raise SchemaError('unknown short run %r' % name)
    spec = CODEX_RUNS[name]
    cp = read_json(CODEX / (name + '_checkpoint.json'))
    schema, fp = cp['state_schema'], cp['fingerprint']
    table = codex_table(schema)
    capture = read_json(CODEX / 'live_capture.json')            # construction of the OFF configuration by the same script
    checks = read_json(CODEX / 'full_checks.json')
    script = (CODEX / 'full_checks.py').read_text(encoding='utf8')
    schedule = dict(base=('sg=m.schedule([(0,.1,0,1,0),(.1,.2,0,1,0)])', [[0., .1], [.1, .2]]), redox=('short=m.schedule([(0,.02,0,1,0)])', [[0., .02]]))
    schedule['carbon'] = schedule['redox']
    for literal in ('competitor_total_uM=1.', 'other_basal_GTP_use_uM_s=.003354', schedule[spec['resource']][0]):
        if literal not in script:
            raise SchemaError('the run script no longer contains %r: the restoration rule of this passport does not hold' % literal)
    restoration, limits = [], []
    cfg = {k: json.loads(json.dumps(capture['config'][k])) for k in KEEP_CONFIG}
    if spec['competitor'] is None:
        if fp != capture['fingerprint'] or schema != capture['schema']:
            raise SchemaError('live_off does not carry the fingerprint / schema of the captured OFF construction')
        restoration.append('configuration: live_capture.json (construction of the same options by the same script); fingerprint and schema of the checkpoint equal to the capture')
        fingerprint_link = 'equal to the captured construction'
        fcheck = sc.check_fingerprint(capture['config'], fp, contract_of(LIVE_HOST), 'live_capture.json')
        fcheck['note'] = 'verified on the complete captured configuration; the passport keeps six sub-dictionaries of it (its own digest is config_sha256_sorted_json of the passport)'
    else:
        con = checks['construction'][spec['construction']]
        if con['schema'] != schema:
            raise SchemaError('%s: checkpoint schema differs from the construction record %s' % (name, spec['construction']))
        cfg['nuclear_transport']['competitor_total_uM'] = CODEX_ON['competitor_total_uM']
        cfg['translation_substrates']['other_basal_GTP_use_uM_s'] = CODEX_ON['other_basal_GTP_use_uM_s']
        cfg['substrate_reference'] = [cfg['substrate_reference'][0], None, cfg['substrate_reference'][2], cfg['substrate_reference'][3]]
        restoration += ['configuration: the OFF capture of the same script with the two changes written in full_checks.py (competitor_total_uM=1, other_basal_GTP_use_uM_s=0.003354); '
                        'only the sub-dictionaries %s are kept' % (KEEP_CONFIG,),
                        'schema of the checkpoint equal to the construction record %s of full_checks.json' % spec['construction']]
        fingerprint_link = 'equal to the construction record' if con['fingerprint'] == fp else 'DIFFERENT from the construction record'
        if con['fingerprint'] != fp:
            limits.append('the fingerprint of the checkpoint differs from the construction record %s (the record was built on another schedule); the configuration link rests on the script text only' % spec['construction'])
        fcheck = dict(status='not_verified', reason='the configuration of this run was not saved; the restored part cannot be hashed to the fingerprint of the checkpoint')
        limits += ['the NDPK coefficient of this run (substrate_reference[1]) depends on the added basal use and was not saved: set to null',
                   'competitor rates were not given in the script: they are inherited from the TDP proxy (see effective_parameters)',
                   'offsets and derived fields of the configuration are not restored and not used']
    if spec['resource'] != 'base':
        shared = [b['name'] for b in table.blocks if b['name'].startswith('shared_')]
        cfg['shared_redox'] = dict(schema_key=shared[0] if shared else None, parameters_saved=False)
        limits.append('the resource parameters of this run are in no saved record: only the resource block of the schema is known; resource metrics are not available')
        restoration.append('non-resource parameters: by the rule of common_claude.Model.options, the resource option only adds shared_redox_parameters')
    path = CODEX / (name + '_trace.npz')
    h = sc.file_sha256(path)
    with np.load(path) as n:
        time_s, state = n['time_s'].copy(), n['state'].copy()
    if time_s[-1] != cp['time_s'] or not np.array_equal(state[-1], np.asarray(cp['state'], float)):
        raise SchemaError('the last row of %s is not the state of its checkpoint' % name)
    if not np.array_equal(state[0], np.asarray(cp['baseline_state'], float)):
        raise SchemaError('the first row of %s is not the baseline state of its checkpoint' % name)
    live = dict(layout_sha256_now=sc.file_sha256(LIVE_LAYOUT), model_api_sha256_now=sc.file_sha256(LIVE_API))
    after = {x['path']: x['sha256'] for x in read_json(CODEX / 'sources_after.json')}
    recorded = dict(layout_sha256_at_run=after.get('data/neuron-model/state_layout_v1.json'), model_api_sha256_at_run=after.get('data/neuron-model/model_api.py'),
                    transport_sha256_at_run=after.get('data/2026-11-03-nuclear-transport/transport.py'))
    if live['layout_sha256_now'] != recorded['layout_sha256_at_run']:
        limits.append('the live layout file changed after the run; the physical names are nevertheless proven by the equality of the SHA-256 with the stored schema hash')
    if live['model_api_sha256_now'] != recorded['model_api_sha256_at_run']:
        limits.append('the live facade changed after the run and the run kept no columns: the saved-name level is a reconstruction, not a verified record')
    passport = sc.build_passport(
        'short check run of Codex, 2026-11-28 (passport restored)', table, schema, cfg, dict(kind='file', path=rel(path), bytes=path.stat().st_size, sha256=h,
        manifest=None, note='the author issued no manifest entry for this trace; the hash is the one found at the first reading by this package'),
        time_s, fingerprint=fp, time_origin_s=0., config_complete=False, fingerprint_check=fcheck, fingerprint_scope=sc.FINGERPRINT_SCOPE,
        forcing=dict(activity=dict(branch='rest', segments_s=schedule[spec['resource']][1], AMPA_opening_integral_s=0., source='schedule literal in the text of full_checks.py'),
                     oxidant=dict(factor=None if spec['resource'] == 'base' else 1., rows=None, sha256=None, source='the script passes no oxidant schedule')),
        transport_supports=dict(values={k: 1. for k in SUPPORT_NAMES}, source='full_checks.py passes no transport schedule'),
        solver=read_json(CODEX / (name + '.json')).get('solver'),
        sources=dict(recorded_by_author=recorded, now=live, run_script=dict(path=rel(CODEX / 'full_checks.py'), sha256=sc.file_sha256(CODEX / 'full_checks.py'))),
        checkpoint=dict(path=rel(CODEX / (name + '_checkpoint.json')), time_s=cp['time_s'], fingerprint=fp, fingerprint_link=fingerprint_link, digest=sc.object_digest(cp),
                        last_row_equals_checkpoint_state=True, first_row_equals_baseline_state=True),
        resources=dict(branch=spec['resource'], schema_key=(cfg.get('shared_redox') or {}).get('schema_key')),
        restoration=restoration, limitations=limits)
    passport['validation_notes'] = sc.validate(passport, table, time_s, state, check_payload=h)
    return mt.Run(passport, table, time_s, state, label=name)


# --------------------------------------------------------------------------------------------- metadata for future jobs
CHECKPOINT_FIELDS = ('state_schema', 'time_s', 'state', 'baseline_state', 'fingerprint')


def check_result_checkpoint(z):
    """The checkpoint of a result must be the checkpoint of THIS trajectory: content, schema, time and state.  Returns its JSON form."""
    cp = z['checkpoint']
    if not isinstance(cp, dict):
        raise SchemaError('the checkpoint of the result is not a dictionary')
    missing = [k for k in CHECKPOINT_FIELDS if cp.get(k) is None]
    if missing:
        raise SchemaError('the checkpoint of the result lacks %s: an empty or partial checkpoint cannot identify the run' % missing)
    if not isinstance(cp['fingerprint'], str) or not cp['fingerprint']:
        raise SchemaError('the checkpoint of the result has no fingerprint')
    for k in ('version', 'sha256', 'count'):
        if cp['state_schema'].get(k) != z['state_schema'].get(k):
            raise SchemaError('the checkpoint belongs to another state schema (%s: %r, the result has %r)' % (k, cp['state_schema'].get(k), z['state_schema'].get(k)))
    t, state = np.asarray(z['time_s'], float), np.asarray(z['state'], float)
    if float(cp['time_s']) != float(t[-1]):
        raise SchemaError('the checkpoint is at %.17g s, the trajectory ends at %.17g s' % (float(cp['time_s']), float(t[-1])))
    last = np.asarray(cp['state'], float)
    if last.shape != state[-1].shape or not np.array_equal(last, state[-1]):
        raise SchemaError('the state of the checkpoint is not the last row of the trajectory')
    base = np.asarray(cp['baseline_state'], float)
    if base.shape != state[-1].shape:
        raise SchemaError('the baseline state of the checkpoint has %d entries, the schema has %d' % (base.size, state.shape[1]))
    if z.get('baseline_state') is not None and not np.array_equal(base, np.asarray(z['baseline_state'], float)):
        raise SchemaError('the baseline state of the checkpoint is not the baseline state of the result')
    return json.loads(json.dumps(cp, default=lambda a: a.tolist() if hasattr(a, 'tolist') else str(a)))


def export_metadata(z, layout_path, model_api_path, trajectory, *, sources, transport_supports, forcing=None, host_source_path=None, resources=None, time_origin_s=None,
                    start_checkpoint_digest=None):
    """Passport and name table to be saved next to a trajectory by a future job, from the dictionary returned by the model call.

    z must carry: state_schema, columns, config, checkpoint, time_s, state; integrated_columns when the facade returns them.
    trajectory: dict(kind='file', path=..., sha256=<hash of the written file>) or dict(kind='array'); array_sha256 (hash of time and state as
    little-endian float64) is always added, so that a later reader can check the loaded arrays independently of the file format.
    Checked here, each failure being a refusal: the checkpoint has its fields, carries the schema of the result, sits at the last time and holds
    the last row; with host_source_path (the host module of the run version) the saved configuration must hash to the fingerprint of the
    checkpoint by the contract statement of that host.  Without host_source_path, or if the statement is not in that source, the link
    fingerprint <-> configuration is NOT verified: the passport says so in its limitations and carries its own digest of the configuration,
    which is not the fingerprint.  forcing: the external schedules of the run (see series_forcing); without it later comparisons of this run
    need the archival mode.  Nothing is run here; the function only reads z."""
    for k in ('state_schema', 'columns', 'config', 'checkpoint', 'time_s', 'state'):
        if k not in z:
            raise SchemaError('the result has no %r: a trajectory without it must not be saved for later analysis' % k)
    if not sources:
        raise SchemaError('the source version of the result must be given (hashes of the snapshot or of the source files)')
    if transport_supports is None or transport_supports.get('values') is None:
        raise SchemaError('the transport supports of the run must be given')
    cp = check_result_checkpoint(z)
    table = sc.table_from_saved(z['state_schema'], list(z['columns']), layout_path, model_api_path, integrated_columns=z.get('integrated_columns'))
    # the hash of the arrays is computed HERE, from the arrays of the result; a hash supplied by the caller is only compared with it
    actual = sc.payload_sha256(z['time_s'], z['state'])
    if trajectory.get('kind') == 'array' and trajectory.get('sha256') not in (None, actual):
        raise SchemaError('the trajectory payload is not the one the description was issued for')
    trajectory = dict(trajectory, array_sha256=actual)
    if trajectory.get('kind') == 'array':
        trajectory['sha256'] = actual
    cfg = json.loads(json.dumps(z['config'], default=lambda a: a.tolist() if hasattr(a, 'tolist') else str(a)))
    fcheck = sc.check_fingerprint(cfg, cp['fingerprint'], sc.fingerprint_contract(host_source_path), 'the configuration of the result')       # refuses a foreign configuration
    limits = []
    if fcheck['status'] != 'verified':
        limits.append('the link between the fingerprint of the checkpoint and the saved configuration was not verified (%s); config_sha256_sorted_json is the digest '
                      'of the saved configuration computed by this package, not the fingerprint of the run' % fcheck['reason'])
    if forcing is None:
        limits.append('the external schedules of the run were not given: comparisons of this run are possible only in the archival mode')
    if z.get('integrated_columns') is None:
        limits.append('the result carried no integrated_columns: analysis names reconstructed by the documented split')
    passport = sc.build_passport('result of a model call', table, z['state_schema'], cfg, trajectory, z['time_s'], fingerprint=cp['fingerprint'],
                                 transport_supports=transport_supports, resources=resources, sources=sources, time_origin_s=time_origin_s, solver=z.get('solver_settings'),
                                 forcing=forcing, config_complete=True, fingerprint_check=fcheck, fingerprint_scope=sc.FINGERPRINT_SCOPE if fcheck['status'] == 'verified' else None,
                                 checkpoint=dict(time_s=cp['time_s'], origin_time_s=cp.get('origin_time_s'), fingerprint=cp['fingerprint'], digest=sc.object_digest(cp),
                                                 start_checkpoint_digest=start_checkpoint_digest, schema_equals_result=True, last_row_equals_checkpoint_state=True),
                                 limitations=limits)
    sc.validate(passport, table, z['time_s'], z['state'], check_payload=actual if trajectory.get('kind') == 'array' else None)
    return passport, table
