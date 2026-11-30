"""[claude] 2026-11-28. Names, schemas and run passports for the analysis of saved neuron trajectories (N07.2.1).

Read-only layer: json, hashlib, numpy only.  Importing this module starts no NEURON, no solver, no compilation, no queue and writes
nothing.  It does not import any model module; version-specific facts are taken from DATA files of the source version of a run
(state_layout_v1.json) and from the TEXT of model_api.py of that version (the display renames).

Three levels of names (task of Codex, research/2026-11-28-nct-N0721-analyzers-handoff.md, section 3):

  physical   backend order and labels that the run hashed into checkpoint['state_schema']['sha256']
             (sha256 of json.dumps(list(columns), ensure_ascii=True, separators=(',', ':')) in UTF-8)
  saved      the `columns` a result carries: physical names after the display renames of the facade (slots 583, 607, 608)
  analysis   unique keys: saved names with the RNA / ribosomal-protein export labels split into nrt_RNA_* and nrt_protein_*
             (the documented rule of integrated_neuron.py: integrated_columns)

The physical list of a run is never guessed from the length of the array.  Three routes, each accepted only on SHA-256 equality with the
hash stored by the run:
  A  the run kept its `columns`: the display renames are inverted with the reviewed labels of the layout file (order-free, works for
     blocks this module does not know; such blocks are marked unsupported);
  B  the run kept only the schema hash: the reviewed blocks of the layout file are composed in the order of
     model_contracts_codex.state_schema;
  C  a registry of schemas confirmed earlier by A or B (the live layout file changes while other plan items are being connected).
Positional reasoning is confined to this module and to schemas confirmed that way.
"""
from pathlib import Path
import hashlib
import itertools
import json
import re
import numpy as np

ADAPTER_VERSION = 'nct-analysis-names-3 (2026-11-28, after the review A1-A3 of Codex)'
RNA_FIELDS = ('nuclear_free', 'UAP56_bound', 'NXF_nuclear', 'NXF_cytoplasmic', 'cytoplasmic_free', 'produced', 'removed_or_delivered_downstream', 'export_released')
PROTEIN_FIELDS = ('cytoplasmic_free', 'KPNB1_cytoplasmic', 'KPNB1_nuclear', 'nuclear_free')
COMPETITOR_NAMES = ('nct_competitor_c_uM_cyt_equiv', 'nct_competitor_n_uM_cyt_equiv',
                    'nct_competitor_KPNA_KPNB1_c_uM_cyt_equiv', 'nct_competitor_KPNA_KPNB1_n_uM_cyt_equiv')
# order of the optional blocks in model_contracts_codex.state_schema (source version 2026-11-21 and the version of 2026-11-28 01:30)
CORE_BLOCKS = ('individual_RP', 'RP_production', 'nuclear_transport')
SHARED_PREFIX = 'shared_'


class SchemaError(ValueError):
    """The input does not have a confirmed schema or passport; the analysis must not proceed."""


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def names_hash(names):
    """The hash formula of model_contracts_codex.state_schema."""
    return hashlib.sha256(json.dumps(list(names), ensure_ascii=True, separators=(',', ':')).encode()).hexdigest()


def payload_sha256(time_s, state):
    """Hash of an in-memory trajectory (little-endian float64, C order).  A file is identified by the hash of the file instead."""
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(np.asarray(time_s, '<f8')).tobytes())
    h.update(np.ascontiguousarray(np.asarray(state, '<f8')).tobytes())
    return h.hexdigest()


def object_digest(obj):
    """SHA-256 of the JSON with sorted keys: the formula the host uses for its configuration fingerprint and the series used for checkpoints."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


# the reviewed statement of the host (adaptive_recycling_neuron.py, snapshot of 2026-11-21 and working tree of 2026-11-28)
FINGERPRINT_CONTRACT = 'fingerprint=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()'
FINGERPRINT_SCOPE = dict(covers='the configuration dictionary of the host', includes_forcing=False,
                         basis='contract statement of the host: the fingerprint is the hash of config; activity, oxidant and transport schedules are arguments of the call and are not in config')


def fingerprint_contract(host_source_path):
    """Is the reviewed fingerprint statement present in the TEXT of the host of the source version?  Nothing is imported."""
    if host_source_path is None:
        return dict(confirmed=False, reason='no host source of the run version was given')
    path = Path(host_source_path)
    n = path.read_text(encoding='utf8').count(FINGERPRINT_CONTRACT)
    return dict(confirmed=n >= 1, path=str(path), sha256=file_sha256(path), statement=FINGERPRINT_CONTRACT,
                reason=None if n >= 1 else 'the reviewed fingerprint statement is not in this host source: the contract of this version is unknown')


def check_fingerprint(config, fingerprint, contract, what='the saved configuration'):
    """Link fingerprint <-> configuration by the contract of the source version.  A confirmed contract with a different hash is a refusal."""
    digest = object_digest(config)
    if not isinstance(fingerprint, str) or not fingerprint:
        return dict(status='not_verified', reason='the run stored no fingerprint', config_sha256_sorted_json=digest)
    if not contract.get('confirmed'):
        return dict(status='not_verified', reason=contract.get('reason'), config_sha256_sorted_json=digest,
                    note='config_sha256_sorted_json is this package\'s own digest of the saved configuration; it is not the fingerprint of the run')
    if digest != fingerprint:
        raise SchemaError('%s does not hash to the fingerprint of the checkpoint (%s vs %s): it is not the configuration of this run' % (what, digest[:16], fingerprint[:16]))
    return dict(status='verified', contract=contract['statement'], host_source=contract.get('path'), host_source_sha256=contract.get('sha256'), config_sha256_sorted_json=digest)


def load_layout(path):
    path = Path(path)
    d = json.loads(path.read_bytes())
    if 'base_1600' not in d or 'legacy_aliases' not in d or len(d['base_1600']) != 1600:
        raise SchemaError('not a state layout file: %s' % path)
    return dict(path=str(path), sha256=file_sha256(path), version=d['version'], data=d)


def facade_renames(model_api_path):
    """Display renames of the facade, read from the TEXT of model_api.py of the source version (nothing is imported).

    Only statements of the reviewed form  cols[<int>]='<name>'  /  columns[<int>]='<name>'  are accepted."""
    path = Path(model_api_path)
    text = path.read_text(encoding='utf8')
    found = re.findall(r"\b(?:cols|columns)\[(\d+)\]\s*=\s*'([A-Za-z0-9_]+)'", text)
    out = {}
    for i, name in found:
        i = int(i)
        if i in out and out[i] != name:
            raise SchemaError('two different display names for slot %d in %s' % (i, path))
        out[i] = name
    return dict(path=str(path), sha256=file_sha256(path), renames=out)


def check_schema_fields(schema):
    for k in ('version', 'sha256', 'count'):
        if k not in schema:
            raise SchemaError('state schema without the field %r' % k)


# ------------------------------------------------------------------------------------------------- route B: compose from the layout
def compose(layout, flags, alias_choice):
    """Physical names for one combination of blocks (the order of state_schema) and one choice of the alternate labels."""
    d = layout['data']
    names = list(d['base_1600'])
    blocks = [('base_1600', 0, 1600)]
    for slot, name in alias_choice.items():
        names[slot] = name

    def add(key):
        blocks.append((key, len(names), len(d[key])))
        names.extend(d[key])
    for key in CORE_BLOCKS:
        if flags.get(key):
            add(key)
            if key == 'nuclear_transport' and flags.get('competitor'):
                add('nuclear_transport_competitor')
    if flags.get('RNA_export'):
        add('RNA_export_' + flags['RNA_export'])
    if flags.get('passive_chloride'):
        add('passive_chloride')
    if flags.get('acid_extrusion'):
        add('acid_extrusion_claude')
    if flags.get('shared'):
        add(flags['shared'])
    return names, blocks


def resolve_physical(schema, layout):
    """Route B.  Exhaustive over the reviewed blocks; no fallback.  schema: dict(version, sha256, count) as stored by the run."""
    check_schema_fields(schema)
    if schema['version'] != layout['version']:
        raise SchemaError('schema version %r differs from the layout version %r' % (schema['version'], layout['version']))
    d = layout['data']
    size = {k: len(v) for k, v in d.items() if isinstance(v, list)}
    shared = [None] + sorted(k for k in size if k.startswith(SHARED_PREFIX))
    has_comp = 'nuclear_transport_competitor' in d
    alias_slots = {int(k): list(dict.fromkeys(list(v) + [d['base_1600'][int(k)]])) for k, v in d['legacy_aliases'].items()}
    slots = sorted(alias_slots)
    matches = []
    for rp, prod, nct, comp, rna, cl, acid, sh in itertools.product((False, True), (False, True), (False, True), ((False, True) if has_comp else (False,)),
                                                                   (None, 'minimal', 'full'), (False, True), (False, True), shared):
        if comp and not nct:
            continue
        n = 1600 + rp * size['individual_RP'] + prod * size['RP_production'] + nct * size['nuclear_transport'] + comp * size.get('nuclear_transport_competitor', 0)
        n += size['RNA_export_' + rna] if rna else 0
        n += cl * size['passive_chloride'] + acid * size['acid_extrusion_claude'] + (size[sh] if sh else 0)
        if n != schema['count']:
            continue
        flags = dict(individual_RP=rp, RP_production=prod, nuclear_transport=nct, competitor=comp, RNA_export=rna, passive_chloride=cl, acid_extrusion=acid, shared=sh)
        for combo in itertools.product(*[alias_slots[s] for s in slots]):
            choice = dict(zip(slots, combo))
            names, blocks = compose(layout, flags, choice)
            if names_hash(names) == schema['sha256']:
                matches.append((names, blocks, flags, choice))
    if not matches:
        raise SchemaError('no reviewed block combination of %s gives the stored schema hash %s (count %d)' % (Path(layout['path']).name, schema['sha256'][:16], schema['count']))
    if len(matches) > 1:
        raise SchemaError('the stored schema hash is reached by %d different block descriptions' % len(matches))
    names, blocks, flags, choice = matches[0]
    return dict(names=names, blocks=[dict(name=b, start=s, size=z) for b, s, z in blocks], alias_choice={str(k): v for k, v in choice.items()},
                verified_by='route B: SHA-256 of the names composed from the reviewed layout blocks equals the schema hash stored by the run',
                layout_sha256=layout['sha256'])


# ------------------------------------------------------------------------------------------- route A: invert the display renames
def locate_blocks(names, layout):
    """Order-free block boundaries of a physical name list.  Unknown stretches become blocks marked unsupported."""
    d = layout['data']
    base = d['base_1600']
    alias = {int(k): set(v) | {base[int(k)]} for k, v in d['legacy_aliases'].items()}
    if len(names) < 1600:
        raise SchemaError('fewer than 1600 states: not a schema of this layout')
    choice = {}
    for i, (a, b) in enumerate(zip(names[:1600], base)):
        if a != b and (i not in alias or a not in alias[i]):
            raise SchemaError('base state %d is %r, not a reviewed label of the layout' % (i, a))
        if i in alias:
            choice[str(i)] = a
    lists = {k: list(v) for k, v in d.items() if isinstance(v, list) and k != 'base_1600'}
    first = {}
    for k, v in lists.items():
        first.setdefault(v[0], []).append(k)
    blocks, pos, unknown = [dict(name='base_1600', start=0, size=1600)], 1600, None
    while pos < len(names):
        best = None
        for k in first.get(names[pos], ()):
            v = lists[k]
            if names[pos:pos + len(v)] == v and (best is None or len(v) > len(lists[best])):
                best = k
        if best is None:
            unknown = pos if unknown is None else unknown
            pos += 1
            continue
        if unknown is not None:
            blocks.append(dict(name='unknown_%d' % unknown, start=unknown, size=pos - unknown, supported=False))
            unknown = None
        blocks.append(dict(name=best, start=pos, size=len(lists[best])))
        pos += len(lists[best])
    if unknown is not None:
        blocks.append(dict(name='unknown_%d' % unknown, start=unknown, size=pos - unknown, supported=False))
    return blocks, choice


def physical_from_saved(schema, saved_columns, layout, renames):
    """Route A.  The physical names are the saved names with the display renames undone; accepted only on hash equality."""
    check_schema_fields(schema)
    saved = list(saved_columns)
    if len(saved) != schema['count']:
        raise SchemaError('the run kept %d column names, its schema counts %d' % (len(saved), schema['count']))
    d = layout['data']
    options = {}
    for slot in sorted(set(renames) | {int(k) for k in d['legacy_aliases']}):
        if slot >= len(saved):
            continue
        opts = [saved[slot]] + list(d['legacy_aliases'].get(str(slot), [])) + ([d['base_1600'][slot]] if slot < 1600 else [])
        options[slot] = list(dict.fromkeys(opts))
    slots = sorted(options)
    found = []
    for combo in itertools.product(*[options[s] for s in slots]):
        names = list(saved)
        for s, n in zip(slots, combo):
            names[s] = n
        if names_hash(names) == schema['sha256']:
            found.append(names)
    if len(found) != 1:
        raise SchemaError('the saved columns do not lead to the stored schema hash %s by the reviewed display renames (%d candidates)' % (schema['sha256'][:16], len(found)))
    blocks, choice = locate_blocks(found[0], layout)
    return dict(names=found[0], blocks=blocks, alias_choice=choice, layout_sha256=layout['sha256'],
                verified_by='route A: the saved columns with the display renames undone hash to the schema hash stored by the run')


# ------------------------------------------------------------------------------------------------------------ analysis names
def saved_from_physical(physical, renames):
    out = list(physical)
    for slot, name in renames.items():
        if slot >= len(out):
            raise SchemaError('display rename of slot %d outside the state vector' % slot)
        out[slot] = name
    return out


def split_export_labels(names, start, size):
    """Unique labels inside ONE confirmed RNA-export block: the rule of integrated_neuron.py (nrt_RNA_* / nrt_protein_*).

    The block must have the documented structure: RNA records of eight fields, then protein records of four fields, then the rest."""
    block = list(names[start:start + size])
    out, i, rna_genes, protein_genes = [], 0, [], []

    def gene_of(label, field):
        tail = '_' + field + '_uM'
        return label[4:-len(tail)] if label.startswith('nrt_') and label.endswith(tail) else None
    while i + 8 <= len(block):
        genes = [gene_of(block[i + k], f) for k, f in enumerate(RNA_FIELDS)]
        if None in genes or len(set(genes)) != 1 or genes[0].startswith('pre40S') or genes[0].startswith('pre60S'):
            break
        rna_genes.append(genes[0])
        out += ['nrt_RNA_' + x[4:] for x in block[i:i + 8]]
        i += 8
    while i + 4 <= len(block):
        genes = [gene_of(block[i + k], f) for k, f in enumerate(PROTEIN_FIELDS)]
        if None in genes or len(set(genes)) != 1 or genes[0] not in rna_genes:
            break
        protein_genes.append(genes[0])
        out += ['nrt_protein_' + x[4:] for x in block[i:i + 4]]
        i += 4
    out += block[i:]
    if not rna_genes:
        raise SchemaError('RNA-export block without RNA records at index %d' % start)
    if len(set(rna_genes)) != len(rna_genes) or len(set(protein_genes)) != len(protein_genes):
        raise SchemaError('repeated gene inside the RNA-export block')
    return out, dict(RNA_genes=len(rna_genes), protein_genes=len(protein_genes), rest=len(block) - i)


def analysis_from_saved(saved, blocks):
    """Unique analysis keys.  Unknown duplicates are rejected: no last-write-wins anywhere."""
    out = list(saved)
    info = {}
    for b in blocks:
        if b['name'].startswith('RNA_export_'):
            new, info = split_export_labels(saved, b['start'], b['size'])
            out[b['start']:b['start'] + b['size']] = new
    seen, dup = set(), []
    for n in out:
        if n in seen:
            dup.append(n)
        seen.add(n)
    if dup:
        raise SchemaError('ambiguous names remain after the reviewed RNA / protein split: %s' % sorted(set(dup))[:5])
    return out, info


class NameTable:
    """physical index -> physical name -> saved name -> analysis name, with lookups that never resolve a duplicate silently."""

    def __init__(self, physical, saved, analysis, blocks, origin):
        if not (len(physical) == len(saved) == len(analysis)):
            raise SchemaError('name lists of different length')
        if len(set(analysis)) != len(analysis):
            raise SchemaError('analysis names are not unique')
        self.physical, self.saved, self.analysis = list(physical), list(saved), list(analysis)
        self.blocks, self.origin = blocks, origin
        self._ix = {n: i for i, n in enumerate(self.analysis)}
        self.physical_sha256, self.saved_sha256, self.analysis_sha256 = names_hash(physical), names_hash(saved), names_hash(analysis)

    def __len__(self):
        return len(self.analysis)

    def has(self, name):
        return name in self._ix

    def index(self, name):
        if name not in self._ix:
            raise SchemaError('required state %r is not in the schema' % name)
        return self._ix[name]

    def indices(self, names):
        return [self.index(n) for n in names]

    def block(self, name):
        for b in self.blocks:
            if b['name'] == name:
                return b
        return None

    def block_names(self):
        return [b['name'] for b in self.blocks]

    def unsupported_blocks(self):
        return [b for b in self.blocks if b.get('supported') is False]

    def rows(self):
        return [dict(index=i, physical=p, saved=s, analysis=a) for i, (p, s, a) in enumerate(zip(self.physical, self.saved, self.analysis))]

    def summary(self):
        return dict(count=len(self), physical_sha256=self.physical_sha256, saved_sha256=self.saved_sha256, analysis_sha256=self.analysis_sha256,
                    blocks=self.blocks, origin=self.origin, adapter=ADAPTER_VERSION,
                    renamed_slots=[dict(index=i, physical=p, saved=s) for i, (p, s) in enumerate(zip(self.physical, self.saved)) if p != s],
                    split_labels=sum(1 for s, a in zip(self.saved, self.analysis) if s != a))


def _finish(res, renames, origin, saved_columns, integrated_columns):
    renames = {i: n for i, n in renames.items() if i < len(res['names'])}
    saved = saved_from_physical(res['names'], renames)
    origin = dict(origin, display_renames={str(k): v for k, v in sorted(renames.items())}, physical_verified_by=res['verified_by'], alias_choice=res['alias_choice'])
    if saved_columns is not None:
        if list(saved_columns) != saved:
            bad = [i for i, (a, b) in enumerate(zip(saved_columns, saved)) if a != b][:5] if len(saved_columns) == len(saved) else 'length %d vs %d' % (len(saved_columns), len(saved))
            raise SchemaError('saved columns differ from the physical names after the documented display renames: %s' % bad)
        origin['saved_columns_checked'] = True
    else:
        origin['saved_columns_checked'] = False
        origin['saved_level_note'] = 'the run kept no column list: the saved level is the reconstruction from the text of the facade, not a verified record'
    analysis, info = analysis_from_saved(saved, res['blocks'])
    origin['export_split'] = info
    if integrated_columns is not None:
        if list(integrated_columns) != analysis:
            raise SchemaError('integrated_columns of the run differ from the reconstructed analysis names')
        origin['integrated_columns_checked'] = True
    return NameTable(res['names'], saved, analysis, res['blocks'], origin)


def table_from_schema(schema, layout_path, model_api_path, saved_columns=None, integrated_columns=None):
    """Route B (and a cross-check of the saved columns when the run kept them)."""
    layout = load_layout(layout_path)
    res = resolve_physical(schema, layout)
    api = facade_renames(model_api_path)
    origin = dict(route='B', layout=dict(path=layout['path'], sha256=layout['sha256'], version=layout['version']), model_api=dict(path=api['path'], sha256=api['sha256']))
    return _finish(res, api['renames'], origin, saved_columns, integrated_columns)


def table_from_saved(schema, saved_columns, layout_path, model_api_path, integrated_columns=None):
    """Route A: for a run that kept its columns.  Works for block combinations this module has never seen."""
    layout = load_layout(layout_path)
    api = facade_renames(model_api_path)
    res = physical_from_saved(schema, saved_columns, layout, api['renames'])
    origin = dict(route='A', layout=dict(path=layout['path'], sha256=layout['sha256'], version=layout['version']), model_api=dict(path=api['path'], sha256=api['sha256']))
    return _finish(res, api['renames'], origin, saved_columns, integrated_columns)


def synthetic_table(names, blocks=None, note='synthetic'):
    """A table for explicitly synthetic inputs: the three levels coincide and the origin says so."""
    names = list(names)
    return NameTable(names, names, names, blocks or [dict(name='synthetic', start=0, size=len(names))], dict(synthetic=True, note=note))


# ------------------------------------------------------------------------------------------------ route C: confirmed schemas
def registry_new():
    return dict(author='claude', adapter=ADAPTER_VERSION, note='Schemas whose physical names were confirmed by SHA-256 equality with the hash stored by a run. '
                'Name lists are stored by block; every use recomputes the hash.', blocks={}, schemas={})


def registry_add(registry, schema, table, confirmed_on):
    segs = []
    for b in table.blocks:
        names = table.physical[b['start']:b['start'] + b['size']]
        h = names_hash(names)
        registry['blocks'][h] = names
        segs.append(dict({k: v for k, v in b.items() if k not in ('start', 'size')}, names_sha256=h))
    registry['schemas'][schema['sha256']] = dict(count=schema['count'], version=schema['version'], segments=segs, origin=table.origin, confirmed_on=confirmed_on,
                                                 display_renames=table.origin['display_renames'], saved_columns_checked=table.origin.get('saved_columns_checked', False))
    return registry


def table_from_registry(schema, registry, saved_columns=None, integrated_columns=None):
    check_schema_fields(schema)
    e = registry['schemas'].get(schema['sha256'])
    if e is None:
        raise SchemaError('schema %s is not in the registry of confirmed schemas' % schema['sha256'][:16])
    names, blocks = [], []
    for s in e['segments']:
        part = registry['blocks'][s['names_sha256']]
        blocks.append(dict({k: v for k, v in s.items() if k != 'names_sha256'}, start=len(names), size=len(part)))
        names += part
    if len(names) != schema['count'] or names_hash(names) != schema['sha256']:
        raise SchemaError('registry entry %s does not reproduce its own hash' % schema['sha256'][:16])
    res = dict(names=names, blocks=blocks, alias_choice=e['origin']['alias_choice'],
               verified_by='route C: names of the registry of confirmed schemas, hash recomputed now; first confirmation: ' + e['origin']['physical_verified_by'])
    origin = dict(route='C', first_confirmation=e['origin'], confirmed_on=e['confirmed_on'])
    return _finish(res, {int(k): v for k, v in e['display_renames'].items()}, origin, saved_columns, integrated_columns)


# ---------------------------------------------------------------------------------------------------------------- passports
REQUIRED = ('passport_version', 'kind', 'trajectory', 'names', 'schema', 'config', 'geometry_units', 'time')


def competitor_status(nct_config):
    """None (branch off), explicit zero pool (four states exist) and a positive pool are three different things."""
    if 'competitor_total_uM' not in nct_config or nct_config['competitor_total_uM'] is None:
        return 'absent'
    return 'zero' if float(nct_config['competitor_total_uM']) == 0. else 'positive'


def validate(passport, table, time_s, state, check_payload=None):
    """Structural checks before any metric.  Raises SchemaError; returns a list of notes."""
    notes = []
    for k in REQUIRED:
        if k not in passport:
            raise SchemaError('passport without the mandatory field %r' % k)
    state = np.asarray(state)
    time_s = np.asarray(time_s, float)
    if state.ndim != 2 or state.shape[1] != len(table):
        raise SchemaError('state has %s columns, the schema has %d names' % (state.shape[1:] if state.ndim == 2 else state.shape, len(table)))
    if passport['schema'].get('count') != len(table) or passport['names'].get('count') != len(table):
        raise SchemaError('passport counts differ from the name table')
    if passport['names'].get('physical_sha256') != table.physical_sha256 or passport['names'].get('analysis_sha256') != table.analysis_sha256:
        raise SchemaError('passport name hashes differ from the name table')
    if passport['kind'] != 'synthetic' and passport['schema'].get('sha256') != table.physical_sha256:
        raise SchemaError('schema hash of the run differs from the hash of the physical names')
    if len(time_s) != state.shape[0]:
        raise SchemaError('time has %d points, state has %d rows' % (len(time_s), state.shape[0]))
    if not np.isfinite(state).all() or not np.isfinite(time_s).all():
        raise SchemaError('non-finite values in the trajectory')
    if np.any(np.diff(time_s) < 0):
        raise SchemaError('time decreases')
    config = passport['config']
    nct = config.get('nuclear_transport')
    present = [n for n in COMPETITOR_NAMES if table.has(n)]
    if 0 < len(present) < 4:
        raise SchemaError('%d competitor states instead of four' % len(present))
    has_nct = table.has('nct_TDP_c_uM_cyt_equiv')
    if has_nct and nct is None:
        raise SchemaError('transport states are in the schema but the passport has no transport parameters (block declared without metadata)')
    if nct is not None:
        if not has_nct:
            raise SchemaError('transport parameters given but the schema has no transport states')
        status = competitor_status(nct)
        if status == 'absent' and present:
            raise SchemaError('competitor states present although the configuration switches the branch off')
        if status != 'absent' and len(present) != 4:
            raise SchemaError('competitor branch declared (%s) but %d of its 4 states are in the schema' % (status, len(present)))
        notes.append('competitor: ' + status)
        r = passport['geometry_units'].get('nuclear_to_cytoplasmic_volume')
        if r is None or not (r > 0):
            raise SchemaError('nuclear / cytoplasmic volume ratio of the run is missing')
    if any(n.startswith('nrt_') for n in table.analysis) and config.get('RNA_export') is None:
        raise SchemaError('RNA / ribosome export states are in the schema but the passport has no RNA_export parameters (block declared without metadata)')
    for b in table.blocks:
        if b['start'] < 0 or b['start'] + b['size'] > len(table):
            raise SchemaError('block %s outside the state vector' % b['name'])
    ends = sorted((b['start'], b['start'] + b['size']) for b in table.blocks)
    if any(a[1] != b[0] for a, b in zip(ends[:-1], ends[1:])) or ends[0][0] != 0 or ends[-1][1] != len(table):
        raise SchemaError('blocks do not tile the state vector')
    if table.unsupported_blocks():
        notes.append('unsupported blocks (only name-based transport and host metrics are valid): %s' % [b['name'] for b in table.unsupported_blocks()])
    if check_payload is not None:
        want = passport['trajectory'].get('sha256')
        if want is None or want != check_payload:
            raise SchemaError('the trajectory payload is not the one the passport was issued for')
        notes.append('payload hash verified')
    return notes


def build_passport(kind, table, schema, config, trajectory, time_s, *, sources=None, checkpoint=None, resources=None, restoration=(), limitations=(), fingerprint=None,
                   transport_supports=None, time_origin_s=None, solver=None, forcing=None, config_complete=None, fingerprint_check=None, fingerprint_scope=None):
    """forcing: external time-dependent inputs of the run (activity schedule, oxidant schedule); config_complete: True when `config` is the whole
    configuration dictionary of the host, False when only a part was saved or restored; fingerprint_check: result of check_fingerprint."""
    nct = config.get('nuclear_transport')
    sub = config.get('translation_substrates') or {}
    geo = config.get('geometry') or {}
    time_s = np.asarray(time_s, float)
    return dict(passport_version=2, adapter=ADAPTER_VERSION, kind=kind, trajectory=trajectory,
                names=dict(count=len(table), physical_sha256=table.physical_sha256, saved_sha256=table.saved_sha256, analysis_sha256=table.analysis_sha256,
                           blocks=table.blocks, route=table.origin.get('route'), unsupported_blocks=[b['name'] for b in table.unsupported_blocks()]),
                schema=dict(schema), config=config, config_fingerprint=fingerprint, config_complete=config_complete, config_sha256_sorted_json=object_digest(config),
                fingerprint_check=fingerprint_check if fingerprint_check is not None else dict(status='not_verified', reason='no check was made when the passport was issued'),
                fingerprint_scope=fingerprint_scope, forcing=forcing, sources=sources or {},
                geometry_units=dict(nuclear_to_cytoplasmic_volume=None if nct is None else nct.get('nuclear_to_cytoplasmic_volume'),
                                    soma_volume_um3=geo.get('soma_volume_um3'), process_radius_um=geo.get('process_radius_um'), process_length_um=geo.get('process_length_um'),
                                    process_accessible_fraction=geo.get('process_accessible_fraction'),
                                    units={'*_uM_cyt_equiv': 'amount per cytoplasmic reference volume; nuclear concentration = value / nuclear_to_cytoplasmic_volume of this run',
                                           '*_uM': 'concentration in the named compartment or a cumulative ledger in the same unit', '*_uM_um3': 'amount'}),
                resources=resources,
                competitor=dict(status='no transport block' if nct is None else competitor_status(nct),
                                parameters={k: v for k, v in (nct or {}).items() if k.startswith('competitor_')}),
                NDPK=dict(other_basal_GTP_use_uM_s=sub.get('other_basal_GTP_use_uM_s', 0. if sub else None)),
                transport_supports=transport_supports, solver=solver,
                time=dict(rows=int(len(time_s)), first_s=float(time_s[0]), last_s=float(time_s[-1]), origin_s=float(time_s[0]) if time_origin_s is None else float(time_origin_s),
                          strictly_increasing=bool(np.all(np.diff(time_s) > 0)), repeated_times=int(np.sum(np.diff(time_s) == 0))),
                checkpoint=checkpoint, restoration=list(restoration), limitations=list(limitations))
