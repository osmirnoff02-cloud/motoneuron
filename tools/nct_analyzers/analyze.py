"""[claude] 2026-11-28. Read-only commands of the name-based analysis layer (N07.2.1).  No ODE is integrated; every command needs --output.

Usage: python -B tools/nct_analyzers/analyze.py <command> ... --output <directory>
Historical commands require the original research inputs.

    confirm-schemas                 registry of the schemas confirmed by SHA-256 (old series: routes A and B; short traces of Codex: route B)
    contract                        machine-readable contract: name levels, passport, statuses, metric definitions, alignment rule, criteria
    names <run>                     full table  index -> block -> physical -> saved -> analysis  of the schema of a run (CSV) and the migration summary
    passport <run>                  the validated passport of a run
    metrics <run>                   transport metrics, conserved totals, RanGTP balance, effective parameters and the GTP budget of a run
    pair <combination> [--mode historical|declared] [--finer strict|stricter]      a strict pair of the repeated branch of the old series
    atol <base|redox|carbon> <run>  transfer of the tolerance vector of the old series to the schema of a run, by name
    manifest                        hashes of the code of this package and of the inputs it reads
    status-report                   readable table of the 18 historical strict-pair marks from test_results.json of the output directory
    migration                       table of name / alias migration built from the confirmed schemas

    <run> is a tag of the old series (prep_legacy_base_h168, load_nominal_redox_repeated_strict, ...) or codex:<name> (codex:live_on, ...).
Files are written only into --output; an existing file is replaced only if this package wrote it and --replace is given.
"""
import argparse
import sys
import time
from pathlib import Path
import numpy as np

B = Path(__file__).resolve().parent
sys.path.insert(0, str(B))
import schema as sc              # noqa: E402
import metrics as mt             # noqa: E402
import compare as cmp            # noqa: E402
import runs as rn                # noqa: E402
from output import Output, jsonable   # noqa: E402

PROPOSAL = {sc.COMPETITOR_NAMES[0]: mt.nct('TDP_c'), sc.COMPETITOR_NAMES[1]: mt.nct('TDP_n'), sc.COMPETITOR_NAMES[2]: mt.nct('TDP_KPNA_KPNB1_c'), sc.COMPETITOR_NAMES[3]: mt.nct('TDP_KPNA_KPNB1_n')}
CODE = ('schema.py', 'metrics.py', 'compare.py', 'runs.py', 'output.py', 'analyze.py', 'tests.py')
DOCS = ('README.md', 'inventory.md', 'contract.json', 'confirmed_schemas.json', 'name_migration.md', 'test_results.json', 'historical_status.md')


def load(run):
    return rn.codex_run(run[6:]) if run.startswith('codex:') else rn.series_run(run)


def stamp():
    return time.strftime('%Y-%m-%d %H:%M') + ' (machine clock, UTC+1; Moscow is 2 h later)'


def confirm_schemas(out):
    reg = sc.registry_new()
    rows = []
    for kind in rn.RES:
        cp = rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_checkpoint.json' % kind))
        table = rn.series_table(kind, cp['state_schema'])
        sc.registry_add(reg, cp['state_schema'], table, 'saved columns of the 2026-11-21 series (%s), routes A and B agree' % kind)
        rows.append((cp['state_schema']['count'], cp['state_schema']['sha256'], 'series ' + kind, 'A + B'))
    for name in rn.CODEX_RUNS:
        cp = rn.read_json(rn.CODEX / (name + '_checkpoint.json'))
        schema = cp['state_schema']
        if schema['sha256'] in reg['schemas']:
            rows.append((schema['count'], schema['sha256'], 'codex ' + name, 'schema already confirmed above'))
            continue
        table = sc.table_from_schema(schema, rn.LIVE_LAYOUT, rn.LIVE_API)
        sc.registry_add(reg, schema, table, 'checkpoint of %s (Codex, 2026-11-28), route B on the live layout of %s' % (name, stamp()))
        rows.append((schema['count'], schema['sha256'], 'codex ' + name, 'B'))
    # every entry must reproduce itself
    for sha, e in reg['schemas'].items():
        sc.table_from_registry(dict(version=e['version'], sha256=sha, count=e['count']), reg)
    reg['written'] = stamp()
    out.write('confirmed_schemas.json', reg)
    for r in rows:
        print('%5d  %s  %-22s %s' % r)


def contract(out):
    c = dict(
        author='claude', date='2026-11-28', item='N07.2.1', task='research/2026-11-28-nct-N0721-analyzers-handoff.md', adapter=sc.ADAPTER_VERSION,
        metric_definitions=mt.DEFINITIONS_VERSION, alignment_rule=cmp.RULE, new_ODE_integrations=0,
        name_levels=dict(
            physical='backend order and labels hashed by the run into state_schema.sha256',
            saved='the columns a result carries: physical names after the display renames of the facade',
            analysis='unique keys: saved names with the RNA / ribosomal-protein export labels split into nrt_RNA_* and nrt_protein_*',
            hash_formula="sha256(json.dumps(list(names), ensure_ascii=True, separators=(',', ':')).encode()), as in model_contracts_codex.state_schema",
            routes=dict(A='run kept its columns: display renames undone with the reviewed labels of the layout file; accepted on hash equality; block order free; unknown blocks marked unsupported',
                        B='run kept only the schema hash: reviewed layout blocks composed in the order of state_schema; accepted on hash equality',
                        C='registry of schemas confirmed by A or B; the hash is recomputed at every use'),
            rejected=['a list whose hash differs from the stored schema hash', 'a duplicate analysis name that the reviewed RNA / protein split does not explain',
                      'a base label that is not a reviewed label of the layout file', 'a positional guess from the length of the array']),
        passport=dict(
            version=2, mandatory=list(sc.REQUIRED),
            fields=dict(kind='saved run / short pair / restored / result of a model call / synthetic / chain of stages',
                        trajectory='kind (file | array | chain), path, bytes, sha256 of the file (or of the in-memory arrays), manifest that lists the hash',
                        names='count, physical / saved / analysis hashes, blocks with start and size, route, unsupported blocks',
                        schema='version, sha256, count as stored by the run',
                        config='the configuration saved by the run (or the restored part of it); never the working tree',
                        config_fingerprint='fingerprint stored in the checkpoint of the run; null when the run stored none',
                        config_complete='true when config is the whole configuration dictionary of the host; false when only a part was saved or restored',
                        config_sha256_sorted_json='digest of the configuration inside the passport, computed by this package; it is NOT the fingerprint of the run unless fingerprint_check says verified',
                        fingerprint_check='verified when the saved configuration hashes to the fingerprint by the contract statement found in the host source of the run version; otherwise not_verified with the reason',
                        fingerprint_scope='what the fingerprint covers; for the reviewed contract: the configuration only, no schedules (includes_forcing=false)',
                        forcing='external schedules of the run: activity (branch, rows, digest, opening integral) and oxidant (factor, rows, digest); null when unknown',
                        sources='hashes of the source version (snapshot manifest, layout, facade); for restored passports also the hashes recorded by the author of the run',
                        geometry_units='nuclear_to_cytoplasmic_volume of THIS run, compartment volumes, unit conventions',
                        resources='resource branch and schema key', competitor='status absent | zero | positive and the competitor parameters as given',
                        NDPK='other_basal_GTP_use_uM_s', transport_supports='values of the seven schedule multipliers and where they come from; null if unknown',
                        time='rows, first, last, origin, strictly_increasing, repeated_times',
                        checkpoint='path, time, fingerprint, digest of the checkpoint, digest of the checkpoint the run started from, link to the last row',
                        restoration='how every restored part was obtained', limitations='what could not be verified or restored'),
            checks_before_any_metric=['number of columns equals the number of names', 'name hashes of passport and table agree', 'schema hash equals the hash of the physical names',
                                      'time length, monotone time, finite values', 'competitor: zero or four states, consistent with the configuration',
                                      'a block present in the schema has its parameters in the passport', 'blocks tile the state vector', 'payload hash when the caller supplies one',
                                      'volume ratio present when the transport block is present']),
        physical_setup=dict(
            rule=cmp.PHYSICAL_SETUP_RULE, where='compare_claude.compatibility; called by strict_pair, paired_difference and chain before any difference is taken',
            compared=['state names and competitor status', 'every key of the saved configuration, geometry included (deep comparison; a configuration changed after its passport was issued is refused)',
                      'identity of the configuration: a pair of equal fingerprints, or two complete saved configurations; two missing fingerprints are not evidence',
                      'transport supports', 'resource branch and resource parameters', 'external schedules (forcing)', 'source version', 'origin of the state: start checkpoint, time origin, first state'],
            strict_pair='everything above must be equal; only the solver settings may differ (reported as solver_settings_differ)',
            same_preparation='everything equal except the declared load_fields, a subset of %s; default (activity,); an undeclared difference is a refusal' % (cmp.LOAD_FIELDS,),
            stage_joint='the same configuration, resources and sources; the later stage must start at the time and state where the earlier ended, and from its checkpoint when both digests are recorded; schedules and supports belong to each stage',
            fingerprints='different fingerprints are a refusal when both passports declare the fingerprint free of the load (includes_forcing=false) and always for strict pairs and stage joints; otherwise the full comparison of the configurations decides',
            missing_evidence='refusal; archival=True turns missing evidence (never a difference) into a limitation carried by the result',
            not_changed='no criterion of numerical convergence was added or changed'),
        export_of_new_results=dict(
            where='runs_claude.export_metadata', checkpoint_fields=list(rn.CHECKPOINT_FIELDS),
            refused=['empty or partial checkpoint', 'checkpoint of another state schema', 'checkpoint at a time other than the last time of the trajectory',
                     'checkpoint state other than the last row', 'baseline state of another size or other than the baseline of the result',
                     'configuration that does not hash to the fingerprint of the checkpoint (when the contract of the run version is confirmed)', 'no source version', 'no transport supports'],
            fingerprint_contract=sc.FINGERPRINT_CONTRACT,
            boundary='the contract is confirmed by finding this statement in the TEXT of the host source of the run version (host_source_path). Without that source, or if the statement is absent, '
                     'the link fingerprint <-> configuration is not verified: the passport lists this in limitations, fingerprint_check is not_verified and fingerprint_scope is null; '
                     'a foreign but structurally valid configuration cannot then be recognised. The common series should require fingerprint_check.status == verified.'),
        statuses=dict(passed='criterion evaluated and met', failed='criterion evaluated and not met', not_assessed='the window or the common grid is missing or too short; never a pass',
                      not_applicable='the block the quantity needs is switched off in this run', undefined='zero denominator or missing declared input; never a huge number',
                      not_supported='terms of a present block are not implemented; no number is reported'),
        metrics=dict(
            nuclear_TDP_fraction=dict(unit='fraction', definition='host state nuclear_intact_TDP_fraction', historical_name='nuclear_TDP_fraction', changed=False),
            TDP_total_uM=dict(unit='uM per cytoplasmic reference volume (amount)', definition='TDP_c + TDP_n + TDP.KPNA.KPNB1_c + TDP.KPNA.KPNB1_n', changed=False),
            TDP_N_over_C=dict(unit='ratio of concentrations', definition='((TDP_n + TDP.KPNA.KPNB1_n) / r) / (TDP_c + TDP.KPNA.KPNB1_c)', changed=False),
            TDP_in_carrier_complex_fraction=dict(unit='fraction of amount', definition='(complex_c + complex_n) / TDP_total', changed=False),
            free_RanGTP_nuc_uM=dict(unit='uM nuclear', definition='RanGTP_n / r', changed=False), free_RanGTP_cyt_uM=dict(unit='uM cytoplasmic', definition='RanGTP_c', changed=False),
            free_RanGDP_nuc_uM=dict(unit='uM nuclear', definition='RanGDP_n / r', changed=False), free_RanGDP_cyt_uM=dict(unit='uM cytoplasmic', definition='RanGDP_c', changed=False),
            RanGTP_gradient_N_over_C=dict(unit='ratio of concentrations', definition='(RanGTP_n / r) / RanGTP_c', changed='only where RanGTP_c is exactly zero: undefined instead of a division by the floor 1e-300'),
            Ran_nuclear_fraction_NCT_block=dict(unit='fraction of amount', scope='Ran species of the transport block', historical_name='Ran_nuclear_fraction', changed=False),
            Ran_nuclear_fraction_shared_pool=dict(unit='fraction of amount', scope='transport block + Ran held by pre-ribosome export complexes (XPO1_Ran_units_per_particle each)', new=True),
            Ran_total_shared_uM=dict(unit='uM per cytoplasmic reference volume (amount)', new=True),
            pore_occupancy_NCT_eight_carriers=dict(unit='fraction', scope='eight carrier species of the transport block, without clipping', definition='L / (K + L), L = sum over carriers of x_c + x_n / r',
                                                   historical_name='pore_occupancy', changed=False),
            pore_load_shared_uM=dict(unit='uM', definition='transport_codex.pore_load (eight carriers + competitor complex) + rna_transport_codex.extra_load (export carriers, RNA cargo, ribosomal-protein complexes, pre-ribosomes), max(x, 0) as in the model', new=True),
            pore_occupancy_shared=dict(unit='fraction', definition='L_shared / (K + L_shared)', new=True), pore_gate_shared=dict(unit='factor', definition='1 / (1 + L_shared / K)', new=True),
            competitor_total_uM=dict(unit='uM per cytoplasmic reference volume (amount)', definition='free_c + free_n + complex_c + complex_n', new=True),
            competitor_bound_uM=dict(unit='amount', definition='complex_c + complex_n', new=True),
            competitor_nuclear_amount_fraction=dict(unit='fraction of amount', definition='(free_n + complex_n) / total; undefined for a zero pool', new=True),
            competitor_free_N_over_C=dict(unit='ratio of concentrations', definition='(free_n / r) / free_c; undefined when free_c is zero', new=True)),
        conserved_totals=dict(
            groups={k: list(v) for k, v in mt.GROUPS.items()},
            rules=['KPNA and KPNB1 contain both competitor complexes when the branch exists', 'the competitor complexes contain no Ran',
                   'KPNB1_total_shared = block sum + all ribosomal-protein . importin-beta complexes (conserved when the export block exists)',
                   'Ran_total_shared = block sum + XPO1_Ran_units_per_particle x pre-ribosome XPO1.RanGTP forms (conserved when the export block exists)',
                   'TDP_total is not conserved; TDP_total - TDP_supply + TDP_loss is', 'these are not independent extra stocks']),
        RanGTP_balance=dict(
            equation='dC/dt = P c6 (N - C) + k_off [CAS.KPNA.RanGTP]_c - (k_GAP c3 + k_rel ([KPNB1]_c + [KPNA.KPNB1]_c + [TDP.KPNA.KPNB1]_c + [X.KPNA.KPNB1]_c) + k_CAS c5 [CAS]_c [KPNA]_c + k_RP sum[RP.KPNB1]_c) C',
            stationary_form='N / C = 1 + (removal - k_off [CAS.KPNA.RanGTP]_c / C) / (P c6)', parameters='of the run; supports c3, c5, c6 from the passport',
            stationary_check='only at points where |dC/dt| (finite differences of the saved pool) is below 1e-6 of the throughput; otherwise not_applicable',
            transient_check='the balance integrated over the window (trapezoid on the saved grid) against the change of the pool'),
        GTP_budget=dict(
            equation='dGTP/dt = (NDPK_forward - NDPK_reverse) - elongation - (RCC1_forward - RCC1_reverse) - (GTP_soma - GTP_local) / tau / (V_soma / V_process)',
            window='all terms over one window; the transfer to the local pool is the trapezoid mean of the saved values on the saved grid; the change of the pool is kept',
            window_rule=mt.BUDGET_WINDOW_RULE,
            window_fields='requested_window_s and window_s (actual) are separate; a request the data do not cover gives status not_assessed with the reason and NO closure; '
                          'diagnostic_partial=True adds partial_diagnostic (budget of the saved points inside the request), labelled as not being the budget of the request',
            bases='elongation above the original basal use 2 j, and above 2 j times the GTP factor: two different numbers (legacy 168 h: 5.38 % and 6.53 %)',
            verified_resource_blocks=list(mt.BUDGET_BLOCKS_VERIFIED), other_blocks='mitochondrial and unreviewed blocks: status not_supported, no number',
            not_added='other_basal_GTP_use_uM_s changes only the sizing of the NDPK coefficient; the analysis adds no GTP or ATP use for it'),
        effective_parameters=dict(scalar='facilitated_permeability_s_inv is marked NOT USED when carrier_permeabilities_s_inv is given',
                                  competitor='association, dissociation, passive and carrier permeability: explicit value or the inherited TDP proxy, with the source named'),
        time_alignment=dict(declared=cmp.RULE + ': keys = time - origin of the own run, float64, no rounding; equal keys only (or an explicit tolerance below half of the smallest spacing); '
                            'equal multiplicity of repeated times or an explicit repeated=last; points of one grid only are counted, never interpolated; '
                            'a strict pair needs at least 10 common rows and a common grid that reaches the end of both runs',
                            historical='regression only: keys rounded to 1 ms, intersection, last occurrence (analyze_loads_claude.common)'),
        strict_pair=dict(same_system='see physical_setup: the whole saved configuration, resources, sources, supports and schedules, not four sections of the configuration',
                         criterion='max |fine - coarse| / (1 + |coarse|) < 3e-5 over all common rows and states (historical criterion, unchanged)',
                         selected='pre-registered observables: relative error < 1e-3; an observable that stays below 1e-6 is not judged', selected_list=list(mt.PREREGISTERED),
                         ledgers='all exchange ledgers (names containing %s) stay in the diagnosis, one row each' % (cmp.EXCHANGE,),
                         candidate_scale='|difference| / (P0 + gross throughput): reported separately, changes no status'),
        tolerances=dict(rule='transfer by unique analysis name; old values exactly; uncovered states get no value and are listed', proposal_for_competitor=PROPOSAL,
                        proposal_status='proposal only; tolerances and the grid of the future series need a separate protocol decision'),
        output='only into the explicit --output directory; no file of another origin is replaced')
    out.write('contract.json', c)


def names(out, run):
    r = load(run)
    tb = r.table
    block_of = {}
    for b in tb.blocks:
        for i in range(b['start'], b['start'] + b['size']):
            block_of[i] = b['name']
    lines = ['index,block,physical,saved,analysis']
    lines += ['%d,%s,%s,%s,%s' % (i, block_of[i], p, s, a) for i, (p, s, a) in enumerate(zip(tb.physical, tb.saved, tb.analysis))]
    tag = '%d_%s' % (len(tb), tb.physical_sha256[:8])
    out.write('name_table_%s.csv' % tag, text='\n'.join(lines) + '\n')
    out.write('name_table_%s_summary.json' % tag, dict(run=run, **tb.summary()))
    print(tag, tb.summary()['renamed_slots'], tb.summary()['split_labels'])


def passport(out, run):
    r = load(run)
    out.write('passport_%s.json' % run.replace(':', '_'), r.passport)


def end(a):
    return float(a[-1])


def metrics(out, run):
    r = load(run)
    m = mt.transport_metrics(r)
    ca = mt.conserved_amounts(r)
    g = mt.rangtp_gradient_balance(r)
    t = r.time_s
    lo = max(t[0], t[-1] - 86400.)
    res = dict(run=run, written=stamp(), passport_kind=r.passport['kind'], states=int(r.state.shape[1]), rows=int(len(t)), time_s=[float(t[0]), float(t[-1])], competitor=r.competitor,
               definitions=mt.DEFINITIONS_VERSION, end_values={k: end(v) for k, v in m['values'].items()}, units=m['units'], not_available=m['status'],
               conserved_totals=dict(end={k: end(v) for k, v in ca['values'].items()}, drift=mt.drift(ca['values']), conserved=ca['conserved'], not_available=ca['status'], note=ca['note']),
               RanGTP_balance={k: (v if not isinstance(v, np.ndarray) else end(v)) for k, v in g.items() if k != 'terms_over_P'} if 'terms_over_P' in g else g,
               RanGTP_balance_terms_over_P_end={k: end(v) for k, v in g['terms_over_P'].items()} if 'terms_over_P' in g else None,
               effective_parameters=mt.effective_parameters(r), GTP_budget=mt.gtp_budget(r, lo, t[-1]), limitations=r.passport['limitations'])
    out.write('metrics_%s.json' % run.replace(':', '_'), res)


def pair(out, combo, mode, finer):
    a = rn.series_run('load_%s_repeated%s' % (combo, '' if finer == 'strict' else '_strict'))
    b = rn.series_run('load_%s_repeated_%s' % (combo, finer))
    p = cmp.strict_pair(a, b, mode=mode, expected_ledgers=16)
    p['candidate_ledger_scale'] = cmp.candidate_ledger_scale(a, b, mode='historical' if mode == 'historical' else 'declared')
    p.update(coarse=a.label, fine=b.label, written=stamp())
    out.write('pair_%s_%s_%s.json' % (combo, finer, mode), p)
    print(combo, finer, mode, p.get('max_scaled'), p['status'])


def atol(out, kind, run):
    src = rn.read_json(rn.SERIES / ('atol_Burley_%s.json' % kind))
    old = rn.series_table(kind, rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_checkpoint.json' % kind))['state_schema'])
    new = load(run).table
    tr = cmp.transfer_atol(old, src['atol'], new, proposal=PROPOSAL)
    tr.update(source_file='data/2026-11-21-nct-loads-redox-carbon/atol_Burley_%s.json' % kind, source_sha256=src['sha256'], target_run=run, target_names=new.analysis, written=stamp(),
              status='prepared for review; not used in any run; uncovered states are null')
    out.write('atol_transfer_%s_to_%s.json' % (kind, run.replace(':', '_')), tr)
    print(kind, run, 'carried', tr['carried'], 'uncovered', tr['uncovered'])


def manifest(out):
    def entry(p):
        p = Path(p)
        return dict(path=rn.rel(p), bytes=p.stat().st_size, sha256=sc.file_sha256(p))
    code = [entry(B / n) for n in CODE]
    small = [rn.SNAP_LAYOUT, rn.SNAP_API, rn.LIVE_LAYOUT, rn.LIVE_API, rn.HANDOFF_MANIFEST, rn.SERIES / 'source_manifest.json', rn.SERIES / 'protocol.json',
             rn.SERIES / 'prep_assessment_h168.json', rn.SERIES / 'load_analysis.json', rn.SERIES / 'observe.py', rn.SERIES / 'common.py']
    small += [rn.SERIES / ('atol_Burley_%s.json' % k) for k in rn.RES] + [rn.RUNS / ('columns_%s.json' % k) for k in rn.RES]
    small += sorted(rn.CODEX.glob('*.json')) + sorted(rn.CODEX.glob('*.py'))
    traces = sorted(rn.CODEX.glob('live_*_trace.npz'))
    man = rn.handoff_manifest()
    tags = ['prep_%s_h%d' % (c, h) for c in ('legacy_base', 'nominal_redox', 'effective_carbon') for h in (24, 72, 168)]
    tags += ['load_%s_repeated%s' % (c, s) for c in rn.COMBOS for s in ('', '_strict', '_stricter')]
    series = []
    for tag in tags:
        for suffix in ('_trace.npz', '_done.json', '_checkpoint.json'):
            p = rn.RUNS / (tag + suffix)
            series.append(dict(path=rn.rel(p), bytes=p.stat().st_size, sha256=man['files'][rn.rel(p)], hash_source='input manifest v2 (verified against the file at every reading of a trace by series_run)'))
    docs = [entry(B / n) for n in DOCS if (B / n).exists() and n != 'README.md']
    out.write('manifest.json', dict(
        author='claude', written=stamp(), item='N07.2.1', note='code of the analysis package and the inputs its checks read; nothing here was produced by a new model run',
        code=code, results_and_contract=docs, readme_note='README.md is rewritten by the navigation tool of the project and is therefore not hashed here', small_inputs=[entry(p) for p in small], codex_short_traces=[entry(p) for p in traces], series_inputs=series,
        input_manifest=dict(path=rn.rel(rn.HANDOFF_MANIFEST), sha256=man['sha256']),
        live_files_note='state_layout_v1.json and model_api.py of the working tree change while other plan items are connected; their hashes here are those at the time of writing. '
                        'The confirmed schemas do not depend on them (route C).'))
    print('code files', len(code), 'small inputs', len(small), 'series files', len(series))


def status_report(out):
    """Readable report on the historical marks, from test_results.json of the same output directory (written by tests.py)."""
    res = rn.read_json(out.path / 'test_results.json')
    c2 = res['checks']['2']
    if c2['status'] == 'not_assessed':
        raise sc.SchemaError('the test results of this directory do not contain the 18 strict pairs')
    d = c2['detail']
    saved = rn.read_json(rn.SERIES / 'load_analysis.json')['combinations']
    f = lambda x: '—' if x is None else '%.7e' % x
    mark = lambda ok: 'пройдено' if ok else 'НЕ пройдено'
    md = ['# Исторические отметки строгих пар: сохранены', '',
          '[claude] %s. Собрано командой `analyze.py status-report` из [test_results.json](test_results.json); новых интегрирований нет. '
          'Критерий прежний: max |точный − грубый| / (1 + |грубый|) < 3e-5. «Сохранено» — число из `load_analysis.json` серии 2026-11-21; '
          '«воспроизведено» — новым читателем по именам, прежним правилом выравнивания времени.' % stamp(), '',
          '| Сочетание | Пара | Сохранено | Воспроизведено | Отметка | Худшее состояние | Строк сравнено | По всем строкам (новое правило) | Строк | Отметка по новому правилу (справочно) |',
          '|---|---|---|---|---|---|---|---|---|---|']
    for combo, v in d['pairs'].items():
        for label, key, title in (('ordinary_strict', 'strict_pair', 'обычный / строгий'), ('strict_stricter', 'strict_vs_stricter', 'строгий / более строгий')):
            p, s, q = v[label], saved[combo][key], v[label]['declared_rule']
            md.append('| %s | %s | %s | %s | %s | `%s` | %d | %s | %s | %s |' % (combo, title, f(s['max_scaled']), f(p['max_scaled']), mark(p['status'] == 'passed'), p['worst']['saved_name'], p['common_rows'],
                      f(q.get('max_scaled')), q.get('common_rows', '—'), '—' if 'refused' in q else mark(q['scaled_status'] == 'passed')))
    n = d['counts']
    md += ['', 'Итог: %d пар; отрицательных отметок %d (обычный / строгий) и %d (строгий / более строгий); худшее во второй группе %s (%s). Расхождений с сохранёнными полями: %d.' % (
               n['pairs'], n['negative_ordinary_strict'], n['negative_strict_stricter'], f(d['worst_strict_stricter']['max_scaled']), d['worst_strict_stricter']['combination'], len(d['mismatches'])),
           '', 'Столбцы «по всем строкам» — справочная диагностика: прежнее правило округляло время до 1 мс и брало последнюю из совпавших строк, поэтому часть строк не сравнивалась. '
           'Исторические отметки этим не меняются; порог и правило будущей серии — решение протокола.']
    out.write('historical_status.md', text='\n'.join(md) + '\n')


def migration(out):
    """Table of name / alias migration, built from the confirmed schemas themselves."""
    layout = sc.load_layout(rn.SNAP_LAYOUT)['data']
    tables = []
    for kind in rn.RES:
        cp = rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_checkpoint.json' % kind))
        tables.append(('серия 2026-11-21, ' + kind, rn.series_table(kind, cp['state_schema']), True))
    for name in ('live_on', 'live_on_redox', 'live_on_carbon'):
        tables.append(('Codex 2026-11-28, ' + name, rn.codex_run(name).table, False))
    base = tables[0][1]
    md = ['# Миграция имён и алиасов', '',
          '[claude] %s. Собрано командой `analyze.py migration` из подтверждённых схем; новых расчётов нет. [README](README.md) · [контракт](contract.json).' % stamp(), '',
          '## Три уровня имён', '',
          '| Схема | Состояний | Хеш физических имён (хеш схемы запуска) | Хеш сохранённых имён | Хеш имён анализа | Сохранённые имена сверены с файлом запуска |', '|---|---|---|---|---|---|']
    for title, tb, checked in tables:
        md.append('| %s | %d | `%s` | `%s` | `%s` | %s |' % (title, len(tb), tb.physical_sha256, tb.saved_sha256, tb.analysis_sha256, 'да' if tb.origin.get('saved_columns_checked') else 'нет: запуск имён не сохранял'))
    md += ['', '## Слоты с несколькими именами', '',
           '| Слот | Имя в базовом списке раскладки | Другие допустимые метки раскладки | Физическое имя запусков (подтверждено хешем) | Сохранённое имя фасада | Имя анализа |', '|---|---|---|---|---|---|']
    slots = sorted({int(k) for k in layout['legacy_aliases']} | {r['index'] for r in base.summary()['renamed_slots']})
    for i in slots:
        md.append('| %d | `%s` | %s | `%s` | `%s` | `%s` |' % (i, layout['base_1600'][i], ', '.join('`%s`' % a for a in layout['legacy_aliases'].get(str(i), [])) or '—', base.physical[i], base.saved[i], base.analysis[i]))
    md += ['', 'Физическое имя не угадывается: перебираются допустимые метки раскладки, и принимается единственный вариант, чей SHA-256 равен хешу схемы запуска. '
           'Во всех шести схемах выбор один и тот же. Переименования фасада взяты из текста `model_api.py` версии источника; для серии они сверены с сохранёнными `columns`.', '',
           '## Разделение меток экспорта РНК и рибосомных белков', '']
    info = base.origin['export_split']
    b = base.block('RNA_export_full')
    dup = len(base.saved) - len(set(base.saved))
    md += ['Блок экспорта: %d состояний с индекса %d. В сохранённых именах %d повторов: поля `nuclear_free` и `cytoplasmic_free` %d генов рибосомных белков есть и у РНК, и у белка.' % (b['size'], b['start'], dup, info['protein_genes']), '',
           '| Записи | Число | Сохранённое имя | Имя анализа |', '|---|---|---|---|',
           '| РНК: %d генов × 8 полей | %d | `nrt_<ген>_<поле>_uM` | `nrt_RNA_<ген>_<поле>_uM` |' % (info['RNA_genes'], 8 * info['RNA_genes']),
           '| Белок: %d генов × 4 поля | %d | `nrt_<ген>_<поле>_uM` | `nrt_protein_<ген>_<поле>_uM` |' % (info['protein_genes'], 4 * info['protein_genes']),
           '| Предрибосомы, переносчики, счётчики | %d | без изменения | без изменения |' % info['rest'], '',
           'Правило то же, что у `integrated_columns` в `integrated_neuron.py`. Разделение применяется только внутри блока, границы которого подтверждены, и только если записи имеют описанную структуру; любой оставшийся повтор отвергается.', '',
           'Пример: `nrt_RPSA_nuclear_free_uM` — индекс %d (РНК, `%s`) и индекс %d (белок, `%s`).' % (
               base.index('nrt_RNA_RPSA_nuclear_free_uM'), 'nrt_RNA_RPSA_nuclear_free_uM', base.index('nrt_protein_RPSA_nuclear_free_uM'), 'nrt_protein_RPSA_nuclear_free_uM'), '',
           '## Блоки и сдвиг при включении конкурента', '', '| Схема | Блоки (начало, размер) |', '|---|---|']
    for title, tb, _ in tables:
        md.append('| %s | %s |' % (title, '; '.join('%s (%d, %d)' % (x['name'], x['start'], x['size']) for x in tb.blocks)))
    md += ['', '| Пара схем | Общих имён | Сменили индекс | Только в новой |', '|---|---|---|---|']
    for (t_old, old, _), (t_new, new, _) in zip(tables[:3], tables[3:]):
        common = [n for n in old.analysis if new.has(n)]
        moved = sum(1 for n in common if old.index(n) != new.index(n))
        only = [n for n in new.analysis if not old.has(n)]
        md.append('| %s → %s | %d | %d | %s |' % (t_old, t_new, len(common), moved, ', '.join('`%s` (%d)' % (n, new.index(n)) for n in only)))
    md += ['', 'Четыре состояния конкурента стоят после 33 состояний транспорта и перед блоком экспорта РНК; девять счётчиков транспорта прежние. '
           'Все состояния после вставки сдвинуты на 4, поэтому любой перенос по позиции (вектор допусков, срез блока экспорта, индексы хлора и кислотного блока) даёт неверные столбцы без ошибки.']
    out.write('name_migration.md', text='\n'.join(md) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=('confirm-schemas', 'contract', 'names', 'passport', 'metrics', 'pair', 'atol', 'manifest', 'status-report', 'migration'))
    ap.add_argument('args', nargs='*')
    ap.add_argument('--output', required=True)
    ap.add_argument('--replace', action='store_true')
    ap.add_argument('--mode', default='historical', choices=('historical', 'declared'))
    ap.add_argument('--finer', default='strict', choices=('strict', 'stricter'))
    a = ap.parse_args()
    out = Output(a.output, a.replace)
    if a.command == 'confirm-schemas':
        confirm_schemas(out)
    elif a.command == 'contract':
        contract(out)
    elif a.command == 'manifest':
        manifest(out)
    elif a.command == 'status-report':
        status_report(out)
    elif a.command == 'migration':
        migration(out)
    elif a.command == 'pair':
        pair(out, a.args[0], a.mode, a.finer)
    elif a.command == 'atol':
        atol(out, a.args[0], a.args[1])
    else:
        dict(names=names, passport=passport, metrics=metrics)[a.command](out, a.args[0])
    print('written:', out.written, '->', out.path)


if __name__ == '__main__':
    main()
