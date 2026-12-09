"""[codex] 2026-12-02. Version 2 of the checkpointed rest driver.

Derived from REST-FIX-001; new explicit reference/numerics wrapper is separate.

Completion means numerical integration, never biological acceptance of rest.
Each committed block has native checkpoints, raw trajectories, RHS and hashes.
"""
import argparse
from dataclasses import asdict, replace
from pathlib import Path
import inspect
from functools import lru_cache
import math
import os
import sys
import time
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '2026-12-01-rest-driver'))
from storage import Inputs, attempt_name, committed, digest, event, plain, read, run_lock, write

B = Path(__file__).resolve().parent
ROOT = B.parents[1]
D = ROOT / 'data'
PRECISION = {'normal': (1e-8, 1e-10), 'tight': (3e-9, 1e-11)}


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--resume', action='store_true', help='Continue stored protocol; no scenario overrides')
    p.add_argument('--energy', choices=('legacy', 'yellen'))
    p.add_argument('--turnover', choices=('prior', 'fornasiero'))
    p.add_argument('--precision', choices=tuple(PRECISION))
    p.add_argument('--phase', choices=('diagnostic', 'prepare', 'hold'))
    p.add_argument('--duration-s', type=float)
    p.add_argument('--chunk-s', type=float)
    p.add_argument('--sample-s', type=float)
    p.add_argument('--max-step-s', type=float)
    p.add_argument('--aa-exchange-s', type=float)
    p.add_argument('--local-aa-exchange-s', type=float)
    p.add_argument('--from-run', type=Path, help='Start from last committed checkpoint of a compatible run')
    return p


def new_protocol(args):
    needed = ('energy', 'turnover', 'precision', 'phase', 'duration_s', 'chunk_s',
              'sample_s', 'max_step_s', 'aa_exchange_s', 'local_aa_exchange_s')
    if any(getattr(args, k) is None for k in needed):
        raise ValueError('New runs require explicit scenario, phase and all numerical/time settings')
    for key in needed[4:]:
        value = getattr(args, key)
        if not math.isfinite(value) or value <= 0:
            raise ValueError('Finite positive ' + key + ' required')
    if args.chunk_s > 86400:
        raise ValueError('A block may not exceed the native one-day centering interval')
    if args.phase == 'hold' and args.from_run is None:
        raise ValueError('Holding window requires a separately recorded prepared run')
    return dict(author='codex', date='2026-12-02', driver_version=2,
        biological=dict(energy=args.energy, turnover=args.turnover,
                        aa_exchange_s=args.aa_exchange_s, local_aa_exchange_s=args.local_aa_exchange_s,
                        electrical_geometry='Burley / WT20_2 uniform K4 / R3.2 spatial arithmetic + S1',
                        pcr_cr_ratio=1.0 if args.energy == 'yellen' else None),
        precision=args.precision, phase=args.phase, duration_s=args.duration_s,
        chunk_s=args.chunk_s, sample_s=args.sample_s, max_step_s=args.max_step_s,
        rtol=PRECISION[args.precision][0], atol=PRECISION[args.precision][1],
        solver='BDF with native full physical sparse Jacobian',
        acceptance='NOT ASSESSED: integration completion is not stable or healthy rest',
        from_run=str(args.from_run.resolve()) if args.from_run else None)


def load_model():
    # Set before importing numpy/scipy/numba. No visible helper process/window.
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[name] = '1'
    os.environ.pop('NUMBA_DISABLE_JIT', None)
    sys.path.insert(0, str(D / 'neuron-model'))
    # The historical module resolver scans sys.modules for each import. Cache
    # immutable path resolution during this import only, as in the R3 runner.
    # Restore pathlib before integration/source verification.
    original_resolve = Path.resolve
    Path.resolve = lru_cache(maxsize=16384)(original_resolve)
    try:
        from model_contracts import load_module
        model = load_module(D / '2026-11-30-fornasiero-model-integration/run_host.py', '_rest_driver_host01')
    finally:
        Path.resolve = original_resolve
    return model


def options(model, schedule, biological):
    api = model.api
    out = model.options(schedule, biological['turnover'] == 'fornasiero')
    substrate = out.get('substrate_parameters') or api.TranslationSubstrateParameters()
    # Match the existing local-mRNA facade's default; do not substitute a new cargo.
    local = out.get('local_translation_parameters') or api._lm35.cargo_parameters()
    out['substrate_parameters'] = replace(substrate, AA_exchange_s=biological['aa_exchange_s'])
    out['local_translation_parameters'] = replace(local, AA_exchange_s=biological['local_aa_exchange_s'])
    record = None
    if biological['energy'] == 'yellen':
        out, record = api.yellen_energy_inputs(out, pcr_cr_ratio=1.0)
    return out, record


def verify_config(config, bio):
    required = {'nuclear_transport', 'lysosome', 'endolysosome', 'shared_redox', 'branched_transport'}
    if not required <= config.keys():
        raise ValueError('Missing whole-neuron modules: ' + str(required - config.keys()))
    if config['nuclear_transport']['competitor_total_uM'] != 1.0:
        raise ValueError('NCT competitor setting changed')
    resources = config['shared_redox']['parameters']['mito_resources']
    if resources['ndpk_factor'] != 1.0:
        raise ValueError('NDPK resource parent changed')
    if config['translation_substrates']['AA_exchange_s'] != bio['aa_exchange_s']:
        raise ValueError('Somatic AA setting lost')
    if config['local_translation']['AA_exchange_s'] != bio['local_aa_exchange_s']:
        raise ValueError('Local AA setting lost')
    if config['branched_transport']['K'] != 4:
        raise ValueError('Spatial model lost')
    if bio['energy'] == 'yellen':
        en = config['energy']
        if not math.isclose(en['ATP0_uM'] / en['ADP0_uM'], 100., rel_tol=1e-12):
            raise ValueError('Yellen energy not present in final host config')
    mito = config['shared_redox']['mitochondria']
    target = 5.28 if bio['turnover'] == 'prior' else 20.482179439292402
    if not math.isclose(mito['parameters']['protein_half_life_d'], target, rel_tol=1e-12):
        raise ValueError('Turnover setting lost')
    if not mito['enabled']:
        raise ValueError('Mitochondrial module disabled')


def verify_solver_layout(columns, protocol):
    # Wrapper may assert a sealed tolerance mask before the first solver step.
    return None


def configure_solver_kwargs(fun, local, protocol, kwargs):
    # Opt-in wrapper can supply a fully recorded numerical Jacobian variant.
    return kwargs


def run_block(model, protocol, work, attempt, cp, start, end, tracker):
    import numpy as np
    from scipy.integrate import BDF
    host = model.rt.rt.host
    sg = model.rt.rt.r.schedule([(start, end, 0., 1., 0.)])
    opt, energy_record = options(model, sg, protocol['biological'])
    write(work / 'inputs.json', dict(options=opt, energy_record=energy_record,
          transport_arithmetic=model.arithmetic_record))
    original_solve, original_step = host.solve_ivp, BDF.step
    active = {}
    last_wall = 0.
    solves = 0
    observer_count = 0

    def progress(checkpoint, nfev):
        nonlocal observer_count
        observer_count += 1
        write(work / ('native_checkpoint_%04d.json' % observer_count), checkpoint)
        event(work / 'events_codex.jsonl', kind='native_checkpoint', model_s=checkpoint['time_s'], nfev=nfev)

    def step(solver):
        nonlocal last_wall
        before = solver.t
        message = original_step(solver)
        now = time.monotonic()
        if solver.t != before and active and (now - last_wall >= 25 or solver.status != 'running'):
            last_wall = now
            # Accepted step can overshoot a hybrid event. It is telemetry only,
            # never a restart checkpoint and never part of the accepted history.
            event(work / 'events_codex.jsonl', kind='accepted_solver_step',
                  model_s=active['offset'] + float(solver.t), nfev=solver.nfev,
                  njev=solver.njev, nlu=solver.nlu, restartable=False)
            print('accepted solver step', active['offset'] + float(solver.t), flush=True)
        return message

    def solve(fun, span, state, *args, **kwargs):
        nonlocal solves
        solves += 1
        local = inspect.currentframe().f_back.f_locals
        anchor = np.asarray(local['anchor']).copy()
        offset = float(local['offset'])
        active.update(offset=offset)
        if solves == 1:
            verify_solver_layout(local['state_columns'], protocol)
            verify_config(local['config'], protocol['biological'])
            write(work / 'schema.json', dict(columns=local['state_columns'], schema=local['schema'],
                config=local['config'], baseline=local['base'], fingerprint=local['fingerprint']))
            initial = state + anchor
            if len(initial) != 4727 or not np.isfinite(initial).all():
                raise ValueError('Unexpected full-state layout or nonfinite state')
            if cp is not None and not np.array_equal(initial, cp['state']):
                raise ValueError('Restart changed physical state')
            first_rate = fun(span[0], state)
            if not np.isfinite(first_rate).all():
                raise ArithmeticError('Nonfinite initial RHS')
            np.savez_compressed(work / 'initial_rhs.npz', time_s=offset,
                                state=initial, rhs=first_rate)
            write(work / 'initial_energy.json', dict(
                ATP_uM=initial[[120, 136, 282]], ADP_uM=initial[[121, 137, 283]],
                AMP_uM=initial[[122, 138, 284]], PCr_uM=initial[315:318],
                creatine_parameters=opt['creatine_parameters'],
                mitochondrial_reference_ATP_uM=local['config']['shared_redox']['mitochondria']['parameters']['ATP_reference_uM'],
                note='Construction targets and fixed mitochondrial reference are distinct; no dynamic clamp.'))
            print('Full initial state/RHS verified:', len(initial), 'states', flush=True)
            tracker.snapshot(work, 'before_solver')
        kwargs = configure_solver_kwargs(fun, local, protocol, kwargs)
        sol = original_solve(fun, span, state, *args, **kwargs)
        physical = sol.y.T + anchor
        # Save before host validators and facade observers, even on failure.
        np.savez_compressed(work / ('raw_%04d.npz' % solves),
            time_s=offset + sol.t, state=physical,
            depletion_s=offset + sol.t_events[0], soma_crossing_s=offset + sol.t_events[1],
            process_event_s=offset + sol.t_events[2],
            depletion_state=sol.y_events[0] + anchor if len(sol.y_events[0]) else np.empty((0, len(state))),
            process_event_state=sol.y_events[2] + anchor if len(sol.y_events[2]) else np.empty((0, len(state))))
        write(work / ('solver_%04d.json' % solves), dict(success=sol.success, message=sol.message,
              offset_s=offset, span=span, nfev=sol.nfev, njev=sol.njev, nlu=sol.nlu))
        if sol.success and len(sol.t) and not len(sol.t_events[0]):
            np.savez_compressed(work / ('final_rhs_%04d.npz' % solves),
                time_s=offset + sol.t[-1], state=physical[-1], rhs=fun(sol.t[-1], sol.y[:, -1]))
        return sol

    host.solve_ivp, BDF.step = solve, step
    event(work / 'events_codex.jsonl', kind='starting_host', start_s=start, end_s=end)
    try:
        result = model.api.run_integrated_neuron(sg, **opt, checkpoint=cp,
            output_step_s=protocol['sample_s'], max_step_s=protocol['max_step_s'],
            rtol=protocol['rtol'], atol=protocol['atol'], solver_method='BDF',
            solver_sparse_jacobian=True, center_solver_coordinates=True,
            retain_dense_solver_output=False, solver_observer=progress)
    finally:
        host.solve_ivp, BDF.step = original_solve, original_step
    t, state = result['time_s'], result['state']
    if t[0] != start or t[-1] != end or not np.isfinite(state).all() or observer_count < 1:
        raise ArithmeticError('Incomplete block')
    if cp is not None and not np.array_equal(state[0], cp['state']):
        raise ValueError('Physical discontinuity at block boundary')
    np.savez_compressed(work / 'trace.npz', time_s=t, state=state,
                        columns=np.asarray(result['columns']))
    write(work / 'checkpoint.json', result['checkpoint'])
    write(work / 'config.json', result['config'])
    checks = {k: v for k, v in result.items()
              if k == 'checks' or k.endswith('_validation') or k == 'solver_settings'}
    write(work / 'checks.json', checks)
    mito = next(v['mitochondrial_renewal'] for v in result.values()
                if isinstance(v, dict) and 'mitochondrial_renewal' in v)
    write(work / 'summary.json', dict(start_s=start, end_s=end, rows=len(t),
        capacity_start=mito['capacity'][0], capacity_end=mito['capacity'][-1],
        native_observer_calls=observer_count, solver_calls=solves, nfev=result['nfev'],
        integration_complete=True, stable_rest_accepted=False))
    tracker.snapshot(work, 'completed')
    return result['checkpoint']


def execute(args):
    output = args.output.resolve()
    if args.resume:
        overrides = {k: v for k, v in vars(args).items() if k not in ('output', 'resume') and v is not None}
        if overrides:
            raise ValueError('Resume uses stored settings; overrides rejected: ' + str(overrides))
        if not output.is_dir():
            raise ValueError('Missing run directory')
    else:
        protocol = new_protocol(args)
        output.mkdir(parents=True, exist_ok=False)
        if args.from_run and output == args.from_run.resolve():
            raise ValueError('New run must have a new directory')
    with run_lock(output):
        records = committed(output)
        cp = None
        expected = {}
        if args.resume:
            protocol = read(output / 'protocol.json')
            if digest(output / 'protocol.json') != read(output / 'protocol_seal.json')['sha256']:
                raise ValueError('Stored protocol changed')
            if records:
                cp = read(output / records[-1]['checkpoint'])
                expected = read(output / records[-1]['sources'])
            elif (output / 'initial_checkpoint.json').exists():
                cp = read(output / 'initial_checkpoint.json')
                expected = read(output / 'parent_sources.json')
            # Even an interrupted first block pins the inputs it consumed.
            for source in sorted(output.glob('block_*/*sources.json')):
                for key, value in read(source).items():
                    if key in expected and expected[key] != value:
                        raise ValueError('Inconsistent source history: ' + key)
                    expected[key] = value
        else:
            if args.from_run:
                parent = args.from_run.resolve()
                parent_protocol = read(parent / 'protocol.json')
                if parent_protocol['biological'] != protocol['biological']:
                    raise ValueError('Parent scenario differs; fresh inputs required')
                rows = committed(parent)
                if not rows:
                    raise ValueError('Parent has no committed block')
                cp = read(parent / rows[-1]['checkpoint'])
                expected = read(parent / rows[-1]['sources'])
                protocol['parent_checkpoint_sha256'] = digest(parent / rows[-1]['checkpoint'])
                protocol['parent_protocol_sha256'] = digest(parent / 'protocol.json')
                write(output / 'initial_checkpoint.json', cp)
                write(output / 'parent_sources.json', expected)
            protocol['start_s'] = float(cp['time_s']) if cp else 0.
            protocol['end_s'] = protocol['start_s'] + protocol['duration_s']
            write(output / 'protocol.json', protocol)
            write(output / 'protocol_seal.json', dict(sha256=digest(output / 'protocol.json')))
        if (output / 'initial_checkpoint.json').exists() and digest(output / 'initial_checkpoint.json') != protocol['parent_checkpoint_sha256']:
            raise ValueError('Initial checkpoint changed')
        tracker = Inputs(ROOT, output, expected)
        tracker.install()
        tracker.record(__file__)
        try:
            print('Loading full model with pinned inputs', flush=True)
            model = load_model()
            import numpy, scipy, numba
            if numba.config.DISABLE_JIT:
                raise ValueError('JIT disabled')
            environment = dict(python=sys.version, numpy=numpy.__version__, scipy=scipy.__version__, numba=numba.__version__)
            environment_path = output / 'environment.json'
            if environment_path.exists():
                if read(environment_path) != environment:
                    raise ValueError('Numerical runtime changed; start a separate candidate run')
            else:
                write(environment_path, environment)
            launch = attempt_name(len(records))
            write(output / (launch + '_environment.json'), dict(**environment, pid=os.getpid()))
            cursor = cp['time_s'] if cp else protocol['start_s']
            while cursor < protocol['end_s']:
                index = len(records)
                end = min(protocol['end_s'], protocol['start_s'] + (index + 1) * protocol['chunk_s'])
                if end <= cursor:
                    raise ValueError('Invalid committed clock/chunk sequence')
                tracker.verify()
                attempt = attempt_name(index)
                work = output / attempt
                work.mkdir()
                try:
                    next_cp = run_block(model, protocol, work, attempt, cp, cursor, end, tracker)
                    artifacts = {p.relative_to(output).as_posix(): digest(p)
                        for p in work.iterdir() if p.is_file() and p.name != 'README.md'}
                    record = dict(index=index, start_s=cursor, end_s=end,
                        protocol_sha256=digest(output / 'protocol.json'),
                        checkpoint=attempt + '/checkpoint.json', sources=attempt + '/completed_sources.json',
                        input_checkpoint_sha256=digest(output / records[-1]['checkpoint']) if records else protocol.get('parent_checkpoint_sha256'),
                        artifacts=artifacts)
                    write(output / ('commit_%05d.json' % index), record)
                    records.append(record)
                    cp, cursor = next_cp, end
                    event(output / 'progress_codex.jsonl', kind='block_committed', model_s=cursor,
                          elapsed_protocol_s=cursor-protocol['start_s'], index=index)
                except BaseException:
                    write(work / 'failure.json', dict(traceback=traceback.format_exc(),
                          last_committed_s=cursor, failed_target_s=end,
                          restart='Resume replays the incomplete block from the preceding committed checkpoint.'))
                    tracker.snapshot(work, 'failure')
                    raise
            event(output / 'progress_codex.jsonl', kind='integration_complete', model_s=cursor,
                  duration_s=protocol['duration_s'], stable_rest_accepted=False)
            print('Integration complete; stable rest NOT assessed:', output, flush=True)
        finally:
            tracker.enabled = False


if __name__ == '__main__':
    execute(parser().parse_args())
