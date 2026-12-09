"""Run the REST-FIX-005 rest experiments of Motoneuron with the explicit engine interface (rest_model.py).

[claude] 2026-12-08, public name run_rest.py (r2: package folder on sys.path, for python -I).  Each invocation is one Python process and writes only into --output.
Scenarios (as in release 0.9.0):
  inspect   build information only;
  smoke     120 s oxidant pulse (control, +5 %, -5 %) from the 1520 h checkpoint and 120 s withdrawal;
  rest      72 h at rest from the 1448 h checkpoint, checked against rest/checkpoint_1520h.json;
  recovery  one-hour signed oxidant pulse and 3-28 days of recovery;
  prepare   complete preparation 0-1520 h (rest/preparation.json; days of computing).
"""
import argparse
import copy
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # r2: works with python -I (isolated mode)
import rest_model as rm  # noqa: E402

OXIDANT = {'control': 1., 'plus': 1.05, 'minus': .95}


def hourly_hooks():
    """Solver settings of the release rest scenarios: Jacobian at most once per hour of solver time, first step 1 s."""
    return rm.Hooks(jacobian_reuse_s=3600., first_step_s=1.)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('scenario', choices=('inspect', 'smoke', 'rest', 'recovery', 'prepare'))
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--case', choices=('all', 'control', 'plus', 'minus'), default='all')
    p.add_argument('--days', type=int, default=28)
    p.add_argument('--smoke-seconds', type=float, default=120.)
    args = p.parse_args()
    out = args.output.resolve()
    if out.is_relative_to(rm.ROOT) and not out.is_relative_to(rm.ROOT / 'outputs'):
        p.error('Use outputs/ or a directory outside the package')
    if args.scenario == 'recovery' and not 3 <= args.days <= 28:
        p.error('--days must be between 3 and 28')
    out.mkdir(parents=True, exist_ok=False)
    protocol = rm.read(rm.ASSETS / 'protocol.json')
    engine = rm.load()
    settings = rm.BuildSettings()
    built = engine.describe(protocol, settings)
    rm.save(out / 'built_configuration.json', built['config'])
    rm.save(out / 'built_layout.json', dict(fingerprint=built['fingerprint'], schema=built['schema'], columns=built['columns'],
                                            baseline=built['base']))
    if args.scenario == 'inspect':
        return
    cases = ('control', 'plus', 'minus') if args.case == 'all' else (args.case,)
    if args.scenario == 'prepare':
        prepare(engine, out)
        return
    hour = 1448 if args.scenario == 'rest' else 1520
    port = {}
    cp = rm.port_checkpoint(rm.read(rm.ASSETS / f'checkpoint_{hour}h.json'), built, settings.aa_exchange_s, record=port)
    rm.save(out / 'initial_checkpoint.json', cp)
    rm.save(out / 'port_record.json', port)
    if args.scenario == 'smoke':
        pr = dict(protocol, sample_s=min(10., args.smoke_seconds / 2))
        for case in cases:
            start = cp['time_s']
            end = start + args.smoke_seconds
            pulse = engine.run_block(pr, replace_oxidant(settings, OXIDANT[case]), copy.deepcopy(cp), start, end,
                                     out / case / 'pulse', hourly_hooks())
            engine.run_block(pr, replace_oxidant(settings, 1.), pulse['checkpoint'], end, end + 120.,
                             out / case / 'withdrawal', hourly_hooks())
    elif args.scenario == 'rest':
        for h in range(1448, 1520, 24):
            cp = engine.run_block(protocol, settings, cp, h * 3600., (h + 24) * 3600., out / f'hours-{h}-{h + 24}',
                                  hourly_hooks())['checkpoint']
        from rest.verify import assess_rest
        report = assess_rest(out)
        rm.save(out / 'verdict.json', report)
        if not report['passed']:
            raise SystemExit(2)
    elif args.scenario == 'recovery':
        original = copy.deepcopy(cp)
        for case in cases:
            cp = copy.deepcopy(original)
            for phase in range(args.days + 1):
                start = cp['time_s']
                end = start + (3600 if phase == 0 else 86400)
                pr = dict(protocol, sample_s=10. if phase == 0 else 300., experiment=dict(recovery_day=phase))
                oxidant = OXIDANT[case] if phase == 0 else 1.
                cp = engine.run_block(pr, replace_oxidant(settings, oxidant), cp, start, end,
                                      out / case / ('pulse' if phase == 0 else f'recovery-day-{phase:02d}'), hourly_hooks())['checkpoint']
        if args.case == 'all':
            from rest.verify import assess_recovery
            report = assess_recovery(out, args.days)
            rm.save(out / 'verdict.json', report)
            if not report['passed']:
                raise SystemExit(2)


def replace_oxidant(settings, oxidant):
    return rm.BuildSettings(aa_exchange_s=settings.aa_exchange_s, oxidant=oxidant, kv7=settings.kv7,
                            soma_current_pA=settings.soma_current_pA)


def prepare(engine, out):
    """Complete preparation 0-1520 h.  Stages carry their exchange time; a change of exchange time moves the
    checkpoint to the new build by Engine.port (one configuration value differs)."""
    import numpy as np
    cp, previous = None, None
    for stage in rm.read(rm.ASSETS / 'preparation.json'):
        pr = stage['protocol']
        settings = rm.BuildSettings(aa_exchange_s=float(stage['effective_exchange_s']))
        if cp is not None and previous != settings:
            cp, _ = engine.port(cp, pr, previous, settings)
        hooks = hourly_hooks() if pr.get('first_step_s') else rm.Hooks()
        h = stage['start_h']
        while h < stage['end_h']:
            end = min(h + stage['chunk_h'], stage['end_h'])
            cp = engine.run_block(pr, settings, cp, h * 3600., end * 3600., out / f'hours-{h:g}-{end:g}', hooks)['checkpoint']
            h = end
        previous = settings
    rm.save(out / 'final_checkpoint.json', cp)
    with np.load(out / 'hours-0-1/initial_rhs.npz', allow_pickle=False) as fresh, \
            np.load(rm.ASSETS / 'initial_rhs.npz', allow_pickle=False) as original:
        state_dev = rm.baseline_deviation(fresh['state'], original['state'])   # 0.10.1: last digits may differ between CPUs
        assert state_dev <= rm.PORT_RTOL, state_dev
        initial_error = float(np.max(abs(fresh['rhs'] - original['rhs']) / (1 + abs(original['rhs']))))
    assert initial_error <= 3e-5
    from rest.verify import assess_rest
    report = assess_rest(out)
    report.update(scenario='complete_preparation_0_1520h', fresh_initial_state_exact=state_dev == 0.,
                  fresh_initial_state_max_relative=state_dev, initial_rhs_scaled_error=initial_error)
    rm.save(out / 'verdict.json', report)
    if not report['passed']:
        raise SystemExit(2)


if __name__ == '__main__':
    main()
