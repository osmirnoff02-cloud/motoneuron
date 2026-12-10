"""[codex] 2026-12-10. N10.2.2 short release regression, from the 1520 h checkpoint.

Run from the repository root with Python 3.12 and the locked dependencies:
python -I -B -X utf8 tests/check_seeded_capture.py --output outputs/capture
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rest_model as rm

CAPTURE = 'tdp_seeded_capture_cumulative'
PRIMARY = 'aggregate_primary_formation_cumulative'
KEY = 'tdp_seeded_capture_schedule'
K = 2e-5  # scenario for testing, per normalized amount of intact TDP per second


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    out = parser.parse_args().output.resolve()
    if out.is_relative_to(rm.ROOT) and not out.is_relative_to(rm.ROOT / 'outputs'):
        parser.error('Use outputs/ or a directory outside the package')
    out.mkdir(parents=True, exist_ok=False)
    protocol = rm.read(rm.ASSETS / 'protocol.json')
    engine = rm.load()
    np = engine.np
    settings = rm.BuildSettings()
    built = engine.describe(protocol, settings)
    cp = rm.port_checkpoint(rm.read(rm.ASSETS / 'checkpoint_1520h.json'), built)
    names = built['columns']
    assert len(names) == len(cp['state']) == 4727
    u, p, seed, gross, fraction, cyt, loss = [
        rm.column_index(names, name) for name in (
            'TDP_U', 'TDP_P', 'aggregate_slow_U', 'aggregation_cumulative', 'nuclear_intact_TDP_fraction',
            'nct_TDP_c_uM_cyt_equiv', 'nct_TDP_loss_uM_cyt_equiv')]
    scale = built['config']['budget']['tdp_uM_per_lineage_unit']
    z = cp['state']
    intact = z[u] + z[p]
    rate = K * z[cyt] / scale * (z[u] / intact) * z[seed]
    assert rate > 0
    summary = {}

    def block(label, start_cp, activity=None):
        start = start_cp['time_s']
        end = start + 1.
        folder = out / label
        schedule = None if activity is None else [[start, end, K, activity]]
        hooks = rm.Hooks(jacobian_reuse_s=3600., first_step_s=1.)
        response = engine.run_block(protocol, settings, start_cp, start, end, folder, hooks,
                                    sample_s=.5, tdp_seeded_capture_schedule=schedule)
        result = response['result']
        checkpoint = rm.read(folder / 'checkpoint.json')
        assert response['info']['checks_passed'] and checkpoint == response['checkpoint']
        assert checkpoint['state_schema'] == cp['state_schema'] and len(checkpoint['state']) == len(names)
        assert rm.read(folder / 'protocol.json').get(KEY) == schedule
        assert rm.read(folder / 'inputs.json')['options'].get(KEY) == schedule
        with np.load(folder / 'initial_rhs.npz') as initial, np.load(folder / 'final_rhs_0001.npz') as final:
            rhs = initial['rhs']
            assert rhs.shape == final['rhs'].shape == (len(names),)
        with np.load(folder / 'raw_0001.npz') as raw, np.load(folder / 'trace.npz') as trace:
            assert trace['state'].shape[1] == raw['state'].shape[1] == len(names)
            ledger = trace[CAPTURE]
            np.testing.assert_array_equal(ledger, result[CAPTURE])
            assert ledger.shape == trace['time_s'].shape
            assert ledger[0] == start_cp.get(CAPTURE, 0.)
            assert ledger[-1] == checkpoint[CAPTURE] == rm.read(folder / 'native_checkpoint_0001.json')[CAPTURE]
            np.testing.assert_array_equal(trace[PRIMARY], trace['state'][:, gross] - ledger)
            if activity:
                assert np.all(np.diff(ledger) > 0)
            else:
                assert np.all(ledger == ledger[0])
        summary[label] = dict(capture=float(ledger[-1]), native_checks=response['info']['native_checks'],
                              balances={key: result['checks'][key] for key in
                                        ('TDP_lineage_balance', 'aggregate_balance', 'nct_TDP_lineage', 'nct_nuclear_projection')})
        return checkpoint, rhs

    _, off = block('inactive', cp, 0.)
    active, on = block('active', cp, 1.)
    expected = np.zeros_like(on)
    expected[[u, seed, gross, fraction, cyt, loss]] = rate * np.array([-1., 1., 1., z[fraction] / intact, -scale, scale])
    np.testing.assert_allclose(on - off, expected, rtol=1e-9, atol=1e-15)
    np.testing.assert_array_equal(on[expected == 0], off[expected == 0])
    stopped, _ = block('restart_without_schedule', active)
    assert stopped[CAPTURE] == active[CAPTURE] > 0.
    report = dict(passed=True, physical_states=len(names), seconds_per_block=1., k=K,
                  initial_capture_rate=rate, max_rhs_error=float(np.max(abs(on - off - expected))), blocks=summary)
    rm.save(out / 'report.json', report)
    print(report, flush=True)


if __name__ == '__main__':
    main()
