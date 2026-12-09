"""Continue the sealed 600-s host from 1112 h and follow the original 18 indexed physical states."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "data/2026-12-04-rest-soma-exchange"))
from run_plateau800 import PARENT, guard, native_checks, replace_function, window
from analyze_plateau800 import REGISTRY, assess, capacity_statistics, capacity_trace, trace, verify_sources
import numpy as np

START_H = 1112
ORIGIN = ROOT / "tmp/runtime-rest-plateau600_codex/normal_codex/hours-1088-1112_codex"
SEED = "191cef0005bc9069514c0a52eea8569d6338396c7adc1cf2591eab7cc4a6f67d"
SEAL = "850fa2325e64e3c2e2fedfef4bc16fd3216694855b4115a7abfc55715093bed9"
OUTPUT = ROOT / "tmp/runtime-rest-1112_codex"


def failed(rows):
    return {r["index"] for r in rows if r["role"] == "physical" and r["diagnostic_failing"]}


def case(root, start):
    return root / f"hours-{start}-{start+24}_codex"


def pooled(folders, registry, focus, end_rates):
    states, times, capacity = [], [], []
    previous_names = None
    for folder in folders:
        t, z, names = trace(folder)
        use = np.isin(t, np.arange(t[0], t[-1] + 1., 300.))
        assert use.sum() == 289
        t, z = t[use], z[use]
        if times:
            assert t[0] == times[-1][-1] and np.array_equal(states[-1][-1], z[0])
            assert np.array_equal(previous_names, names)
            t, z = t[1:], z[1:]
        previous_names = names
        times.append(t)
        states.append(z)
        capacity.append(capacity_trace(folder, z, names))
    t = np.concatenate(times)
    z = np.vstack(states)
    cap = np.vstack(capacity)
    assert len(t) == 865
    metrics = capacity_statistics(t, cap)
    passes = bool(np.all(cap >= .95) and np.all(np.abs(metrics["trend_pct_day"]) <= .1)
                  and np.all(np.array(metrics["range_pct"]) <= 1.) and np.all(np.abs(end_rates) <= .1))
    report = assess(t, z, names.tolist(), registry, t[0], t[-1])
    outside = failed(report["columns"])
    return dict(hours=[t[0]/3600, t[-1]/3600], capacity=metrics, passing_capacity=passes,
                focus_failed=sorted(focus & outside), physical_failed=sorted(outside),
                new_physical=sorted(outside - focus), unreviewed_failing=report["unreviewed_failing"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict-from", type=int, help="Strict numerical verification of one complete day.")
    args = parser.parse_args()
    strict = args.strict_from is not None
    first = args.strict_from if strict else START_H
    if first < START_H or (first - START_H) % 24:
        raise ValueError("Expected a day boundary at or after 1112 h")
    if guard.sha(ORIGIN/"checkpoint.json") != SEED or guard.sha(ORIGIN/"completed.json") != SEAL:
        raise ValueError("Original 1112 h checkpoint or its seal differs")
    original = guard.read(ORIGIN/"completed.json")
    guard.verify_entries(original["artifacts"], ORIGIN)
    registry = guard.read(REGISTRY)
    expected = guard.read(ORIGIN/"completed_sources.json")
    guard.verify_entries(expected)
    verify_sources(registry, expected)
    focus = failed(guard.read(ORIGIN/"diagnostic_columns.json")["rows"])
    assert len(focus) == 18 and original["result"]["roles"]["physical"] == 867
    base_protocol = guard.read(ORIGIN/"protocol.json")
    numerical_folder = PARENT.parent/"hold-fornasiero-tight-c6" if strict else PARENT
    profile = guard.sealed_protocol(numerical_folder)
    assert profile["biological"] == base_protocol["biological"] and base_protocol["intervention"]["effective"] == 600
    candidate = guard.load_candidate(profile)
    from storage import Inputs, write, run_lock
    import numba, scipy
    env = dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__)
    assert not numba.config.DISABLE_JIT and env == guard.read(ORIGIN/"environment.json")
    candidate.drv.options = candidate.candidate_options
    candidate.drv.verify_config = candidate.candidate_verify
    def solver(fun, local, protocol, kwargs):
        kwargs = candidate.configure_solver_kwargs(fun, local, protocol, kwargs)
        if strict:
            kwargs["first_step"] = 1.
        return kwargs
    candidate.drv.configure_solver_kwargs = solver
    model = candidate.drv.load_model()
    host = model.rt.rt.host
    native = host.append_substrates
    active = False
    def layout(cols, protocol):
        nonlocal active
        candidate.check_layout(cols, protocol)
        assert cols[497] == "translation_free_AA_uM"
        active = True
    def exchange(state, old, params, ref, bio, nuc, control):
        if active:
            assert params[8] == 3600. and control[0] == 1.
            params = params.copy()
            params[8] = 600.
        return native(state, old, params, ref, bio, nuc, control)
    candidate.drv.verify_solver_layout = layout
    normal = OUTPUT/"normal_codex"
    out = OUTPUT/f"strict-{first}-first1s_codex" if strict else normal
    out.mkdir(parents=True, exist_ok=True)
    parent = ORIGIN if first == START_H else case(normal, first-24)
    history, folders = [], []
    streak = 0
    signature = guard.sha(__file__)
    stop = "strict day" if strict else "42-day observation limit"
    with run_lock(out):
        tracker = Inputs(ROOT, out, expected)
        tracker.install()
        tracker.record(__file__)
        for start in range(first, first + (24 if strict else 42*24), 24):
            folder = case(out, start)
            parent_seal = guard.read(parent/"completed.json")
            guard.verify_entries(parent_seal["artifacts"], parent)
            anchor = guard.sha(parent/"checkpoint.json")
            cp = guard.read(parent/"checkpoint.json")
            assert cp["time_s"] == start*3600
            if (folder/"completed.json").is_file():
                seal = guard.read(folder/"completed.json")
                assert seal["source_sha256"] == signature
                assert guard.read(folder/"protocol.json")["parent_checkpoint_sha256"] == anchor
                guard.verify_entries(seal["artifacts"], folder)
                result = seal["result"]
            else:
                folder.mkdir(exist_ok=False)
                proto = dict(base_protocol, start_s=start*3600., end_s=(start+24)*3600.,
                             parent_checkpoint_sha256=anchor, parent_protocol_sha256=guard.sha(parent/"protocol.json"),
                             root_1112_sha256=SEED, focus_indices=sorted(focus),
                             continuation_source_sha256=signature, numerical_template_sha256=guard.sha(numerical_folder/"protocol.json"))
                for field in ("precision", "rtol", "atol", "numerics_fix", "max_step_s"):
                    proto[field] = profile[field]
                if strict:
                    proto["first_step_s"] = 1.
                write(folder/"protocol.json", proto)
                write(folder/"environment.json", env)
                print("START", start, start+24, out.name, flush=True)
                active = False
                with replace_function(host, "append_substrates", exchange):
                    candidate.drv.run_block(model, proto, folder, folder.name, cp, start*3600., (start+24)*3600., tracker)
                checks = native_checks(folder)
                assert checks["count"] == 577 and not checks["above_series_limit_in_native_units"] and checks["branched_validation"] == "pass"
                with np.load(sorted(parent.glob("final_rhs_*.npz"))[-1]) as prev, np.load(folder/"initial_rhs.npz") as cur:
                    assert np.array_equal(prev["state"], cur["state"])
                    error = float(np.max(abs(prev["rhs"]-cur["rhs"])))
                    assert error < 1e-12
                result, details = window(folder, registry)
                outside = failed(details["rows"])
                result.update(checks=checks, restart_rhs_error=error, focus_failed=sorted(focus & outside),
                              physical_failed=sorted(outside), new_physical=sorted(outside-focus))
                write(folder/"diagnostic_columns.json", details)
                guard.verify_entries(guard.read(folder/"completed_sources.json"))
                artifacts = {p.name:guard.sha(p) for p in folder.iterdir() if p.is_file() and p.name != "README.md"}
                write(folder/"completed.json", dict(artifacts=artifacts, result=result, source_sha256=signature))
            streak = streak+1 if not result["focus_failed"] and result["passing_capacity"] else 0
            folders.append(folder)
            rolling = pooled(folders[-3:], registry, focus, result["end_rhs_pct_day"]) if len(folders) >= 3 else None
            item = dict(end_h=start+24, seal=guard.sha(folder/"completed.json"), consecutive=streak,
                        focus_failed=result["focus_failed"], physical_failed=result["physical_failed"], rolling_72h=rolling)
            history.append(item)
            print("SEALED", start+24, "focus remaining",len(result["focus_failed"]),"physical remaining",
                  result["failed_physical"], "passing days",streak, flush=True)
            parent = folder
            if min(result["minimum"]) < .95:
                stop = "capacity below 0.95"
                break
            if streak >= 3 and rolling and rolling["passing_capacity"] and not rolling["focus_failed"]:
                stop = "three daily and pooled 72 h windows pass for original 18 and all capacities"
                break
        if not (out/"outcome.json").exists():
            write(out/"outcome.json", dict(seed_1112=SEED, source_sha256=signature, focus_indices=sorted(focus), history=history, stop=stop))


if __name__ == "__main__":
    main()
