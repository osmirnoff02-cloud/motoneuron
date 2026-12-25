"""Run a fresh, short MN01.3 BR17 scenario or inspect the published long-run decisions."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
ENGINE = ROOT / "mn013"
RESULTS = ROOT / "results/mn013"


def report():
    data = json.loads((RESULTS / "checks.json").read_bytes())
    print(data["model"], data["source_build"])
    print("Rest (h)   Profile            -5% (3/7/28 d)    +5% (3/7/28 d)")
    for name, entry in data["profiles"].items():
        signs = []
        for arm in ("minus", "plus"):
            values = entry["branches"][arm]["direct_return_by_day"]
            signs.append(" / ".join("yes" if values[d] else "no" for d in ("3", "7", "28")))
        print(f"{entry['rest_hours']:>5}      {name:<18} {signs[0]:<17} {signs[1]}")
    print("Direct return at sampled horizons, from archived decisions. No simulation performed.")


def simulate(args):
    out = args.output.resolve()
    if out.is_relative_to(ROOT) and not out.is_relative_to(ROOT / "outputs"):
        raise ValueError("Choose a new directory under outputs/ or outside the repository")
    out.mkdir(parents=True, exist_ok=False)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["NUMBA_OPT"] = "0"
    os.environ["NUMBA_CACHE_DIR"] = str(out / "cache")
    sys.path[:0] = [str(ENGINE), str(ENGINE / "data/neuron-model")]
    import numpy as np
    import calibration_host as ch
    import research_model as model
    from model_contracts import load_module

    ref = json.loads((RESULTS / "start.json").read_bytes())
    params = {"kv7_g_nS": ref["kv7_g_nS"], "current_pA": args.current_pa}
    if args.background == "ecl81":
        params["override.chloride_rest_ecl_mV"] = -81.
    duration = args.milliseconds / 1000.
    print("Building MN01.3. The first compilation can take several minutes.", flush=True)
    host = load_module(ch.HOST, "_autocal_host_20261211")
    segments, options, overrides = ch.inputs(host, 0., duration, params, {})
    r = model.run_integrated_neuron(
        segments, **options, **ref["solver"], checkpoint=None,
        model_profile="extended", profile_overrides=overrides)
    audit = ch.audit(r, None, 0., duration, model.REVISION)
    state = r["state"]
    links = r["research_links_observation"]
    record = dict(source_build=ref["source_build"], duration_s=duration, inputs=params,
                  solver=ref["solver"], audit=audit, checks=r["checks"],
                  columns=list(r["columns"]), link_columns=list(links["columns"]),
                  reference_comparison=None)
    if args.background == "native" and not args.current_pa and duration == ref["time_s"]:
        expected = np.asarray(ref["values"], dtype="<f8")
        if hashlib.sha256(expected.tobytes()).hexdigest() != ref["sha256_float64_le"]:
            raise ValueError("Reference integrity failure")
        if state[-1].shape != expected.shape:
            raise ValueError("Reference layout mismatch")
        err = float(np.max(abs(state[-1] - expected) / (1 + abs(expected))))
        record["reference_comparison"] = dict(max_scaled_error=err, identical=bool(np.array_equal(state[-1], expected)))
        if not err <= 3e-5:
            raise ValueError(f"Start regression failed: {err}")
    np.savez_compressed(out / "trace.npz", time_s=r["time_s"], state=state, links=links["state"])
    ch.save(out / "summary.json", record)
    print(json.dumps({"audit": audit, "comparison": record["reference_comparison"],
                      "link_columns": len(links["columns"]), "output": str(out)}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="command", required=True)
    actions.add_parser("report", help="Print the archived decisions without running the solver")
    p = actions.add_parser("run", help="Fresh start in a separate process. No resting checkpoint.")
    p.add_argument("--background", choices=("native", "ecl81"), default="native")
    p.add_argument("--current-pa", type=float, choices=(0., 20.), default=0.)
    p.add_argument("--milliseconds", type=int, choices=(10, 20, 100, 500), default=10)
    p.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.command == "report":
        report()
    else:
        simulate(args)


if __name__ == "__main__":
    main()
