"""Four-arm early response experiment in motoneuron 0.8.0. Codex, 2026-11-30."""
import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numba
import numpy as np
import scipy
from threadpoolctl import threadpool_limits


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False,
                               default=lambda v: v.tolist()), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("arm", choices=["rest", "load", "block", "load_block"], nargs="+")
    parser.add_argument("--tight", action="store_true")
    parser.add_argument("--forbid-root", type=Path, action="append", default=[], help=argparse.SUPPRESS)
    args = parser.parse_args()
    root = args.release.resolve()
    args.output = args.output.resolve()
    if args.output.is_relative_to(root) and not args.output.is_relative_to(root / "outputs"):
        parser.error("Inside the repository, output must be below outputs/")
    os.environ.setdefault("NUMBA_CACHE_DIR", str(args.output.parent / "numba-cache"))
    os.environ.setdefault("MPLCONFIGDIR", str(args.output.parent / "matplotlib-cache"))
    busy = False
    def audit(event, values):
        nonlocal busy
        if event != "open" or busy or not isinstance(values[0], str): return
        busy = True
        try:
            path = Path(values[0]).resolve()
            if any(path.is_relative_to(p.resolve()) for p in args.forbid_root):
                raise RuntimeError("Forbidden working-copy access: " + str(path))
        finally: busy = False
    sys.addaudithook(audit)
    assert not numba.config.DISABLE_JIT
    manifest = root / "provenance/six_topic_runtime.json"
    if digest(manifest) != "f8673d99f688277d6e48cf33fcfb468214d85bcb1e4d0d6fd9ac06e6d5aec4ad":
        raise RuntimeError("This experiment requires the signed Motoneuron 0.8.0 runtime")
    for entry in json.loads(manifest.read_bytes())["files"]:
        assert digest(root / entry["public"]) == entry["public_sha256"], entry["public"]
    sys.path.insert(0, str(root))
    from motoneuron import interface
    from scipy.integrate import BDF
    original_step = BDF.step
    last_report = time.monotonic()
    def progress(solver):
        nonlocal last_report
        result = original_step(solver)
        if time.monotonic() - last_report >= 30:
            print("BDF model_s", solver.t, "nfev", solver.nfev, flush=True)
            last_report = time.monotonic()
        return result
    BDF.step = progress
    thread_limit = threadpool_limits(1)
    for arm in args.arm:
        label = arm + ("_tight" if args.tight else "")
        dest = args.output / label
        dest.mkdir(parents=True, exist_ok=False)
        start = time.monotonic()
        opening = 0.001 if arm in ("load", "load_block") else 0.
        block = float(arm in ("block", "load_block"))
        sg = interface.rt.rt.r.schedule([(0, 60, opening, 1, block), (60, 120, 0, 1, 0)])
        case = "legacy-C1-G1"
        settings = dict(output_step_s=1., max_step_s=.25 if args.tight else .5,
                        rtol=3e-9 if args.tight else 1e-8, atol=1e-11 if args.tight else 1e-10,
                        solver_method="BDF", solver_sparse_jacobian=True,
                        center_solver_coordinates=True, retain_dense_solver_output=False)
        save(dest / "protocol.json", dict(arm=arm, case=case, segments=sg, solver=settings,
             source_sha256=digest(manifest), runner_sha256=digest(Path(__file__)),
             python=sys.version, platform=platform.platform(), numpy=np.__version__,
             scipy=scipy.__version__, numba=numba.__version__, numba_disable_jit=numba.config.DISABLE_JIT))
        print(label, "started", flush=True)
        r = interface.api.run_integrated_neuron(sg, **interface.options(sg, case), **settings)
        t = r["time_s"]
        z = r["state"]
        save(dest / "checks.json", r["checks"])
        save(dest / "checkpoint.json", r["checkpoint"])
        assert t[0] == 0 and t[-1] == 120 and z.shape[1] == 4727 and np.isfinite(z).all()
        np.savez_compressed(dest / "states.npz", t=t, z=z, columns=np.asarray(r["columns"]))
        n = r["nuclear_transport_observation"]
        pools = dict(zip(n["species"], n["pools_cyt_equivalent_uM"].T))
        counters = dict(zip(n["counter_names"], n["counters"].T))
        states = dict(zip(r["columns"], z.T))
        inward = counters["carrier_TDP_in"] + counters["passive_TDP_in"]
        outward = counters["carrier_TDP_out"] + counters["passive_TDP_out"]
        # Keep post-switch observations at duplicate boundaries, with continuous amounts.
        keep = np.r_[np.diff(t) > 0, True]
        obs = dict(time_s=t, calcium_uM=r["calcium_uM"], active_calpain_relative=r["activity"],
                   primary_cleavage=states["primary_cleavage_cumulative"],
                   nuclear_uM_equiv=pools["TDP_n"]+pools["TDP_KPNA_KPNB1_n"],
                   cytoplasmic_uM_equiv=pools["TDP_c"]+pools["TDP_KPNA_KPNB1_c"],
                   import_uM_equiv=inward-inward[0], export_uM_equiv=outward-outward[0],
                   net_export_uM_equiv=(outward-outward[0])-(inward-inward[0]),
                   aggregate_intact=sum(states["aggregate_"+speed+"_"+form]
                                        for speed in ("fast","slow") for form in ("U","P")),
                   aggregate_fragments=sum(states["aggregate_"+speed+"_"+form]
                                           for speed in ("fast","slow") for form in ("large_N","small_N")),
                   aggregate_total=r["aggregate_total"])
        np.savetxt(dest/"observations.csv", np.column_stack(list(obs.values()))[keep],
                   delimiter=",", header=",".join(obs), comments="", fmt="%.17g")
        save(dest/"completion.json", dict(elapsed_s=time.monotonic()-start, nfev=r["nfev"],
             start_digest=hashlib.sha256(z[0].tobytes()).hexdigest(), time_s=t[-1], n_states=z.shape[1]))
        from numba.core.registry import CPUDispatcher
        signatures = {}
        for module in tuple(sys.modules.values()):
            path = getattr(module, "__file__", None)
            if path and str(root / "runtime").lower() in str(path).lower():
                for value in tuple(vars(module).values()):
                    if isinstance(value, CPUDispatcher) and value.nopython_signatures:
                        signatures[str(value.py_func.__module__)+"."+value.py_func.__name__] = list(map(str,value.nopython_signatures))
        assert len(signatures) >= 150
        save(dest / "jit.json", dict(disabled=False, nopython=signatures))
        print(label, "completed", time.monotonic()-start, flush=True)


if __name__ == "__main__":
    main()
