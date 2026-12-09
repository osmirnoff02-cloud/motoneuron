"""Compare native somatic AA exchange times from the identical 728 h checkpoint."""
import os
for thread_setting in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[thread_setting] = "1"

from argparse import ArgumentParser
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "data/2026-12-03-rest-aa-pairs"))
from run_pairs import PARENT, SEED_SHA, block_at, guard, native_checks, replace_function

RUNS = ROOT / "tmp/runtime-rest-soma-exchange_codex"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tau", type=int, choices=(600, 3600), required=True)
    parser.add_argument("--profile", choices=("normal", "strict"), default="normal")
    parser.add_argument("--output", type=Path, help="Fresh output directory")
    args = parser.parse_args()
    work = args.output or RUNS / f"{args.profile}-{args.tau}s_codex"
    template_dir = PARENT if args.profile == "normal" else PARENT.parent / "hold-fornasiero-tight-c6"
    template = guard.sealed_protocol(template_dir)
    base = guard.sealed_protocol(PARENT)
    source_hash = guard.sha(PARENT / "protocol.json")
    m, seed, folder = block_at(728, source_hash)
    assert m["artifacts"][m["checkpoint"]] == SEED_SHA and template["biological"] == base["biological"]
    hashes = guard.read(PARENT / m["sources"])
    guard.verify_entries(hashes)
    candidate = guard.load_candidate(template)
    from storage import Inputs, write
    import numpy as np
    import numba
    import scipy
    runtime = dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__)
    assert runtime == guard.read(PARENT / "environment.json") and not numba.config.DISABLE_JIT
    candidate.drv.options = candidate.candidate_options
    candidate.drv.verify_config = candidate.candidate_verify
    candidate.drv.configure_solver_kwargs = candidate.configure_solver_kwargs
    model = candidate.drv.load_model()
    host = model.rt.rt.host
    native = host.append_substrates
    active = False
    evaluations = 0

    def verify_layout(columns, protocol):
        nonlocal active
        candidate.check_layout(columns, protocol)
        assert columns[497] == "translation_free_AA_uM" and columns[501] == "AA_imported_uM"
        active = True

    def substrate(z, old, params, ref, bio, nuc, control):
        nonlocal evaluations
        if active:
            assert params[8] == 3600. and control[0] == 1.
            evaluations += 1
            if args.tau != 3600:
                params = params.copy()
                params[8] = args.tau
        return native(z, old, params, ref, bio, nuc, control)

    candidate.drv.verify_solver_layout = verify_layout
    start, end = 728*3600., 752*3600.
    protocol = dict(template, phase="diagnostic", start_s=start, end_s=end, chunk_s=end-start,
                    duration_s=end-start, sample_s=300., parent_checkpoint_sha256=SEED_SHA,
                    parent_protocol_sha256=source_hash, numerical_template_sha256=guard.sha(template_dir/"protocol.json"),
                    intervention_source_sha256=guard.sha(__file__), intervention=dict(
                        parameter="translation_substrates.AA_exchange_s", nominal=3600., effective=args.tau,
                        stage="native somatic append_substrates vector[8], after construction",
                        description="Both native import and export read the timescale. Other pathways retain their own parameters.",
                        proteolysis_aa_yield=0.9), scope="Diagnostic post-restart branch, nominal checkpoint alone does not encode intervention.")
    work.mkdir(parents=True, exist_ok=False)
    write(work/"protocol.json", protocol)
    write(work/"environment.json", runtime)
    tracker = Inputs(ROOT, work, hashes)
    tracker.install()
    tracker.record(__file__)
    tracker.record(sys.modules["run_pairs_codex"].__file__)
    print("START", args.tau, args.profile, flush=True)
    with replace_function(host, "append_substrates", substrate):
        candidate.drv.run_block(model, protocol, work, work.name, seed, start, end, tracker)
    assert evaluations > 1
    config = guard.read(work/"config.json")
    assert config["translation_substrates"]["AA_exchange_s"] == 3600.
    assert config["shared_redox"]["mitochondria"]["parameters"]["proteolysis_aa_yield"] == .9
    with np.load(work/"initial_rhs.npz") as initial, np.load(folder/"final_rhs_0001.npz") as saved:
        assert np.array_equal(initial["state"], saved["state"])
        observed = initial["rhs"] - saved["rhs"]
        expected = np.zeros_like(observed)
        expected[[497,501]] = (config["translation_substrates"]["AA0_uM"]-initial["state"][497])*(1/args.tau-1/3600.)
        assert np.max(abs(expected-observed)) < 1e-12
    with np.load(work/"trace.npz",allow_pickle=False) as trace:
        t,z = trace["time_s"],trace["state"]
        assert t[0] == start and t[-1] == end and np.all(np.diff(t)>0)
        assert np.isin(np.arange(start,end+1,300.),t).all() and z.shape == (len(t),4727)
        assert np.isfinite(z).all() and np.array_equal(z[0],seed["state"])
        assert np.array_equal(z[-1],guard.read(work/"checkpoint.json")["state"])
    checks = native_checks(work)
    assert checks["count"] == 577 and not checks["above_series_limit_in_native_units"] and checks["branched_validation"] == "pass"
    guard.verify_entries(guard.read(work/"completed_sources.json"))
    outputs = {p.name:guard.sha(p) for p in work.iterdir() if p.is_file() and p.name!="README.md"}
    write(work/"completed.json", dict(artifacts=outputs, checks=checks, source_sha256=guard.sha(__file__),
          seed_sha256=SEED_SHA, evaluations=evaluations, initial_rhs_error=np.max(abs(observed-expected)),
          initial_soma_import_delta=observed[501], rows=len(t)))
    print("COMPLETE",args.profile,args.tau,flush=True)


if __name__ == "__main__":
    main()
