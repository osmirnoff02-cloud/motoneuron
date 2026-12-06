"""Integrate same-seed, reaction-level AA perturbations in the 4727-state host."""
from argparse import ArgumentParser
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DIAGNOSIS = ROOT / "data/2026-12-03-rest-drift-diagnosis"
sys.path.insert(0, str(DIAGNOSIS))
from run_flux_audit import PARENT, block_at, guard, replace_function
from evaluate_replays import native_checks

OUTPUT = ROOT / "tmp/runtime-rest-aa-pairs_codex"
SEED_SHA = "04682dff19e48057ad03732a94e2e049f9ab37707c280ee2a00c0a05183838ba"
PARAMETERS = {
    "exchange": ("AA_delivery_capacity_uM_s", 0.1, 9),
    "return": ("AA_recovery_capacity_uM_s", 0.1, 20),
    "mito": ("proteolysis_aa_yield", 0.9, None),
}


@contextmanager
def edges(cm, edge, multiplier):
    """Change one declared coefficient in each full RHS call, after construction.

    The historical state, baseline, construction parameters and nominal fingerprint
    are kept. The protocol records the effective coefficient and code hash. Such a
    branch is diagnostic only and cannot be resumed with the nominal model alone.
    """
    if edge == "control":
        if multiplier != 1:
            raise ValueError("Unmodified control expected")
        yield
        return
    name, baseline, slot = PARAMETERS[edge]
    if not 0 < multiplier or (edge == "mito" and baseline * multiplier > 1):
        raise ValueError("Invalid kinetic coefficient")
    original = cm.finish
    def finish(z, old, off, ref, q, h0, share, nq, cq, mc, v, controls):
        if slot is not None:
            if v[slot] != baseline or v[21] != 0:
                raise ValueError("Unexpected encoded rate or fixed-input override")
            v = v.copy()
            v[slot] *= multiplier
        else:
            mp = mc["p"]
            pp, rr = mc["compiled_parameters"]
            if getattr(mp, name) != baseline or getattr(pp, name) != baseline:
                raise ValueError("Unexpected mitochondrial yield")
            value = {name: baseline * multiplier}
            mc = dict(mc, p=replace(mp, **value), compiled_parameters=(pp._replace(**value), rr))
        return original(z, old, off, ref, q, h0, share, nq, cq, mc, v, controls)
    with replace_function(cm, "finish", finish):
        yield


def run(args):
    import os
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    source_protocol = guard.sealed_protocol(PARENT)
    source_sha = guard.sha(PARENT / "protocol.json")
    marker, cp, initial = block_at(728, source_sha)
    if guard.sha(initial / "checkpoint.json") != SEED_SHA:
        raise ValueError("Unexpected seed")
    expected = guard.read(PARENT / marker["sources"])
    guard.verify_entries(expected)
    reference = PARENT if args.profile == "normal" else PARENT.parent / "hold-fornasiero-tight-c6"
    template = guard.sealed_protocol(reference)
    if template["biological"] != source_protocol["biological"]:
        raise ValueError("Reference profile biology differs")
    candidate = guard.load_candidate(template)
    candidate.drv.options = candidate.candidate_options
    candidate.drv.verify_config = candidate.candidate_verify
    candidate.drv.verify_solver_layout = candidate.check_layout
    candidate.drv.configure_solver_kwargs = candidate.configure_solver_kwargs
    from storage import Inputs, write
    import numpy as np
    import numba
    import scipy
    runtime = dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__)
    if numba.config.DISABLE_JIT or runtime != guard.read(PARENT / "environment.json"):
        raise ValueError("Numerical runtime differs")
    model = candidate.drv.load_model()
    cm = sys.modules["_stable_mito_integration21"]
    tracker = Inputs(ROOT, OUTPUT, expected)
    tracker.install()
    tracker.record(__file__)
    start = cp["time_s"]
    end = start + 24 * 3600
    for case in args.cases:
        edge, basis = case.split(":")
        bp = int(basis)
        if edge not in ("control", *PARAMETERS) or abs(bp) > 100 or (bp == 0) != (edge == "control"):
            raise ValueError("Use control:0 or symmetric probes up to 100 basis points")
        multiplier = 1 + bp / 10000.
        tag = f"{args.profile}-{edge}-{bp:+d}bp{args.suffix}_codex"
        work = OUTPUT / tag
        if (work / "completed.json").is_file():
            record = guard.read(work / "completed.json")
            if record["source_sha256"] != guard.sha(__file__):
                raise ValueError("Study source changed")
            guard.verify_entries(record["artifacts"], work)
            continue
        work.mkdir(exist_ok=False)
        label, baseline, _ = PARAMETERS.get(edge, ("none", 1., None))
        protocol = dict(template, phase="diagnostic", parent_checkpoint_sha256=SEED_SHA,
            parent_protocol_sha256=source_sha, from_run=str(PARENT),
            numerical_template_sha256=guard.sha(reference / "protocol.json"),
            start_s=start, end_s=end, duration_s=end-start, chunk_s=end-start,
            sample_s=300., intervention_source_sha256=guard.sha(__file__),
            intervention=dict(edge=edge, parameter=label, multiplier=multiplier,
                              baseline=baseline, effective=baseline*multiplier,
                              activation_s=start, end_s=end),
            scope="Post-restart dynamic perturbation of one complete native reaction; diagnostic only.")
        write(work / "protocol.json", protocol)
        write(work / "environment.json", runtime)
        print("START", tag, flush=True)
        with edges(cm, edge, multiplier):
            candidate.drv.run_block(model, protocol, work, tag, cp, start, end, tracker)
        ck = native_checks(work)
        with np.load(work / "trace.npz", allow_pickle=False) as tr:
            t, z = tr["time_s"], tr["state"]
            if not np.array_equal(z[0], cp["state"]) or len(t) != 289 or z.shape != (289, 4727):
                raise ValueError("Unexpected native trace")
        summary = guard.read(work / "summary.json")
        if summary["end_s"] != end:
            raise ValueError("Incomplete integration")
        artifacts = {p.name: guard.sha(p) for p in work.iterdir() if p.is_file() and p.name != "README.md"}
        write(work / "completed.json", dict(artifacts=artifacts, checks=ck,
              source_sha256=guard.sha(__file__), capacity_end=summary["capacity_end"]))
        print("COMPLETE", tag, summary["capacity_end"], ck, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=("normal","strict"), required=True)
    parser.add_argument("--cases", nargs="+", required=True)
    parser.add_argument("--suffix", choices=("", "-r2", "-r3"), default="")
    run(parser.parse_args())
