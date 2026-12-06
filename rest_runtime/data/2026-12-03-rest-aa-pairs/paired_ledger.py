"""Independently close the integrated somatic AA ledger at every saved sample."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "data/2026-12-03-rest-drift-diagnosis"))
from evaluate_replays import native_checks, trace
from run_flux_audit import PARENT, block_at, guard

START = 728 * 3600
END = 752 * 3600
SEED_SHA = "04682dff19e48057ad03732a94e2e049f9ab37707c280ee2a00c0a05183838ba"
COUNTERS = {
    "boundary_import_net_of_recycling_credit": (501, "AA_imported_uM", 1),
    "boundary_export": (502, "AA_exported_uM", -1),
    "orphan_recovery": (503, "AA_orphan_recovered_uM", 1),
    "charging_tRNA": (504, "tRNA_charged_uM", -1),
    "mature_material_return_including_lysosomal_correction": (521, "mature_AA_returned_uM", 1),
    "process_import_from_soma": (599, "local_translation_AA_from_soma_uM", -1),
    "process_export_to_soma": (600, "local_translation_AA_to_soma_uM", 1),
    "GSH_precursor_boundary": (4501, "shared_supply_soma_AA_each_external_net", 3),
    "GSH_substrate_recovery": (4506, "shared_supply_AA_triplets_returned_soma", 3),
    "GSH_synthesis": (4494, "shared_supply_soma_GSH_synthesized", -3),
    "mitochondrial_net": (4600, "mito_host_AA_net_soma_uM", 1),
}


def write_new(path, contents):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(contents, handle, indent=1, allow_nan=False)
        handle.write("\n")


def ledger(state, names, config):
    vol = config["shared_redox"]["mitochondria"]["reference_volumes_um3"]
    ratio = vol[1] / vol[0]
    terms = {}
    for key, (idx, name, coef) in COUNTERS.items():
        if names[idx] != name or list(names).count(name) != 1:
            raise ValueError(f"Missing or ambiguous indexed counter {idx}: {name}")
        if idx in (599, 600):
            coef *= ratio
        terms[key] = state[..., idx] * coef
    return terms


def measure(times, states, names, config, initial):
    if not np.isfinite(states).all() or times[0] < START or times[-1] > END:
        raise ValueError("Invalid time range or non-finite state")
    if names[497] != "translation_free_AA_uM" or len(names) != 4727:
        raise ValueError("Wrong state schema")
    delta = states - initial
    terms = ledger(delta, names, config)
    remainder = delta[:, 497] - sum(terms.values())
    mito = config["shared_redox"]["mitochondria"]
    i = list(names).index("mito_soma_H")
    m = states[:, i:i+21].reshape(-1, 3, 7)
    h, d = m[:, :, 0], m[:, :, 1]
    cap = h * (1 - mito["parameters"]["capacity_drag"] * d / (h + d)) / np.array(mito["reference"]["functional_ref"])
    rows = {}
    for hours in (0, 1, 6, 24):
        found = np.flatnonzero(times == START + hours * 3600)
        if not len(found):
            continue
        j = found[-1]
        rows[str(hours)] = dict(AA_soma_uM=float(states[j, 497]), amount_change_uM=float(delta[j, 497]),
            terms_uM={k:float(v[j]) for k,v in terms.items()}, residual_uM=float(remainder[j]),
            capacity=cap[j].tolist(), ATP_ADP_soma_uM=states[j, [120,121]].tolist(),
            GTP_soma_uM=float(states[j,499]), shared_GSH_uM=float(states[j,4442]),
            GSH_supply_pools_reference_uM=states[j,4491:4494].tolist(),
            mito_returned_lost_built_zmol=delta[j,4607:4610].tolist())
    return rows, float(abs(remainder).max())


def inspect_archive():
    ph = guard.sha(PARENT / "protocol.json")
    _, seed, seed_folder = block_at(728, ph)
    if guard.sha(seed_folder / "checkpoint.json") != SEED_SHA:
        raise ValueError("Seed hash mismatch")
    initial = np.array(seed["state"])
    records = {}
    maximum = 0
    proof = []
    previous_hash = SEED_SHA
    for hour in range(729, 753):
        marker, cp, folder = block_at(hour, ph)
        if marker["input_checkpoint_sha256"] != previous_hash:
            raise ValueError("Broken input chain")
        times, states, names = trace(folder)
        if not np.array_equal(states[-1], cp["state"]):
            raise ValueError("Invalid archived endpoint")
        cfg = guard.read(folder / "config.json")
        check = native_checks(folder)
        partial, error = measure(times, states, names, cfg, initial)
        if check["count"] != 577 or check["above_series_limit_in_native_units"]:
            raise ValueError(f"Archive checks failed at {hour}")
        records.update(partial)
        maximum = max(error, maximum)
        previous_hash = marker["artifacts"][marker["checkpoint"]]
        proof.append(dict(end_hour=hour,checkpoint_sha256=previous_hash,samples=len(times)))
    if len(records) != 4:
        raise ValueError("Missing observations")
    return dict(protocol_sha256=ph, seed_sha256=SEED_SHA, records=records,
                max_residual_uM=maximum, blocks=proof), initial


def inspect_run(folder, initial):
    marker = guard.read(folder / "completed.json")
    guard.verify_entries(marker["artifacts"],folder)
    proto = guard.read(folder / "protocol.json")
    if proto["parent_checkpoint_sha256"] != SEED_SHA or (proto["start_s"], proto["end_s"]) != (START,END):
        raise ValueError("Invalid diagnostic seed/interval")
    times, states, names = trace(folder)
    if not np.array_equal(states[0], initial):
        raise ValueError("Initial state mismatch")
    records, maximum = measure(times, states, names, guard.read(folder / "config.json"), initial)
    if len(records) != 4:
        raise ValueError("Missing exact observation time")
    if not np.allclose(records["24"]["capacity"],marker["capacity_end"],rtol=0,atol=3e-15):
        raise ValueError("Native capacity mismatch")
    return dict(protocol_sha256=guard.sha(folder/"protocol.json"),
                marker_sha256=guard.sha(folder/"completed.json"),checks=native_checks(folder),
                intervention=proto["intervention"],max_residual_uM=maximum,records=records,samples=len(times))


def compare_archive(control):
    times, states, names = trace(control)
    ph = guard.sha(PARENT / "protocol.json")
    maximum = 0
    count = 0
    for hour in range(729, 753):
        _, _, folder = block_at(hour,ph)
        t, z, cols = trace(folder)
        if not np.array_equal(cols,names):
            raise ValueError("Wrong archive schema")
        common, a, b = np.intersect1d(t, times, return_indices=True)
        if len(common) < 2 or common[0] != t[0] or common[-1] != t[-1]:
            raise ValueError("Archive and new trajectory do not share hourly boundaries")
        err = abs(z[a]-states[b])/(1+np.minimum(abs(z[a]),abs(states[b])))
        maximum = max(maximum,float(err.max()))
        count += len(common) - int(hour > 729)
    return dict(unique_common_times=count,max_scaled_all_states=maximum,threshold=3e-5,passed=maximum<=3e-5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--runs",nargs="*",type=Path,default=[])
    args = parser.parse_args()
    archive, initial = inspect_archive()
    results = {folder.name: inspect_run(folder,initial) for folder in args.runs}
    controls = {folder.name: compare_archive(folder) for folder in args.runs
                if results[folder.name]["intervention"]["edge"]=="control"}
    write_new(args.output,dict(author="codex",date="2026-12-03",units="signed micromolar AA residues per soma volume, integrated from 728 h",source_sha256=guard.sha(__file__),
        archive=archive,results=results,control_vs_archive=controls))
    print(f"Archive: {len(archive['blocks'])} blocks, max ledger residual {archive['max_residual_uM']:.3g} uM. New cases: {len(results)}")


if __name__=="__main__":
    main()
