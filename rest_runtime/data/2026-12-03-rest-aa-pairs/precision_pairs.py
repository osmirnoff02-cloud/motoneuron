"""Compare normal and strict solver traces at every saved time and state."""
import argparse
from pathlib import Path

import numpy as np

from paired_ledger import guard, trace, write_new
from run_pairs import OUTPUT
from evaluate_replays import compare


def capacity_trace(folder, states, columns):
    config = guard.read(folder / "config.json")["shared_redox"]["mitochondria"]
    offset = config["offset"]
    mass = states[:, offset:offset + 21].reshape(len(states), 3, 7)
    for j, name in enumerate(("soma", "process", "terminal")):
        if list(columns[offset + 7*j:offset + 7*j + 2]) != [f"mito_{name}_H", f"mito_{name}_D"]:
            raise ValueError(f"Unexpected mitochondrial layout in {folder}")
    healthy, damaged = mass[:, :, 0], mass[:, :, 1]
    return (healthy * (1 - config["parameters"]["capacity_drag"] * damaged / (healthy + damaged))
            / np.asarray(config["reference"]["functional_ref"]))


def evaluate(root, case):
    folders = [root / f"{profile}-{case}_codex" for profile in ("normal", "strict")]
    markers = {}
    for folder in folders:
        marker = folder / "completed.json"
        guard.verify_entries(guard.read(marker)["artifacts"], folder)
        markers[folder.name] = guard.sha(marker)
    result = compare(*folders)
    tn, normal, names = trace(folders[0])
    ts, strict, _ = trace(folders[1])
    if not np.array_equal(tn, ts) or len(tn) != result["times"] or normal.shape != (len(tn), 4727):
        raise ValueError("Expected identical full native output grids and 4727 states")
    if names[497] != "translation_free_AA_uM":
        raise ValueError("Unexpected index for the somatic AA pool")
    cn, cs = (capacity_trace(f, s, names) for f, s in zip(folders, (normal, strict)))
    return dict(**result, n_states=normal.shape[1], max_abs_AA_soma_uM=float(abs(normal[:,497]-strict[:,497]).max()),
                max_abs_capacity_soma_process_terminal=abs(cn-cs).max(axis=0).tolist(), cases_sha256=markers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    leading = guard.read(args.summary)["leading_reaction"]
    cases = ["control-+0bp", f"{leading}--100bp", f"{leading}-+100bp"]
    results = {case:evaluate(OUTPUT, case) for case in cases}
    passed = all(r["passed"] for r in results.values())
    write_new(args.output, dict(author="codex", date="2026-12-03", source_sha256=guard.sha(__file__),
                                summary_sha256=guard.sha(args.summary), threshold=3e-5, passed=passed, results=results))
    if not passed:
        raise ValueError("Full-state solver comparison exceeded the declared threshold")
    print({key:val["max_scaled"] for key,val in results.items()})


if __name__ == "__main__":
    main()
