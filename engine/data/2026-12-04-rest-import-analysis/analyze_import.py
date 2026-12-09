"""Compare 0.900/0.909 with live and prescribed somatic aggregate AA import."""
import argparse
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIOR = ROOT / "data/2026-12-03-rest-aa-pairs"
sys.path.insert(0, str(PRIOR))
from paired_ledger import END, START, SEED_SHA, guard, measure, native_checks, trace, write_new
from precision_pairs import capacity_trace

ARCHIVE = ROOT / "tmp/runtime-rest-aa-pairs_codex"
EXTRA_COLUMNS = {
    385: "small_rRNA_equivalents",
    386: "large_rRNA_equivalents",
    523: "replaced_external_AA_uM",
    532: "GCN2_activity_proxy",
}
AMINO_ACIDS = "boundary_import_net_of_recycling_credit"


def rates(folder, config, state, seconds, filename):
    with np.load(folder / filename, allow_pickle=False) as data:
        if data["time_s"].item() != seconds or not np.array_equal(data["state"], state):
            raise ValueError(f"State/RHS mismatch in {folder}")
        rhs = data["rhs"]
    mito = config["shared_redox"]["mitochondria"]
    offset = mito["offset"]
    h, d = state[offset:offset+21].reshape(3, 7)[:, :2].T
    dh, dd = rhs[offset:offset+21].reshape(3, 7)[:, :2].T
    ref = np.asarray(mito["reference"]["functional_ref"])
    drag = mito["parameters"]["capacity_drag"]
    capacity_rate = ((1-drag*(d/(h+d))**2)*dh - drag*(h/(h+d))**2*dd)/ref
    return dict(soma_AA_uM_day=float(rhs[497]*86400),
                capacity_pp_day=(capacity_rate*86400*100).tolist(),
                host_import_uM_s=float(rhs[501]), credit_uM_s=float(rhs[523]),
                GSH_boundary_AA_residues_uM_s=float(3*rhs[4501]))


def forcing_check(folder, times, states):
    with np.load(folder/"executed_rhs.npz", allow_pickle=False) as data:
        target = data["imposed_import_uM_s"]
        native = data["native_import_uM_s"]
        delta = data["correction_uM_s"]
        rhs = data["rhs"]
        if (not np.array_equal(times, data["time_s"]) or
                not np.array_equal(rhs[:,501], target) or not np.array_equal(delta, target-native)):
            raise ArithmeticError("Stored forcing does not match the solved aggregate import")
    profile = ROOT/"data/2026-12-04-rest-import-replay/control_import_profile.npz"
    protocol = guard.read(folder/"protocol.json")["intervention"]
    if guard.sha(profile) != protocol["profile_sha256"]:
        raise ValueError("Forcing profile hash differs")
    with np.load(profile, allow_pickle=False) as source:
        if not np.array_equal(times,source["time_s"]):
            raise ValueError("Reference time mismatch")
        rate_error = float(np.max(abs(target-source["net_import_uM_s"])))
        cumulative_error = float(np.max(abs(states[:,501]-states[0,501]-source["interpolated_integral_uM"])))
    return dict(max_imposed_rate_error_uM_s=rate_error, max_integral_error_uM=cumulative_error,
                largest_absolute_substituted_rate_uM_s=float(np.max(abs(delta))),
                samples={str(h):dict(native_501_uM_s=float(native[i]),imposed_501_uM_s=float(target[i]),
                                     free_AA_soma_rate_uM_day=float(rhs[i,497]*86400),
                                     GSH_boundary_AA_residues_uM_s=float(rhs[i,4501]*3))
                         for h in (0,1,6,24) for i in np.flatnonzero(times==START+3600*h)})


def load_case(folder):
    record = guard.read(folder / "completed.json")
    guard.verify_entries(record["artifacts"], folder)
    protocol = guard.read(folder / "protocol.json")
    if protocol["parent_checkpoint_sha256"] != SEED_SHA:
        raise ValueError(f"Wrong seed in {folder}")
    checks = native_checks(folder)
    if checks["count"] != 577 or checks["above_series_limit_in_native_units"] or checks["branched_validation"] != "pass":
        raise ValueError(f"Native balances failed in {folder}")
    t, x, cols = trace(folder)
    if t[0] != START or t[-1] != END or x.shape != (len(t), 4727) or not np.all(np.isfinite(x)):
        raise ValueError("Incomplete trajectory")
    config = guard.read(folder / "config.json")
    rows, error = measure(t, x, cols, config, x[0])
    if error > 1e-6 or set(rows) != {"0", "1", "6", "24"}:
        raise ValueError("Incomplete or unbalanced somatic budget")
    for i, name in EXTRA_COLUMNS.items():
        if cols[i] != name:
            raise ValueError(f"Wrong schema at {i}")
    volume = config["shared_redox"]["mitochondria"]["reference_volumes_um3"][0]
    if cols[4564] != "mito_soma_ledger_biogenesis_residues" or cols[4568] != "mito_soma_ledger_aa_return_residues":
        raise ValueError("Mitochondrial biogenesis or direct AA return index differs")
    for hour, row in rows.items():
        i = int(np.flatnonzero(t == START + 3600*int(hour)).item())
        row["slow_pools"] = {name:float(x[i,col]) for col,name in EXTRA_COLUMNS.items()}
        built, returned = (x[i,[4564,4568]]-x[0,[4564,4568]])/volume
        row["soma_mito_AA_equivalents_uM"] = dict(
            biogenesis_consumed=float(built), direct_proteolysis_return=float(returned),
            lysosomal_return_by_balance=float(row["terms_uM"]["mitochondrial_net"]+built-returned))
    caps = capacity_trace(folder, x, cols)
    info = dict(path=folder.relative_to(ROOT).as_posix(), seal_sha256=guard.sha(folder/"completed.json"),
                checks=checks, ledger_max_residual_uM=error, hours=rows,
                start_rhs=rates(folder,config,x[0],t[0],"initial_rhs.npz"),
                end_rhs=rates(folder,config,x[-1],t[-1],"final_rhs_0001.npz"))
    return info, t, x, cols, caps


def signed_difference(positive, negative):
    a, b = positive["hours"]["24"], negative["hours"]["24"]
    changes = {key:a["terms_uM"][key]-v for key,v in b["terms_uM"].items()}
    aa = a["AA_soma_uM"]-b["AA_soma_uM"]
    return dict(soma_AA_uM=aa, capacity_soma_pp=(a["capacity"][0]-b["capacity"][0])*100,
                capacity_rate_soma_pp_day=positive["end_rhs"]["capacity_pp_day"][0]-negative["end_rhs"]["capacity_pp_day"][0],
                terms_uM=changes, closure_uM=aa-sum(changes.values()))


def plot(path, t, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(3, 1, figsize=(9,7), sharex=True, constrained_layout=True)
    hours = (t-START)/3600
    for j, (ax, title) in enumerate(zip(axs, ("Импорт из среды, мкМ остатков", "Свободные AA сомы, мкМ", "Мощность сомы, п. п."))):
        for name, label, color in (("live","Импорт реагирует на пул","#29758a"),
                                   ("replay","Импорт по записи контроля","#925324")):
            ax.plot(hours,curves[name][:,j],label=label,color=color,linewidth=2)
        ax.axhline(0,color="0.65",lw=0.6)
        ax.set_ylabel(title)
        ax.ticklabel_format(axis="y",style="plain",useOffset=False)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=0.2)
    axs[0].legend(loc="best")
    axs[-1].set(xlabel="Часы после контрольной точки 728 ч",xticks=[0,1,6,12,18,24],xlim=(0,24))
    fig.suptitle("Эффект изменения выхода аминокислот после протеолиза с 0,900 до 0,909")
    fig.savefig(path,dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay-900", type=Path,required=True)
    p.add_argument("--replay-909", type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--figure",type=Path,required=True)
    args = p.parse_args()
    if args.output.exists() or args.figure.exists():
        raise FileExistsError("Use unused diagnostic output paths")
    paths = {"live900":ARCHIVE/"normal-control-+0bp_codex", "live909":ARCHIVE/"normal-mito-+100bp_codex",
             "replay900":args.replay_900.resolve(), "replay909":args.replay_909.resolve()}
    cases, selected = {}, {}
    import_error = {}
    for name, path in paths.items():
        protocol = guard.read(path/"protocol.json")
        setup = {k:protocol[k] for k in ("biological","rtol","atol","max_step_s","sample_s","parent_checkpoint_sha256")}
        if name == "live900":
            reference_setup = setup
        if setup != reference_setup:
            raise ValueError(f"Solver, native background or initial state differs in {name}")
        intervention = protocol["intervention"]
        if name.startswith("replay"):
            if (intervention["yield_fraction"] != int(name[-3:])/1000
                    or intervention["fixed_rate_state_index"] != 501 or intervention["matched_free_AA_state_index"] != 497):
                raise ValueError(f"Incorrect replay in {name}")
        elif (intervention["edge"],intervention["multiplier"]) != (("control",1.) if name=="live900" else ("mito",1.01)):
            raise ValueError(f"Incorrect natural comparison in {name}")
        cases[name], t, x, cols, caps = load_case(path)
        if name.startswith("replay"):
            cases[name]["forcing_observations"] = forcing_check(path,t,x)
        if name == "live900":
            reference_times, reference_x, reference_cols = t, x, cols
        if (not np.array_equal(reference_times,t) or not np.array_equal(reference_cols,cols)
                or not np.array_equal(reference_x[0],x[0])):
            raise ValueError(f"Different time grid, initial state or schema in {path}")
        if name == "replay900":
            control_discrepancy = float((abs(x-reference_x)/(1+np.minimum(abs(x),abs(reference_x)))).max())
        cumulative = x[:,501]-x[0,501]
        selected[name] = np.column_stack((cumulative,x[:,497],100*caps[:,0]))
        if name.startswith("replay"):
            import_error[name] = float(abs(cumulative-selected["live900"][:,0]).max())
    if control_discrepancy > 3e-5:
        raise ValueError(f"Import replay with baseline yield did not reproduce the control: {control_discrepancy}")
    diff = {}
    curves = {}
    for name in ("live","replay"):
        diff[name] = signed_difference(cases[name+"909"],cases[name+"900"])
        curves[name] = selected[name+"909"]-selected[name+"900"]
    diff["replay909_minus_live909"] = signed_difference(cases["replay909"],cases["live909"])
    observed = diff["replay"]["soma_AA_uM"]-diff["live"]["soma_AA_uM"]
    by_term = {k:v-diff["live"]["terms_uM"][k] for k,v in diff["replay"]["terms_uM"].items()}
    if abs(sum(by_term.values())-observed)>1e-6:
        raise ArithmeticError("Import × yield difference-in-differences does not close")
    interaction = dict(soma_AA_uM=observed, terms_uM=by_term,
        restored_aggregate_import_uM=by_term[AMINO_ACIDS],
        all_other_terms_uM=sum(v for k,v in by_term.items() if k!=AMINO_ACIDS),
        soma_capacity_pp=diff["replay"]["capacity_soma_pp"]-diff["live"]["capacity_soma_pp"],
        soma_capacity_rate_pp_day=diff["replay"]["capacity_rate_soma_pp_day"]-diff["live"]["capacity_rate_soma_pp_day"])
    plot(args.figure, reference_times, curves)
    write_new(args.output,dict(date="2026-12-04",author="Codex",source_sha256=guard.sha(__file__),
              seed_sha256=SEED_SHA,common_times=len(reference_times),figure_sha256=guard.sha(args.figure),
              max_scaled_replay_control_difference=control_discrepancy,
              max_absolute_cumulative_501_difference_vs_live_control_uM=import_error,
              runs=cases, comparisons=diff, difference_in_differences_24h=interaction))
    print("Control replay error",control_discrepancy,"Interaction",interaction)


if __name__ == "__main__":
    main()
