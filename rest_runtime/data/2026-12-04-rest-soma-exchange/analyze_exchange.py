"""Summarize the paired 24-hour experiment and independent numerical comparisons."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/"data/2026-12-04-rest-import-analysis"))
from analyze_import import rates
from paired_ledger import START, END, SEED_SHA, measure, guard, trace, write_new
from plateau_pairs import REGISTRY, verify_sources, assess, summarize
from precision_pairs import capacity_trace
from evaluate_replays import compare, native_checks

RUNS = ROOT/"tmp/runtime-rest-soma-exchange_codex"
ARCHIVE = ROOT/"tmp/runtime-rest-aa-pairs_codex"


def case(folder, registry):
    seal = guard.read(folder/"completed.json")
    guard.verify_entries(seal["artifacts"],folder)
    config = guard.read(folder/"config.json")
    protocol = guard.read(folder/"protocol.json")
    assert protocol["parent_checkpoint_sha256"] == SEED_SHA
    checks = native_checks(folder)
    assert checks["count"] == 577 and not checks["above_series_limit_in_native_units"] and checks["branched_validation"] == "pass"
    verify_sources(registry,guard.read(folder/"completed_sources.json"))
    times, states, names = trace(folder)
    sampled, error = measure(times,states,names,config,states[0])
    assert error < 1e-6
    cap = capacity_trace(folder,states,names)
    assert np.allclose(cap[-1],guard.read(folder/"summary.json")["capacity_end"],rtol=0.,atol=1e-14)
    regular = np.isin(times,np.arange(START,END+1,300.))
    tr = times[regular]
    cr = cap[regular]
    assert len(cr) == 289
    initial = rates(folder,config,states[0],times[0],"initial_rhs.npz")
    final = rates(folder,config,states[-1],times[-1],"final_rhs_0001.npz")
    base = np.asarray(guard.read(folder/"schema.json")["baseline"])
    half = config["shared_redox"]["mitochondria"]["host_parameters"]["mito_AA_half_uM"]
    ref_aa = base[497]/20
    ref_ribosomes = min(base[330:332])
    points = {}
    for hours in (0,1,3,6,12,18,24):
        i, = np.flatnonzero(times == START+hours*3600)
        aa = states[i,497]/20
        points[hours] = dict(capacity=cap[i].tolist(),soma_AA_uM=float(states[i,497]),
            soma_AA_gate=min(1.,aa/(half+aa)*(half+ref_aa)/ref_aa),
            soma_ribosome_gate=min(1.,min(states[i,330:332])/ref_ribosomes))
    index_min = np.argmin(cr,axis=0)
    native_min = np.argmin(cap,axis=0)
    assessment=assess(tr,states[regular],names.tolist(),registry,START,END)
    atol, counts = np.unique(protocol["atol"], return_counts=True)
    return dict(protocol_sha256=guard.sha(folder/"protocol.json"),
                seal_sha256=guard.sha(folder/"completed.json"), path=folder.relative_to(ROOT).as_posix(),
                numerical_profile=dict(rtol=protocol["rtol"],atol_counts={str(a):int(n) for a,n in zip(atol,counts)},
                                       max_step_s=protocol["max_step_s"]),
                native_checks=checks, window_h=[728,752], samples=len(times),regular_samples=len(tr),
                points=points, start_rates=initial, end_rates=final,
                net_change_pp=(100*(cr[-1]-cr[0])).tolist(),
                late_mean_rate_pp_day=((cr[-1]-cr[-73])*400).tolist(),
                late_6h_five_min_changes_positive=(np.diff(cr[-73:],axis=0)>0).sum(axis=0).tolist(),
                min_capacity_regular=cr[index_min,np.arange(3)].tolist(),
                min_capacity_regular_h=((tr[index_min]-START)/3600).tolist(),
                min_capacity_native=cap[native_min,np.arange(3)].tolist(),
                minutes_to_lowest_native_sample=((times[native_min]-START)/60).tolist(),
                decreases_after_native_min=[int(np.sum(np.diff(cap[j:,k]) < 0)) for k,j in enumerate(native_min)],
                start_to_min_pp=(100*(cr[index_min,np.arange(3)]-cr[0])).tolist(),
                shifts_after_min_5min=[int(np.count_nonzero(np.diff(cr[j:,k])<0)) for k,j in enumerate(index_min)],
                physical_plateau=summarize(assessment),criteria=assessment["criteria"],
                max_AA_budget_error_uM=error,biochemistry=sampled)


def precision(a,b):
    diff = compare(a,b)
    ta,za,ca=trace(a)
    tb,zb,cb=trace(b)
    assert np.array_equal(ta,tb) and np.array_equal(ca,cb)
    diff["max_abs_capacity"] = np.max(abs(capacity_trace(a,za,ca)-capacity_trace(b,zb,cb)),axis=0).tolist()
    diff["max_abs_soma_AA_uM"] = float(np.max(abs(za[:,497]-zb[:,497])))
    return diff


def continuation(folders):
    out=RUNS/"followup-600s_codex"
    path=out/"followup_results.json"
    history=guard.read(path)
    prev=folders["600_normal"]
    assert history["root_seed_sha256"]==SEED_SHA and history["parent_seal_sha256"]==guard.sha(prev/"completed.json")
    assert history["source_sha256"]==guard.sha(HERE/"continue_exchange.py")
    tails={"600_normal":[],"3600_normal":[]}
    for block in history["blocks"]:
        work=out/f"hours-{block['start_h']}-{block['end_h']}_codex"
        assert guard.sha(work/"completed.json")==block["seal_sha256"]
        seal=guard.read(work/"completed.json")
        guard.verify_entries(seal["artifacts"],work)
        assert guard.read(work/"protocol.json")["parent_checkpoint_sha256"]==guard.sha(prev/"checkpoint.json")
        t,z,cols=trace(work)
        cap=capacity_trace(work,z,cols)
        assert np.array_equal(z[0],guard.read(prev/"checkpoint.json")["state"])
        assert np.allclose(cap[-1],block["capacity_end"],rtol=0,atol=2e-15)
        tails["600_normal"].append((t[1:],cap[1:,0],z[1:,497]))
        prev=work
    previous=END
    border_file=ROOT/"data/2026-12-03-rest-drift-diagnosis/capacity_border.json"
    border=guard.read(border_file)
    archived=ROOT/"tmp/runtime-rest-drift-replay_codex/from752-normal"
    prior_hash=border["original_checkpoint_sha256"]
    for item in border["hourly"]:
        marker=guard.read(archived/f"commit_{item['index']:05d}.json")
        cp=archived/marker["checkpoint"]
        assert marker["start_s"]==previous and marker["input_checkpoint_sha256"]==prior_hash
        prior_hash=guard.sha(cp)
        assert prior_hash==item["checkpoint_sha256"]==marker["artifacts"][marker["checkpoint"]]
        state=guard.read(cp)
        assert state["time_s"]==item["end_h"]*3600==marker["end_s"]
        previous=state["time_s"]
        tails["3600_normal"].append(([previous],[item["end"][0]],[state["state"][497]]))
    summary=dict(**history, outcome_sha256=guard.sha(path),baseline_archive_sha256=guard.sha(border_file),
                 baseline_terminal_model_h=previous/3600,baseline_strict_hit=border["comparisons"]["c6-15"]["hits"][0],
                 baseline_archive_terminal_capacity=border["hourly"][-1]["end"])
    return summary,tails


def plot_pair(folders,tails):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(8.2, 5.6), layout="constrained")
    for key, label, color in (("3600_normal","3600 с","#983b23"), ("600_normal","600 с","#166267")):
        t, z, cols = trace(folders[key])
        times, capacities, amino_acids = zip(*tails[key])
        hours = (np.concatenate((t,*times)) - START) / 3600
        axes[0].plot(hours, np.concatenate((capacity_trace(folders[key],z,cols)[:,0],*capacities)), label=label, color=color, lw=2)
        axes[1].plot(hours, np.concatenate((z[:,497],*amino_acids)), color=color, lw=2)
    axes[0].axhline(.95, color="0.45", ls="--", lw=1, label="Порог 0,95")
    axes[0].legend(frameon=False, ncol=3)
    axes[0].ticklabel_format(useOffset=False)
    axes[0].set_ylabel("Мощность сомы, доля опоры")
    axes[1].set_ylabel("Свободные аминокислоты\nсомы, мкМ")
    axes[1].set_xlabel("Часы после точки 728 ч")
    axes[1].set_xlim(0,72)
    axes[1].set_xticks(range(0,73,12))
    for axis in axes:
        axis.grid(alpha=.2)
    fig.savefig(HERE/"exchange_response.png", dpi=160)
    plt.close(fig)


def main():
    registry=guard.read(REGISTRY)
    audit=ROOT/"data/2026-12-04-rest-drift-model-audit"
    revision=audit/"rp_events_nuclear_r3.json"
    r3=guard.read(revision)
    independent=guard.read(audit/"review_native.json")
    assert len(r3["block_end_limits"])==independent["native_hourly_endpoints"]
    for window,expected in independent["windows_percent"].items():
        row=r3["windows"][window+"_h"]
        for i,(sub,field) in enumerate((("40S","small_rRNA_x_kit40_change"),("60S","large_rRNA_x_5S_x_kit60_change"))):
            assert abs(100*row[sub+"_actual_assembly_rate_change"]-expected["assembly"][i]) < 1e-10
            assert abs(100*row[field]-expected["kernel_nuclear"][i]) < 1e-10
    folders={"3600_normal":RUNS/"normal-3600s_codex","600_normal":RUNS/"normal-600s_codex",
             "600_strict":RUNS/"strict-600s_codex","3600_strict_archive":ARCHIVE/"strict-control-+0bp_codex"}
    cases={k:case(folder,registry) for k,folder in folders.items()}
    archive=ARCHIVE/"normal-control-+0bp_codex"
    guard.verify_entries(guard.read(archive/"completed.json")["artifacts"],archive)
    comparisons=dict(control_repeat=precision(folders["3600_normal"],archive),
                     accuracy_3600=precision(folders["3600_normal"],folders["3600_strict_archive"]),
                     accuracy_600=precision(folders["600_normal"],folders["600_strict"]))
    result=dict(source_sha256=guard.sha(__file__),run_source_sha256=guard.sha(HERE/"run_exchange.py"),
                seed_sha256=SEED_SHA, order=["soma","process","terminal"],cases=cases,
                comparisons=comparisons,all_comparisons_pass=all(v["passed"] for v in comparisons.values()),
                comparisons_threshold=3e-5,legacy_control_seal_sha256=guard.sha(archive/"completed.json"),
                ribosome_analysis=dict(script_sha256=guard.sha(audit/"rp_events.py"),
                    r3_sha256=guard.sha(revision),hours=len(r3["block_end_limits"]),
                    reference_sha256=guard.sha(audit/"review_native.json")))
    if (HERE/"exchange_results.json").exists() or (HERE/"exchange_response.png").exists():
        raise FileExistsError("The comparison already has output")
    result["followup"],tails=continuation(folders)
    plot_pair(folders,tails)
    result["plot_sha256"] = guard.sha(HERE/"exchange_response.png")
    write_new(HERE/"exchange_results.json",result)
    for k,v in cases.items():
        print(k,v["points"][24],v["end_rates"]["capacity_pp_day"],v["physical_plateau"]["failing_physical"])
    print("Numerical comparisons",comparisons)


if __name__ == "__main__":
    main()
