"""Assess the post-800-h trajectory, identify persistent physical drift, and close free-rRNA budgets."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

from run_plateau800 import HERE, ROOT, OUT, START, SEED, DAY, guard
import numpy as np
sys.path.insert(0,str(ROOT/"data/2026-12-04-rest-import-analysis"))
from paired_ledger import trace, write_new
from precision_pairs import capacity_trace
from plateau_pairs import REGISTRY, assess, verify_sources
from analyze_exchange import precision

WATCH=(83,85,86,120,121,122,136,137,185,192,282,283,330,331,384,385,386,387,390,391,
       409,412,413,424,427,428,443,473,497,498,499,500,
       532,533,534,535,536,574,576,577,4140,4376,4442,4443,4444,4563,4679,4683,4685)
KEYS=("index","name","role","mean","absolute_slope_per_day","trend_pct_day","range_rel","diagnostic_failing","small")


def group(entry):
    source=Path(entry["source"]).parent.name
    if "rna-ribosome-transport" in source:
        return "NRT "+entry["basis"].split(": ")[1].split(";")[0]
    return source


def capacity_statistics(t,cap):
    days=(t-t[0])/DAY
    days-=days.mean()
    mean=cap.mean(0)
    return dict(trend_pct_day=(100*((cap-mean)*days[:,None]).sum(0)/(days@days)/mean).tolist(),
                range_pct=(100*np.ptp(cap,axis=0)/mean).tolist(),min=cap.min(0).tolist(),
                start=cap[0].tolist(),end=cap[-1].tolist())


def rrna_budget(z0,z1,columns,config):
    recipe=guard.read(ROOT/"data/2026-11-03-individual-ribosomal-proteins/protein_inputs.json")["proteins"]
    copies=np.array([x["copies"] for x in recipe])
    d=z1-z0
    incoming=d[392]-d[384]-d[708]
    C=config["biogenesis"]["selected_mature_pool_uM"]
    assembly=d[1920:2000]/(C*copies)
    nuclear=np.arange(4080,4397,4)
    assert all(columns[k]=="nrt_"+p["gene"]+"_nuclear_free_uM" for k,p in zip(nuclear,recipe))
    rows={}
    for sub,idx in (("40S",0),("60S",1)):
        mask=np.flatnonzero([p["subunit"]==sub for p in recipe])
        j=mask[np.argmin(z1[nuclear[mask]]/copies[mask])]
        rc=d[385+idx]
        err=max(abs(incoming-assembly[mask]-d[709+idx]-rc))
        if err>1e-10:
            raise ArithmeticError("Free rRNA budget does not close")
        rows[sub]=dict(processed=float(incoming),incorporated=float(assembly[j]),damaged=float(d[709+idx]),
                       delta_free=float(rc),change_free_percent=float(100*rc/z0[385+idx]),max_residual=float(err),
                       limiting_gene=recipe[j]["gene"],nuclear_free_start=float(z0[nuclear[j]]),
                       nuclear_free_end=float(z1[nuclear[j]]))
    return rows


def somatic_gates(state, baseline, config):
    """Use the somatic AA, guanylate and ribosome factors from coupling.calculate."""
    params=config["shared_redox"]["mitochondria"]["host_parameters"]
    def saturating_gate(x,ref,half):
        x=max(float(x),0.)
        return min(1.,x/(half+x)*(half+ref)/ref)
    aa=saturating_gate(state[497]/20.,baseline[497]/20.,params["mito_AA_half_uM"])
    gtp=saturating_gate(state[499],baseline[499],params["mito_GTP_half_uM"])
    ribo=min(1.,max(min(state[330:332]),0.)/max(min(baseline[330:332]),1e-30))
    return dict(AA=aa,GTP=gtp,free_ribosomes=ribo,product_before_stock_limit=aa*gtp*ribo)


def summarize_blocks(folders,registry):
    windows=[]; series=[]; failures=[]
    sources={r["index"]:r for r in registry["entries"]}
    for f in folders:
        seal=guard.read(f/"completed.json")
        guard.verify_entries(seal["artifacts"],f)
        verify_sources(registry,guard.read(f/"completed_sources.json"))
        t,z,cols=trace(f)
        sel=np.isin(t,np.arange(t[0],t[-1]+1,300.))
        t,z=t[sel],z[sel]
        assert len(t)==289
        cap=capacity_trace(f,z,cols)
        if series:
            assert t[0]==series[-1][0][-1] and np.array_equal(z[0],series[-1][1][-1])
        series.append((t,z,cap))
        independent=capacity_statistics(t,cap)
        details=guard.read(f/"diagnostic_columns.json")["rows"]
        fr={r["index"] for r in details if r["role"]=="physical" and r["diagnostic_failing"]}
        failures.append(fr)
        v=seal["result"]
        assert np.allclose(v["trend_pct_day"],independent["trend_pct_day"],rtol=0,atol=2e-13) and len(fr)==v["failed_physical"]
        watched={i:dict(name=details[i]["name"],end=details[i]["final_value"],
                        trend_pct_day=details[i]["trend_pct_day"]) for i in WATCH}
        windows.append(dict(**v,groups=dict(Counter(group(sources[i]) for i in fr)),
                            selected_by_index=watched,seal=guard.sha(f/"completed.json")))
        if len(series)>3:
            del series[0]
    t,z,cap=[np.concatenate([record[k] if j==0 else record[k][1:] for j,record in enumerate(series)])
             for k in range(3)]
    pooled=assess(t,z,cols.tolist(),registry,t[0],t[-1]); raw=pooled["columns"]
    final=guard.read(folders[-1]/"diagnostic_columns.json")["rows"]
    persistent=set.intersection(*failures[-3:])
    def short(r):
        return dict(**{k:r[k] for k in KEYS},start=z[0,r["index"]].item(),end=z[-1,r["index"]].item(),
                    end_rhs_pct_day=final[r["index"]]["final_relative_rhs_pct_day"])
    offenders=[short(r) for r in raw if r["role"]=="physical" and r["diagnostic_failing"]]
    offenders.sort(key=lambda r:(r["small"],-abs(r["trend_pct_day"])))
    for row in offenders:
        row.update(group=group(sources[row["index"]]),failed_each_day=row["index"] in persistent)
    config=guard.read(folders[-1]/"config.json")
    baseline=guard.read(folders[-1]/"schema.json")["baseline"]
    initial=guard.read(START/"checkpoint.json")["state"]
    endrhs=guard.read(folders[-1]/"completed.json")["result"]["end_rates"]["capacity_pp_day"]
    # The three calcium inputs to the mitochondrial module are encoded as excess over the host baseline.
    cal=z[:,[0,134,275]]+config["basal_ca_uM"]
    cap_stats=capacity_statistics(t,cap)
    cap_stats["passes_full_window"]=bool(
        np.all(abs(np.array(cap_stats["trend_pct_day"]))<=.1) and np.all(np.array(cap_stats["range_pct"])<=1.)
        and np.all(cap>=.95) and np.all(abs(np.asarray(endrhs)/cap[-1])<=.1))
    return windows,dict(window_h=[float(t[0]/3600),float(t[-1]/3600)],capacity=cap_stats,
        capacity_end_rhs_pp_day=endrhs,roles=pooled["roles"],failing=len(offenders),
        failing_above_floor=sum(not r["small"] for r in offenders),groups=dict(Counter(r["group"] for r in offenders)),
        persistent_failed_last_three_daily_counts=len(persistent),persistent_indices=sorted(persistent),
        unreviewed_failing=pooled["unreviewed_failing"],physical_failures=offenders,
        selected=[short(raw[i]) for i in WATCH],mitochondrial_calcium_input_uM=capacity_statistics(t,cal),
        somatic_biogenesis_factors=dict(at_800h=somatic_gates(initial,baseline,config),
            window_start=somatic_gates(z[0],baseline,config),window_end=somatic_gates(z[-1],baseline,config)),
        rrna=rrna_budget(z[0],z[-1],cols,config))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"plateau800_results.json")
    parser.add_argument("--strict-run",type=Path,help="Completed strict replay directory containing the last 24 h.")
    args=parser.parse_args()
    normal=OUT/"normal_codex"
    outcome=guard.read(normal/"outcome.json")
    folders=[normal/f"hours-{item['end_h']-24}-{item['end_h']}_codex" for item in outcome["history"]]
    assert outcome["seed_800"]==SEED and all(guard.sha(f/"completed.json")==h["seal"] for f,h in zip(folders,outcome["history"]))
    registry=guard.read(REGISTRY)
    windows,pooled=summarize_blocks(folders,registry)
    h=int(windows[-1]["start_h"])
    strict=(args.strict_run or OUT/f"strict-{h}_codex")/folders[-1].name
    strict_seal=guard.read(strict/"completed.json")
    guard.verify_entries(strict_seal["artifacts"],strict)
    sp=guard.read(strict/"protocol.json")
    normal_protocol=guard.read(folders[-1]/"protocol.json")
    assert sp["parent_checkpoint_sha256"]==normal_protocol["parent_checkpoint_sha256"]
    assert sp["max_step_s"]==75. and sp["rtol"]==3e-9 and sp["intervention"]==normal_protocol["intervention"]
    assert sp["biological"]==normal_protocol["biological"] and min(sp["atol"])==1e-11
    diff=precision(folders[-1],strict)
    sr=strict_seal["result"]
    assert diff["passed"] and sr["passing_capacity"]==windows[-1]["passing_capacity"]
    normal_rows=guard.read(folders[-1]/"diagnostic_columns.json")["rows"]
    strict_rows=guard.read(strict/"diagnostic_columns.json")["rows"]
    changed=[r["index"] for r,s in zip(normal_rows,strict_rows) if r["role"]=="physical" and r["diagnostic_failing"]!=s["diagnostic_failing"]]
    diff.update(strict_seal=guard.sha(strict/"completed.json"),end_rhs_strict_pct_day=sr["end_rhs_pct_day"],
                physical_failures_strict=sr["failed_physical"],indices_switching_physical_criterion=changed,
                run=strict.resolve().relative_to(ROOT).as_posix(),first_step_s=sp.get("first_step_s","automatic"))
    baseline=guard.read(START/"completed.json")["result"]
    result=dict(author="codex",seed_800=SEED,analysis_sha256=guard.sha(__file__),
                driver_sha256=guard.sha(HERE/"run_plateau800.py"),registry_sha256=guard.sha(REGISTRY),
                outcome=outcome,scope="Measured window-local capacity plateau; remaining drift is a diagnostic observation, not a causal perturbation.",
                baseline_at_800=baseline,days=windows,final_pooled=pooled,strict_comparison=diff)
    json.dumps(result,allow_nan=False)
    write_new(args.output,result)
    print("Last",windows[-1]["end_h"],"h;",pooled["failing"],"failing in pooled window;",diff["max_scaled"])


if __name__=="__main__":
    main()
