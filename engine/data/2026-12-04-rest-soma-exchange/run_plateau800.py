"""Continue the native 600-s experiment from 800 h; measure actual, normalized capacity slopes."""
import argparse
from pathlib import Path
import sys

from run_exchange import ROOT, RUNS, PARENT, guard, replace_function, native_checks
import numpy as np

HERE=Path(__file__).resolve().parent
OUT=ROOT/"tmp/runtime-rest-plateau600_codex"
START=RUNS/"followup-600s_codex/hours-776-800_codex"
SEED="64f068cf136d4513dbc3feabfd750ffdb610e293bd76dd500dc33b56e68743bc"
DAY=86400.


def window(folder, registry):
    from precision_pairs import capacity_trace
    from paired_ledger import ledger, trace
    from plateau_pairs import assess
    from analyze_import import rates
    config=guard.read(folder/"config.json")
    t,z,cols=trace(folder)
    a,b=t[0],t[-1]
    mask=np.isin(t,np.arange(a,b+1,300.))
    assert mask.sum()==289 and b-a==DAY and z.shape==(len(t),4727) and np.isfinite(z).all()
    assert np.array_equal(z[-1],guard.read(folder/"checkpoint.json")["state"])
    cap=capacity_trace(folder,z,cols)
    values=cap[mask]
    days=(t[mask]-a)/DAY
    days-=days.mean()
    trend=(days[:,None]*(values-values.mean(0))).sum(0)/np.dot(days,days)
    trend_pct=100*trend/values.mean(0)
    span_pct=100*np.ptp(values,axis=0)/values.mean(0)
    end_file=sorted(folder.glob("final_rhs_*.npz"))[-1]
    end=rates(folder,config,z[-1],b,end_file.name)
    terminal_pct=np.asarray(end["capacity_pp_day"])/cap[-1]
    report=assess(t[mask],z[mask],cols.tolist(),registry,a,b)
    with np.load(end_file,allow_pickle=False) as data:
        rate=data["rhs"]
        assert np.array_equal(data["state"],z[-1])
    audited={}
    for record in report["columns"]:
        i=record["index"]
        record["final_relative_rhs_pct_day"]=float(100*DAY*rate[i]/max(abs(z[-1,i]),1e-6))
        record["final_value"]=float(z[-1,i])
        if record["role"]=="physical":
            audited[i]=record
    failures=[r for r in audited.values() if r["diagnostic_failing"]]
    slow_rhs=[i for i,r in audited.items() if abs(r["final_relative_rhs_pct_day"])>.1]
    material_error=float(np.max(abs(z[:,497]-z[0,497]-sum(ledger(z-z[0],cols,config).values()))))
    assert material_error<1e-6
    phase=dict(start_h=a/3600,end_h=b/3600,capacity=cap[-1],minimum=cap.min(0),maximum=cap.max(0),
               trend_pct_day=trend_pct,range_pct=span_pct,end_rhs_pct_day=terminal_pct,end_rates=end,
               passing_capacity=bool((cap>=.95).all() and (abs(trend_pct)<=.1).all()
                               and (span_pct<=1).all() and (abs(terminal_pct)<=.1).all()),
               AA_end=z[-1,497],roles=report["roles"],failed_physical=len(failures),
               failed_above_floor=sum(not r["small"] for r in failures),unreviewed_failing=report["unreviewed_failing"],
               failed_physical_rhs=len(slow_rhs),AA_budget_error_uM=material_error)
    return phase,dict(window_h=report["window_h"],criteria=report["criteria"],rows=report["columns"])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict-from",type=int,help="Replay one completed 24 h block at strict accuracy.")
    args=parser.parse_args()
    strict=args.strict_from is not None
    if strict and (args.strict_from<800 or (args.strict_from-800)%24):
        raise ValueError("Need a native 24 h boundary")
    initial=guard.read(START/"completed.json")
    summary=guard.read(HERE/"exchange_results.json")
    assert guard.sha(START/"completed.json")==summary["followup"]["blocks"][-1]["seal_sha256"]
    assert guard.sha(START/"checkpoint.json")==SEED and initial["result"]["end_h"]==800
    template=guard.read(START/"protocol.json")
    native_profile=PARENT.parent/"hold-fornasiero-tight-c6" if strict else PARENT
    profile=guard.sealed_protocol(native_profile)
    assert template["biological"]==profile["biological"] and template["intervention"]["effective"]==600
    candidate=guard.load_candidate(profile)
    from storage import Inputs, write, run_lock
    import numba, scipy
    sys.path.insert(0,str(ROOT/"data/2026-12-04-rest-import-analysis"))
    from plateau_pairs import REGISTRY, verify_sources
    env=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__)
    assert not numba.config.DISABLE_JIT and env==guard.read(START/"environment.json")
    candidate.drv.options=candidate.candidate_options
    candidate.drv.verify_config=candidate.candidate_verify
    candidate.drv.configure_solver_kwargs=candidate.configure_solver_kwargs
    model=candidate.drv.load_model()
    host=model.rt.rt.host
    native=host.append_substrates
    active=False
    def layout(cols,p):
        nonlocal active
        candidate.check_layout(cols,p)
        assert cols[497]=="translation_free_AA_uM"
        active=True
    def substrate(z,old,params,ref,bio,nuc,control):
        if active:
            assert params[8]==3600. and control[0]==1.
            params=params.copy()
            params[8]=600.
        return native(z,old,params,ref,bio,nuc,control)
    candidate.drv.verify_solver_layout=layout
    expected=guard.read(START/"completed_sources.json")
    guard.verify_entries(expected)
    registry=guard.read(REGISTRY)
    verify_sources(registry,expected)
    out=OUT/(f"strict-{args.strict_from}_codex" if strict else "normal_codex")
    out.mkdir(parents=True,exist_ok=True)
    tracker=Inputs(ROOT,out,expected)
    tracker.install()
    tracker.record(__file__)
    start=args.strict_from if strict else 800
    last=start+24 if strict else 800+42*24
    parent=START if start==800 else OUT/"normal_codex"/f"hours-{start-24}-{start}_codex"
    consecutive=0
    signature=guard.sha(__file__)
    history=[]
    with run_lock(out):
        for h in range(start,last,24):
            work=out/f"hours-{h}-{h+24}_codex"
            parent_seal=guard.read(parent/"completed.json")
            guard.verify_entries(parent_seal["artifacts"],parent)
            cp=guard.read(parent/"checkpoint.json")
            assert cp["time_s"]==h*3600
            if (work/"completed.json").is_file():
                record=guard.read(work/"completed.json")
                assert record["source_sha256"]==signature
                assert guard.read(work/"protocol.json")["parent_checkpoint_sha256"]==guard.sha(parent/"checkpoint.json")
                guard.verify_entries(record["artifacts"],work)
                result=record["result"]
            else:
                work.mkdir(exist_ok=False)
                protocol=dict(template,start_s=h*3600.,end_s=(h+24)*3600.,
                    parent_checkpoint_sha256=guard.sha(parent/"checkpoint.json"),
                    parent_protocol_sha256=guard.sha(parent/"protocol.json"),root_800_sha256=SEED,
                    rtol=profile["rtol"],atol=profile["atol"],max_step_s=profile["max_step_s"],
                    precision=profile["precision"],numerics_fix=profile["numerics_fix"],continuation_source_sha256=signature,
                    numerical_template_sha256=guard.sha(native_profile/"protocol.json"))
                write(work/"protocol.json",protocol)
                write(work/"environment.json",env)
                active=False
                print("START",h,h+24,"strict" if strict else "normal",flush=True)
                with replace_function(host,"append_substrates",substrate):
                    candidate.drv.run_block(model,protocol,work,work.name,cp,h*3600.,(h+24)*3600.,tracker)
                checks=native_checks(work)
                assert checks["count"]==577 and not checks["above_series_limit_in_native_units"] and checks["branched_validation"]=="pass"
                with np.load(sorted(parent.glob("final_rhs_*.npz"))[-1]) as previous,np.load(work/"initial_rhs.npz") as current:
                    assert np.array_equal(previous["state"],current["state"])
                    restart_error=float(np.max(abs(previous["rhs"]-current["rhs"])))
                    assert restart_error<1e-12
                result,details=window(work,registry)
                write(work/"diagnostic_columns.json",details)
                result.update(restart_rhs_error=restart_error,checks=checks)
                guard.verify_entries(guard.read(work/"completed_sources.json"))
                outputs={p.name:guard.sha(p) for p in work.iterdir() if p.is_file() and p.name!="README.md"}
                write(work/"completed.json",dict(artifacts=outputs,result=result,source_sha256=signature))
            consecutive=consecutive+1 if result["passing_capacity"] else 0
            history.append(dict(end_h=h+24,seal=guard.sha(work/"completed.json"),consecutive=consecutive))
            print("SEALED",h+24,"capacity",result["capacity"],"trends",result["trend_pct_day"],
                  "failed states",result["failed_physical"],"passing windows",consecutive,flush=True)
            parent=work
            if min(result["minimum"])<.95 or consecutive>=3:
                break
        if not (out/"outcome.json").exists():
            write(out/"outcome.json",dict(seed_800=SEED,history=history,capacity_plateau_72h=consecutive>=3,
                stop="strict day" if strict else ("capacity below 0.95" if min(result["minimum"])<.95 else
                      "three consecutive passing days" if consecutive>=3 else "42-day observation limit")))


if __name__=="__main__":
    main()
