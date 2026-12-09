"""Conditional 600 s continuation for process glucose after the first confirmed plateau of the 18 states."""
import argparse
import sys
import time
from run_1112 import (OUTPUT, ROOT, ORIGIN, SEED, REGISTRY, PARENT, case, failed, guard,
                            native_checks, replace_function, verify_sources, window, pooled, trace, assess)
from analyze_exchange import precision
import numpy as np


GLUCOSE = {4508: "carbon_process_external_glucose_uM", 4511: "carbon_process_glucose_uM"}
SERIES = OUTPUT/"glucose-after-focus_codex"


def glucose_rows(rows):
    result = []
    for index, name in GLUCOSE.items():
        r = rows[index]
        assert (r["index"],r["name"],r["assessed"]) == (index,name,True)
        result.append({k:r[k] for k in ("index","name","role","mean","trend_pct_day","range_rel","diagnostic_failing")})
    return result


def joint_glucose(folders, registry):
    tt, xx = [], []
    for folder in folders:
        t, x, cols = trace(folder)
        take = np.isin(t, np.arange(t[0],t[-1]+1.,300.))
        t, x = t[take], x[take]
        assert len(t)==289
        if tt:
            assert t[0]==tt[-1][-1] and np.array_equal(xx[-1][-1],x[0])
        tt.append(t if not tt else t[1:])
        xx.append(x if not xx else x[1:])
    t=np.concatenate(tt)
    assert len(t)==865
    return glucose_rows(assess(t,np.vstack(xx),cols.tolist(),registry,t[0],t[-1])["columns"])


def block(folder,parent,origin,numerical_folder,registry,focus,strict,candidate,model,tracker):
    from storage import write
    import scipy, numba
    settings=guard.sealed_protocol(numerical_folder)
    parent_desc=guard.read(parent/"protocol.json")
    expected=guard.read(parent/"completed_sources.json")
    guard.verify_entries(expected)
    verify_sources(registry,expected)
    guard.verify_entries(guard.read(parent/"completed.json")["artifacts"],parent)
    cp=guard.read(parent/"checkpoint.json")
    start=int(cp["time_s"]/3600)
    assert cp["time_s"]==start*3600 and parent_desc["intervention"]["effective"]==600
    assert parent_desc["biological"]==settings["biological"]
    desc=dict(parent_desc,start_s=start*3600.,end_s=(start+24)*3600.,
              parent_checkpoint_sha256=guard.sha(parent/"checkpoint.json"),
              parent_protocol_sha256=guard.sha(parent/"protocol.json"),
              numerical_template_sha256=guard.sha(numerical_folder/"protocol.json"),
              series_seed_sha256=guard.sha(origin/"checkpoint.json"),
              continuation_source_sha256=guard.sha(__file__),glucose_indices=list(GLUCOSE),
              jacobian_refresh="complete signed, reuse up to one model hour" if strict else "native complete signed on every BDF request",
              first_step_s=1. if strict else None)
    for field in ("precision","atol","rtol","max_step_s","numerics_fix","solver"):
        desc[field]=settings[field]
    if (folder/"completed.json").exists():
        seal=guard.read(folder/"completed.json")
        assert guard.read(folder/"protocol.json")==desc and seal["source_sha256"]==guard.sha(__file__)
        guard.verify_entries(seal["artifacts"],folder)
        return seal["result"]
    folder.mkdir(exist_ok=False)
    env=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__)
    assert env==guard.read(parent/"environment.json") and not numba.config.DISABLE_JIT
    candidate.drv.options=candidate.candidate_options
    candidate.drv.verify_config=candidate.candidate_verify
    host=model.rt.rt.host
    native=host.append_substrates
    active=False
    refreshes=[]
    def layout(cols,p):
        nonlocal active
        candidate.check_layout(cols,p)
        assert cols[497]=="translation_free_AA_uM"
        active=True
    def exchange(z,old,params,ref,bio,nuc,control):
        if active:
            assert params[8]==3600. and control[0]==1.
            params=params.copy()
            params[8]=600.
        return native(z,old,params,ref,bio,nuc,control)
    def solver(fun,local,protocol,kwargs):
        kwargs=candidate.configure_solver_kwargs(fun,local,protocol,kwargs)
        if strict:
            exact=kwargs["jac"]
            matrix,last_t=None,None
            def cached(t,y):
                nonlocal matrix,last_t
                if matrix is None or abs(t-last_t)>=3600.:
                    matrix=exact(t,y)
                    last_t=t
                    refreshes.append(dict(local_s=t,offset_s=local["offset"]))
                return matrix
            kwargs.update(jac=cached,first_step=1.)
        return kwargs
    candidate.drv.verify_solver_layout=layout
    candidate.drv.configure_solver_kwargs=solver
    write(folder/"protocol.json",desc)
    write(folder/"environment.json",env)
    now=time.monotonic()
    print("START",folder,start,start+24,flush=True)
    with replace_function(host,"append_substrates",exchange):
        candidate.drv.run_block(model,desc,folder,folder.name,cp,start*3600.,(start+24)*3600.,tracker)
    checks=native_checks(folder)
    assert checks["count"]==577 and checks["branched_validation"]=="pass" and not checks["above_series_limit_in_native_units"]
    with np.load(sorted(parent.glob("final_rhs_*.npz"))[-1]) as prev,np.load(folder/"initial_rhs.npz") as cur:
        assert np.array_equal(prev["state"],cur["state"]) and np.array_equal(prev["rhs"],cur["rhs"])
    result,details=window(folder,registry)
    outside=failed(details["rows"])
    result.update(checks=checks,restart_rhs_error=0.,focus_failed=sorted(focus & outside),
                  physical_failed=sorted(outside),new_physical=sorted(outside-focus),glucose=glucose_rows(details["rows"]))
    write(folder/"diagnostic_columns.json",details)
    write(folder/"verification_method.json",dict(qualification=guard.sha(OUTPUT/"strict-hourly-jac-1088_codex/qualification.json"),
                                                        refreshes=refreshes,wall_s=time.monotonic()-now))
    guard.verify_entries(guard.read(folder/"completed_sources.json"))
    artifacts={p.name:guard.sha(p) for p in folder.iterdir() if p.is_file() and p.name!="README.md"}
    write(folder/"completed.json",dict(artifacts=artifacts,result=result,source_sha256=guard.sha(__file__)))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-from",type=int,help="Replay this day with the native ordinary profile.")
    opts=parser.parse_args()
    qualification=guard.read(OUTPUT/"strict-hourly-jac-1088_codex/qualification.json")
    assert qualification["passed"] and qualification["physical_classification_matches"] and qualification["capacity_criterion_matches"]
    main_out=guard.read(OUTPUT/"normal_codex/outcome.json")
    assert main_out["seed_1112"]==SEED and main_out["stop"].startswith("three daily")
    registry=guard.read(REGISTRY)
    focus=set(main_out["focus_indices"])
    assert len(focus)==18
    last=main_out["history"][-1]
    first=last["end_h"]
    origin=case(OUTPUT/"normal_codex",first-24)
    assert guard.sha(origin/"completed.json")==last["seal"]
    prior=[case(OUTPUT/"normal_codex",first-72+24*i) for i in range(3)]
    trigger=joint_glucose(prior,registry)
    daily_trigger=[glucose_rows(guard.read(f/"diagnostic_columns.json")["rows"]) for f in prior]
    if not any(r["diagnostic_failing"] for rows in [trigger,*daily_trigger] for r in rows):
        print("Glucose already passes each of three daily windows and the pooled 72 h primary window.",flush=True)
        return
    source=PARENT if opts.verify_from is not None else PARENT.parent/"hold-fornasiero-tight-c6"
    candidate=guard.load_candidate(guard.sealed_protocol(source))
    model=candidate.drv.load_model()
    from storage import write,run_lock,Inputs
    replay=opts.verify_from is not None
    out=OUTPUT/f"glucose-normal-replay-{opts.verify_from}_codex" if replay else SERIES
    out.mkdir(exist_ok=True)
    start=opts.verify_from if replay else first
    assert first<=start<=first+9*24 and (start-first)%24==0
    parent=origin if start==first else case(SERIES,start-24)
    streak,history,folders=0,[],[]
    stop="native normal verification" if replay else "10-day additional observation limit"
    with run_lock(out):
        tracker=Inputs(ROOT,out,guard.read(parent/"completed_sources.json"))
        tracker.install()
        tracker.record(__file__)
        for hour in range(start,start+(24 if replay else 10*24),24):
            folder=case(out,hour)
            result=block(folder,parent,origin,source,registry,focus,not replay,candidate,model,tracker)
            folders.append(folder)
            passed=(result["passing_capacity"] and not result["focus_failed"]
                    and not any(x["diagnostic_failing"] for x in result["glucose"]))
            streak=streak+1 if passed else 0
            item=dict(end_h=hour+24,seal=guard.sha(folder/"completed.json"),consecutive=streak,
                      glucose=result["glucose"],focus_failed=result["focus_failed"],physical_failed=result["physical_failed"])
            if len(folders)>=3:
                item["rolling_72h"]=pooled(folders[-3:],registry,focus,result["end_rhs_pct_day"])
                item["pooled_glucose"]=joint_glucose(folders[-3:],registry)
            history.append(item)
            print("SEALED",hour+24,"glucose",[(x["index"],x["trend_pct_day"]) for x in result["glucose"]],"passing days",streak,flush=True)
            parent=folder
            if min(result["minimum"])<.95:
                stop="capacity below 0.95"
                break
            if streak>=3 and not item["rolling_72h"]["focus_failed"] and item["rolling_72h"]["passing_capacity"]:
                if not any(x["diagnostic_failing"] for x in item["pooled_glucose"]):
                    stop="three daily and pooled 72 h windows pass for both glucose, original 18 and all capacities"
                    break
        if replay:
            target=case(SERIES,start)
            comparison=precision(target,folder)
            a=guard.read(target/"completed.json")["result"]
            comparison["same_glucose_verdicts"]=[x["diagnostic_failing"] for x in a["glucose"]]==[x["diagnostic_failing"] for x in result["glucose"]]
            comparison["physical_classification_matches"]=a["physical_failed"]==result["physical_failed"]
            comparison["same_capacity_verdict"]=a["passing_capacity"]==result["passing_capacity"]
            if not (out/"precision.json").exists():
                write(out/"precision.json",comparison)
        if not (out/"outcome.json").exists():
            write(out/"outcome.json",dict(seed=guard.sha(origin/"checkpoint.json"),first_h=first,
                 primary_seed=SEED,trigger_72h=trigger,trigger_daily=daily_trigger,history=history,stop=stop))


if __name__=="__main__":
    main()
