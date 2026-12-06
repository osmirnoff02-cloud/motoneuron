"""Continue a rising 600 s diagnostic trajectory to 72 h with unchanged somatic transport."""
from run_exchange import ROOT, RUNS, PARENT, SEED_SHA, guard, replace_function, native_checks
import sys
from pathlib import Path

import numpy as np


def main():
    import numba, scipy
    first = RUNS/"normal-600s_codex"
    parent = first
    seed = guard.sealed_protocol(PARENT)
    signed = guard.read(first/"completed.json")
    assert signed["seed_sha256"] == SEED_SHA
    template = guard.read(first/"protocol.json")
    assert template["intervention"]["effective"] == 600 and template["end_s"] == 752*3600
    summary = guard.read(first/"summary.json")
    assert summary["capacity_end"][0] > summary["capacity_start"][0]
    candidate = guard.load_candidate(seed)
    from storage import Inputs, write
    from precision_pairs import capacity_trace
    from paired_ledger import ledger
    sys.path.insert(0,str(ROOT/"data/2026-12-04-rest-import-analysis"))
    from analyze_import import rates
    from plateau_pairs import REGISTRY, assess, summarize, verify_sources
    environment = dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__)
    assert environment == guard.read(first/"environment.json") and not numba.config.DISABLE_JIT
    candidate.drv.options=candidate.candidate_options
    candidate.drv.verify_config=candidate.candidate_verify
    candidate.drv.configure_solver_kwargs=candidate.configure_solver_kwargs
    model=candidate.drv.load_model()
    host=model.rt.rt.host
    native=host.append_substrates
    active=False
    def layout(cols,protocol):
        nonlocal active
        candidate.check_layout(cols,protocol)
        assert cols[497]=="translation_free_AA_uM"
        active=True
    def substrate(z,old,params,ref,bio,nuc,control):
        if active:
            assert params[8] == 3600. and control[0] == 1.
            params=params.copy()
            params[8]=600.
        return native(z,old,params,ref,bio,nuc,control)
    candidate.drv.verify_solver_layout=layout
    inputs=guard.read(first/"completed_sources.json")
    guard.verify_entries(inputs)
    registry=guard.read(REGISTRY)
    verify_sources(registry,inputs)
    out=RUNS/"followup-600s_codex"
    out.mkdir(exist_ok=False)
    tracker=Inputs(ROOT,out,inputs)
    tracker.install()
    tracker.record(__file__)
    history=[]
    for h in (752,776):
        seal=guard.read(parent/"completed.json")
        guard.verify_entries(seal["artifacts"],parent)
        checkpoint=guard.read(parent/"checkpoint.json")
        assert checkpoint["time_s"] == h*3600
        work=out/f"hours-{h}-{h+24}_codex"
        work.mkdir()
        start,end=h*3600.,(h+24)*3600.
        protocol=dict(template,start_s=start,end_s=end,parent_checkpoint_sha256=guard.sha(parent/"checkpoint.json"),
                      parent_protocol_sha256=guard.sha(parent/"protocol.json"), root_seed_sha256=SEED_SHA,
                      continuation_source_sha256=guard.sha(__file__))
        write(work/"protocol.json",protocol)
        write(work/"environment.json",environment)
        active=False
        with replace_function(host,"append_substrates",substrate):
            candidate.drv.run_block(model,protocol,work,work.name,checkpoint,start,end,tracker)
        checks=native_checks(work)
        assert checks["count"]==577 and not checks["above_series_limit_in_native_units"] and checks["branched_validation"]=="pass"
        with np.load(parent/"final_rhs_0001.npz") as previous, np.load(work/"initial_rhs.npz") as current:
            assert np.array_equal(previous["state"],current["state"])
            error=float(np.max(abs(previous["rhs"]-current["rhs"])))
            assert error < 1e-12
        config=guard.read(work/"config.json")
        with np.load(work/"trace.npz",allow_pickle=False) as data:
            t,z,names=data["time_s"],data["state"],data["columns"]
        select=np.isin(t,np.arange(start,end+1,300.))
        assert select.sum()==289 and t[0]==start and t[-1]==end and np.all(np.isfinite(z))
        assert np.array_equal(z[0],checkpoint["state"]) and np.array_equal(z[-1],guard.read(work/"checkpoint.json")["state"])
        cap=capacity_trace(work,z,names)
        regular=cap[select]
        terms=ledger(z-z[0],names,config)
        closure=float(np.max(abs(z[:,497]-z[0,497]-sum(terms.values()))))
        assert closure < 1e-6
        result=dict(start_h=h,end_h=h+24,capacity_start=cap[0],capacity_end=cap[-1],minimum=cap.min(axis=0),
                    end_rates=rates(work,config,z[-1],end,"final_rhs_0001.npz"),
                    AA_end_uM=z[-1,497],late_6h_mean_pp_day=400*(regular[-1]-regular[-73]),
                    steps_with_decrease_regular=(np.diff(regular,axis=0)<0).sum(axis=0),
                    plateau=summarize(assess(t[select],z[select],names.tolist(),registry,start,end)),
                    max_AA_budget_error_uM=closure,restart_rhs_error=error,checks=checks)
        guard.verify_entries(guard.read(work/"completed_sources.json"))
        outputs={p.name:guard.sha(p) for p in work.iterdir() if p.is_file() and p.name!="README.md"}
        write(work/"completed.json",dict(artifacts=outputs,source_sha256=guard.sha(__file__),result=result))
        history.append(dict(**result,seal_sha256=guard.sha(work/"completed.json")))
        print("COMMITTED",h+24,cap[-1],flush=True)
        parent=work
        if (cap<.95).any():
            break
    write(out/"followup_results.json",dict(root_seed_sha256=SEED_SHA,
          parent_seal_sha256=guard.sha(first/"completed.json"),source_sha256=guard.sha(__file__),blocks=history))


if __name__=="__main__":
    main()
