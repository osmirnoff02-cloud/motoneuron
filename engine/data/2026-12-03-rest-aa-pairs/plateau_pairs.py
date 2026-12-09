"""Evaluate 24-h diagnostic plateaus of completed AA branches by indexed state role."""
import argparse
from pathlib import Path
import sys
import numpy as np
from paired_ledger import ROOT, START, END, guard, trace, write_new

REGISTRY = ROOT/"data/2026-12-03-rest-plateau-audit/roles_with_nrt.json"
sys.path.insert(0,str(REGISTRY.parent))
from plateau_audit import assess, verify_sources


def summarize(report):
    outside=[c for c in report["columns"] if c["role"]=="physical" and c["diagnostic_failing"]]
    return dict(samples=report["samples"],roles=report["roles"],failing_physical=len(outside),
        failing_physical_above_floor=sum(not item["small"] for item in outside),
        unreviewed_failing=report["unreviewed_failing"],
        failing_indices=[item["index"] for item in outside],
        largest_above_floor=[{k:r[k] for k in ("index","name","mean","trend_pct_day","range_rel")} for r in
            sorted((c for c in outside if not c["small"]),key=lambda s:abs(s["trend_pct_day"]),reverse=True)[:5]])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs",type=Path,nargs="+",required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    registry=guard.read(REGISTRY)
    out={}
    for run in args.runs:
        record=guard.read(run/"completed.json");guard.verify_entries(record["artifacts"],run)
        verify_sources(registry,guard.read(run/"completed_sources.json"))
        t,x,names=trace(run)
        names=names.tolist()
        regular=np.isin(t,np.arange(START,END+1,300))
        if regular.sum()!=289 or t[0]!=START or t[-1]!=END:raise ValueError("Incomplete interval")
        source=assess(t,x,names,registry,START,END)
        shared=assess(t[regular],x[regular],names,registry,START,END)
        out[run.name]=dict(protocol_sha256=guard.sha(run/"protocol.json"),
            native=summarize(source),regular_300s=summarize(shared))
    write_new(args.output,dict(author="codex",source_sha256=guard.sha(__file__),
        registry_sha256=guard.sha(REGISTRY),criteria=source["criteria"],results=out,
        scope="Partial registry, no positive rest certificate. Both native sample-based regression and a common evenly spaced grid are reported."))
    print([(key,row["regular_300s"]["failing_physical"]) for key,row in out.items()])


if __name__=="__main__":
    main()
