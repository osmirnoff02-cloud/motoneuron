"""Compare matched calcium and calpain trajectories and render shareable figures."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ARMS = ("rest", "load", "block", "load_block")
TIME = np.arange(121)
TITLES = {
    "calcium_uM": ("Somatic free calcium", "µM"),
    "active_calpain_relative": ("Active calpain", "model units"),
    "primary_cleavage": ("Cumulative primary cleavage", "normalized TDP-43"),
    "nuclear_uM_equiv": ("Nuclear intact TDP-43", "µM equivalent"),
    "cytoplasmic_uM_equiv": ("Cytoplasmic intact TDP-43", "µM equivalent"),
    "net_export_uM_equiv": ("Cumulative net export", "µM equivalent"),
    "aggregate_intact": ("Aggregated intact TDP-43", "N-lineage equivalents"),
    "aggregate_fragments": ("Aggregated TDP-43 fragments", "N-lineage equivalents"),
    "aggregate_total": ("Total aggregated material", "N-lineage equivalents"),
    "import_uM_equiv": ("Cumulative import", "µM equivalent"),
    "export_uM_equiv": ("Cumulative export", "µM equivalent"),
}


def contrasts(data, key):
    unblocked = data["load"][key] - data["rest"][key]
    blocked = data["load_block"][key] - data["block"][key]
    return unblocked, blocked, blocked - unblocked


def main(input_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=False)
    tables, checks, origins = {}, {}, set()
    for suffix in ("", "_tight"):
        data = {}
        for arm in ARMS:
            folder = input_dir / (arm + suffix)
            report = json.loads((folder / "completion.json").read_bytes())
            assert report["n_states"] == 4727 and report["time_s"] == 120
            origins.add(report["start_digest"])
            residuals = json.loads((folder / "checks.json").read_bytes())
            keys = ["aggregate_balance", "TDP_lineage_balance", "enzyme_balance",
                    "nct_TDP_lineage", "nct_TDP_projection", "nct_nuclear_projection"]
            checks[arm + suffix] = {k: residuals[k] for k in keys}
            assert max(abs(v) for v in checks[arm + suffix].values()) < 1e-7
            points = np.genfromtxt(folder/"observations.csv", names=True, delimiter=",")
            t = points["time_s"]
            assert t[0] == 0 and t[-1] == 120 and (np.diff(t)>0).all()
            indices = np.searchsorted(t,TIME)
            assert np.allclose(t[indices],TIME,rtol=0,atol=1e-10)
            data[arm] = {k: points[k][indices] for k in TITLES}
            assert np.allclose(data[arm]["aggregate_intact"]+data[arm]["aggregate_fragments"],
                               data[arm]["aggregate_total"], atol=1e-12,rtol=1e-12)
        tables[suffix] = data
    assert len(origins) == 1
    (output_dir/"validation.json").write_text(json.dumps(checks,indent=2))
    with (output_dir/"absolute_values.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["arm","time_s",*TITLES])
        for arm in ARMS:
            for sec in (0,59,60,120):
                writer.writerow([arm,sec,*[tables["_tight"][arm][key][sec] for key in TITLES]])
    with (output_dir/"contrasts.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["time_s","observable","contrast","standard","tight","difference","resolved"])
        for key in TITLES:
            for name, standard, tight in zip(("load-rest","load_block-block","interaction"),
                    contrasts(tables[""],key),contrasts(tables["_tight"],key)):
                for sec in (60,120):
                    diff = abs(standard[sec]-tight[sec])
                    writer.writerow([sec,key,name,standard[sec],tight[sec],diff,
                                     abs(tight[sec])>max(10*diff,1e-12)])
    for name, keys, title in [
        ("early_response",list(TITLES)[:6],"Early response to AMPA loading"),
        ("aggregation_transport",list(TITLES)[6:]+["primary_cleavage"],"TDP-43 aggregation and pore traffic")
    ]:
        fig, axes = plt.subplots(2,3,figsize=(13,7.3),sharex=True)
        for ax,key in zip(axes.flat,keys):
            y, y_block, _ = contrasts(tables["_tight"],key)
            ax.axvspan(0,60,color="#e1e9ef",alpha=.7)
            ax.axhline(0,color="#888888",lw=.7)
            ax.plot(TIME,y,color="#184e78",lw=2,label="Load − rest")
            ax.plot(TIME,y_block,color="#ad4d17",lw=2,ls="--",label="Load + block − block alone")
            ax.set_title(TITLES[key][0],fontsize=11)
            ax.set_ylabel("Difference ("+TITLES[key][1]+")",fontsize=9)
            ax.ticklabel_format(axis="y",style="scientific",scilimits=(-2,2),useOffset=False)
            ax.spines[["top","right"]].set_visible(False)
            ax.set_xlim(0,120)
        for ax in axes[-1]:ax.set_xlabel("Time (s)")
        fig.suptitle(title,fontsize=16,y=.98)
        fig.legend(*axes.flat[0].get_legend_handles_labels(),loc="upper center",ncol=2,
                   bbox_to_anchor=(.5,.94),frameon=False)
        fig.text(.5,.017,"Shading: 60 s exposure; inputs removed at 60 s.  •  Model 0.8.0, one parameter set.  •  Axis scales differ.",
                 ha="center",fontsize=10)
        fig.tight_layout(rect=(.01,.045,.99,.86))
        fig.savefig(output_dir/(name+".png"),dpi=175)
        plt.close(fig)

    fig, axes = plt.subplots(2,2,figsize=(11,7),sharex=True)
    colors = ("#666666","#184e78","#a86e12","#984b69")
    labels = ("Rest","Load","Block alone","Load + block")
    for ax,key in zip(axes.flat,("nuclear_uM_equiv","cytoplasmic_uM_equiv",
                                "aggregate_intact","aggregate_fragments")):
        ax.axvspan(0,60,color="#e1e9ef",alpha=.7)
        for arm,color,label,style in zip(ARMS,colors,labels,("-","--","-.",":")):
            ax.plot(TIME,tables["_tight"][arm][key],label=label,color=color,ls=style,lw=1.8)
        ax.set_title(TITLES[key][0])
        ax.set_ylabel(TITLES[key][1])
        ax.ticklabel_format(axis="y",useOffset=False)
        ax.spines[["top","right"]].set_visible(False)
    for ax in axes[-1]:ax.set_xlabel("Time (s)")
    fig.suptitle("Intact and aggregated TDP-43 across all four arms",y=.98,fontsize=16)
    fig.legend(*axes.flat[0].get_legend_handles_labels(),loc="upper center",ncol=4,
               bbox_to_anchor=(.5,.94),frameon=False)
    fig.text(.5,.015,"Shading: 60 s exposure. Overlapping traces reflect similar amounts. Aggregates are whole-cell pools.",
             ha="center",fontsize=10)
    fig.tight_layout(rect=(.01,.05,.99,.87))
    fig.savefig(output_dir/"tdp_pools.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
