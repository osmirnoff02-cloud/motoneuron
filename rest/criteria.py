"""Readout equations and criteria extracted unchanged from the accepted analysis. See readout_groups.json."""
import numpy as np
from types import SimpleNamespace

def metrics(t, x):
    """Fit an intercept and slope to each column on the exact regular output grid."""
    days = (t - t[0]) / 86400.
    design = np.column_stack((np.ones(len(t)), days - days.mean()))
    mean = x.mean(axis=0)
    slope = np.linalg.lstsq(design, x - mean, rcond=None)[0][1]
    scale = np.maximum(abs(mean), 1e-6)
    trend = 100*slope/scale
    span = 100*np.ptp(x, axis=0)/scale
    return dict(mean=mean, slope=slope, trend=trend, span=span, small=abs(mean)<1e-6,
                start=x[0], end=x[-1], fails=(abs(trend)>.1)|(span>1.))

def regular(blocks):
    times, states, capacities = [], [], []
    for j, b in enumerate(blocks):
        start, end = b["time"][[0,-1]]
        step = int(b["protocol"]["sample_s"])
        t = np.arange(start,end+1,step)
        ix = np.searchsorted(b["time"], t)
        assert np.array_equal(b["time"][ix],t)
        keep = ix if j == 0 else ix[1:]
        times.append(b["time"][keep])
        states.append(b["state"][keep])
        capacities.append(b["cap"][keep])
    return np.concatenate(times), np.vstack(states), np.vstack(capacities)

def reconstructed(x, cfg, tree, lumen):
    rings = np.stack([tree.reconstruct(z)[:,1:] for z in x])
    rings[:,1,:] += tree.metadata["basal_Ca_uM"]
    ph = [lumen.pH_of_Q(q) for q in x[:,4679]]
    return np.column_stack([rings.reshape(len(x),-1),ph])

def window(blocks, groups, cfg, tree, lumen):
    t,z,cap = regular(blocks)
    metrics = pools.metrics(t,z)
    recon = pools.metrics(t,reconstructed(z,cfg,tree,lumen))
    c = pools.metrics(t,cap)
    fails = {key:[dict(index=i,name=str(blocks[0]["columns"][i]),trend_pct_day=float(metrics["trend"][i]),
                            span_pct=float(metrics["span"][i])) for i in ids if metrics["fails"][i]]
             for key,ids in groups.items()}
    cap_pass = np.all(cap>=.95) and not c["fails"].any() and np.all(abs(blocks[-1]["cap_rhs"])<=.1)
    return dict(hours=(t[[0,-1]]/3600).tolist(),outside=fails,reconstructed_failed=np.flatnonzero(recon["fails"]).tolist(),
                capacity_end=cap[-1].tolist(),capacity_min=cap.min(0).tolist(),capacity_trend_pct=c["trend"].tolist(),
                capacity_final_rhs_pct_day=blocks[-1]["cap_rhs"].tolist(),
                passed=bool(not any(fails.values()) and not recon["fails"].any() and cap_pass))

def observer(t,control,branch,last,pulse):
    delta=branch-control
    peak=int(np.argmax(abs(delta)))
    scale=max(float(np.max(abs(control))),1e-6)
    floor=scale*1e-6
    late=float(np.max(abs(delta[last])))
    limit=max(.1*abs(delta[peak]),floor)
    release_index = np.flatnonzero(pulse)[-1]
    earliest = max(release_index, peak)
    stays_within = np.maximum.accumulate(abs(delta[earliest:])[::-1])[::-1] <= limit
    qualifying = np.flatnonzero(stays_within)
    sustained_h = float((t[earliest + qualifying[0]] - t[release_index])/3600.) if len(qualifying) and abs(delta[peak]) > floor else None
    return dict(pulse_peak_abs=float(np.max(abs(delta[pulse]))),peak_signed=float(delta[peak]),
                peak_hours_from_onset=float((t[peak]-t[0])/3600), at_release=float(delta[np.flatnonzero(pulse)[-1]]),
                at_end=float(delta[-1]),end_control=float(control[-1]),end_pulse=float(branch[-1]),
                last_hour_abs=late,peak_pct=float(100*abs(delta[peak])/scale),last_hour_pct=100*late/scale,
                remaining_fraction=float(late/abs(delta[peak])) if delta[peak] else None,
                first_sample_with_sustained_return_hours_after_release=sustained_h,
                noise_floor=floor,returned=bool(late<=limit),resolved=bool(abs(delta[peak])>floor))

def paired(control, branch, groups, cfg, tree, lumen, design):
    match(control,branch)
    t,x,cc=regular(control)
    tb,y,bc=regular(branch)
    assert np.array_equal(t,tb)
    last = t>=t[-1]-3600.
    pulse = t<=t[0]+design["pulse_duration_s"]
    scale=np.maximum(abs(x).max(0),1e-6)
    late_rel=np.max(abs(y[last]-x[last]),axis=0)/scale
    global_fail={key:[dict(index=i,name=str(control[0]["columns"][i]),late_max_pct=float(100*late_rel[i]))
                      for i in ids if late_rel[i]>.001] for key,ids in groups.items()}
    a=reconstructed(x,cfg,tree,lumen)
    b=reconstructed(y,cfg,tree,lumen)
    late_recon=np.max(abs(b[last]-a[last]),axis=0)/np.maximum(abs(a).max(0),1e-6)
    records={}
    index=design["direct_indices"]+design["additional_indices"]
    for i in index:
        name=str(control[0]["columns"][i])
        base=float(cfg["basal_ca_uM"]) if i in [0,134] else 0.
        records[name]=observer(t,x[:,i]+base,y[:,i]+base,last,pulse)
    for j,side in enumerate(design["capacity_compartments"]):
        records["capacity_"+side]=observer(t,cc[:,j],bc[:,j],last,pulse)
    primary=[str(control[0]["columns"][i]) for i in design["direct_indices"]]+["capacity_"+side for side in design["capacity_compartments"]]
    signal=any(records[k]["pulse_peak_abs"]>records[k]["noise_floor"] for k in primary)
    contracted=all(records[k]["returned"] for k in primary)
    return dict(delivered=signal,direct_return=contracted,primary_names=primary,observers=records,
                paired_global_failures=global_fail,paired_reconstructed_failures=np.flatnonzero(late_recon>.001).tolist(),
                group_max_final_hour_delta_pct={k:float(100*max(late_rel[v])) for k,v in groups.items()},
                passed=bool(signal and contracted and not any(global_fail.values()) and np.all(late_recon<=.001)))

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

pools=SimpleNamespace(metrics=metrics)
