"""[codex] 2026-12-11 · N17.3.3. Extended neuron adapter. No model import for planning."""
from dataclasses import replace, is_dataclass, asdict
from pathlib import Path
import json
import os
import sys

from calibration_core import Block, digest, require

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HOST = HERE.parent / "2026-11-30-fornasiero-model-integration/run_host.py"


def encode(x):
    if hasattr(x, "tolist"):
        return x.tolist()
    if is_dataclass(x):
        return asdict(x)
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x).__name__)


def save(path, obj):
    with path.open("x", encoding="utf-8") as f:
        json.dump(obj, f, default=encode, ensure_ascii=False, allow_nan=False, indent=1)
        f.write("\n")


def open_backend(folder, reg):
    """Only the explicit run command crosses this boundary."""
    require(not reg["missing_files"], "Missing model files: " + ", ".join(reg["missing_files"]))
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

    import numpy as np
    import scipy
    from model_contracts import load_module
    import research_model as model
    host = load_module(HOST, "_autocal_host_20261211")
    paths = set(HERE.glob("*.py")) | set(HERE.glob("*.json")) | {HOST}
    for m in reg["mechanisms"].values():
        paths.update(HERE / p for p in m.get("files", []))
        # A Markdown section identifies evidence inside a file, not a filesystem suffix.
        paths.update(ROOT / (p.split("#", 1)[0] if ".md#" in p else p)
                     for p in m.get("references", []))
    for mod in list(sys.modules.values()):
        src = getattr(mod, "__file__", None)
        if src and src.endswith(".py") and Path(src).resolve().is_relative_to(ROOT):
            paths.add(Path(src).resolve())
    require(all(p.resolve().is_relative_to(ROOT) for p in paths), "Expected project-local references")
    save(folder/"environment.json", dict(python=sys.version, numpy=np.__version__,
         scipy=scipy.__version__, profile_revision=model.REVISION,
         sources={p.relative_to(ROOT).as_posix(): digest(p) for p in sorted(paths)}))
    return Extended(folder, host, model)


def set_field(parent, keys, value):
    k, *tail = keys
    if is_dataclass(parent):
        require(hasattr(parent, k), "Unknown host field " + k)
        return replace(parent, **{k: set_field(getattr(parent, k), tail, value) if tail else value})
    require(isinstance(parent, dict) and k in parent, "Unknown option " + k)
    return dict(parent, **{k: set_field(parent[k], tail, value) if tail else value})


def inputs(host, start, end, params, phase):
    import numpy as np
    v = dict(params)
    require(not (v.keys() & phase.get("inputs", {}).keys()), "Phase shadows calibration parameter")
    v.update(phase.get("inputs", {}))
    opening = v.pop("ampa_open", 0.)
    activity = v.pop("adar2_activity", 1.)
    require(0. <= activity <= 1. and 0. <= opening <= 1., "Invalid ADAR2 or AMPA fraction")
    block = v.pop("calpain_block", 0.)
    require(0. <= block <= 1., "Invalid calpain blockade")
    boundary=v.pop('adar2_withdrawal_s',None)
    if boundary is None:
        sg = host.rt.rt.r.schedule([(start, end, opening, activity, block)])
    else:
        require(start<boundary<end and 'override.adar2_parameters' in v and
                not set(v).difference({'kv7_g_nS','override.adar2_parameters','override.mapping_family',
                                      'adar2_feedback','fragment_seed','qr_rescue','override.rest_start_closure'}),
                'Invalid ADAR2 continuation comparison')
        sg=host.rt.rt.r.schedule([(start,boundary,opening,activity,block),(boundary,end,opening,1.,block)])
    base = host.options(sg, True)
    if "pharmacology" in v:
        base["pharmacology"] = v.pop("pharmacology")
    current = v.pop("current_pA", 0.)
    if current:
        branch = base["branched_transport_parameters"]
        ref = dict(branch.electrical_reference)
        ref.pop("injection_protocol")
        base["branched_transport_parameters"] = replace(branch, electrical_reference=ref)
        base["electrical_schedule"] = np.column_stack((sg[:, :2], np.full(len(sg), current), np.zeros(len(sg))))
        patch = {k: base[k] for k in ("branched_transport_parameters","electrical_schedule")}
        base.update(host.api._branched28.current_protocol(patch, mode="absolute_pA"))
    if base.get("absolute_kcnq_parameters") is None:
        base["absolute_kcnq_parameters"] = host.api.AbsoluteKCNQParameters()
    overrides = dict(kcnq2_kv7=dict(effective_g_nS=v.pop("kv7_g_nS"),
                                   source=v.pop("splice", "native"), gate=v.pop("gate", "original"),
                                   slow_fraction=v.pop("slow_fraction", None),
                                   wt_retention_gain=v.pop("retention", None)))
    for field, schedule in [("tardbp", "tardbp_transcription_schedule"),
                            ("delivery", "stmn2_delivery_schedule"), ("feedback", "calpain_feedback_schedule"),
                            ("rescue", "unc13a_rescue_schedule"),
                            ("nap_open", "nap_open_schedule"), ("h_open", "h_open_schedule"),
                            ("soma_kcc2_fraction", "soma_kcc2_fraction_schedule")]:
        if field in v:
            overrides[schedule] = np.array([[start, end, v.pop(field)]], float)
    for control in ("adar2_feedback", "fragment_seed", "qr_rescue"):
        if control in v:
            overrides[control+"_schedule"] = np.column_stack((sg[:, :2],np.full(len(sg),v.pop(control),dtype=float)))
    if "gaba_open" in v or "nmda_open" in v:
        ligand=np.array([[start,end,v.pop("gaba_open",0.),v.pop("nmda_open",0.)]],float)
        if not np.isfinite(ligand).all() or np.any((ligand[:,2:]<0.) | (ligand[:,2:]>1.)):
            raise ValueError("Ligand openings must lie in [0,1]")
        overrides["rna_ligand_schedule"]=ligand
    for name, value in v.items():
        scope, *parts = name.split(".")
        require(parts and all(parts), "Unknown input " + name)
        if scope == "base":
            base = set_field(base, parts, value)
        elif scope == "override":
            obj = overrides
            for key in parts[:-1]:
                obj = obj.setdefault(key, {})
            require(parts[-1] not in obj, "Duplicate override " + name)
            obj[parts[-1]] = value  # forwarded to the model's own parameter validators
        else:
            raise ValueError("Unknown input " + name)
    if overrides.pop('frozen_p5',False):
        from joint_start import apply_reference_profile
        import json
        verified=json.loads((HERE/'checked_gradients.json').read_bytes())
        require(verified['passed_both'] is True and verified['profile']=='extended_WT20_2_K4_gradients_20261216','P0 required')
        base['atp_allocation']=verified['allocation']
        base['molecular_origin']=verified['molecular']
        base['shared_redox_parameters']=apply_reference_profile(base['shared_redox_parameters'],verified['energy'])
    return sg, base, overrides


def extract(r, key):
    import numpy as np
    if key == "mn013.r2_error":
        import mn013_r2_check as r2check
        return [r2check.run()["max_error"]]
    if key == "pharmacology.targets_error":
        import pharmacology_targets_check
        return [pharmacology_targets_check.integration_controls()]
    if key == "pharmacology.input_error":
        import pharmacology_check
        return [pharmacology_check.run()["max_error"]]
    if key.startswith("nav_inactivation."):
        from model_contracts import load_module
        nav = load_module(HERE / "nav_inactivation.py", "_k7_nav_inactivation")
        return nav.calibration_signal(r, key)
    if key == "stmn2_contacts.transition_error":
        from stmn2_contacts import transition_error
        return [transition_error()]
    if key == "stmn2_regrowth.reference_error":
        from stmn2_regrowth import reference_error
        return [reference_error()]
    if key == "muscle.ion_endpoint_max_relative":
        return [r["muscle"]["ion_endpoint_max_relative"]]
    if key.startswith("astrocyte."):
        a=r["astrocyte_observation"]
        if key=="astrocyte.transfer_ratio":return [a["balance_ratio"]]
        if key=="astrocyte.inventory":return [max(a["response"][p]["summary"]["relative_inventory"] for p in ("soma","process"))]
        if key=="astrocyte.tracking":return [max(a["response"][p]["summary"]["max_tracking_error_mM"] for p in ("soma","process"))]
    if key == "axial_charge.max_ratio":
        from test_axial_charge import synthetic
        return [synthetic()["max_ratio"]]
    if key == "spikes":
        t = r["time_s"]
        a = np.asarray(r["spike_times_s"]["soma"], float)
        require(a.ndim == 1 and np.isfinite(a).all() and (np.diff(a) >= 0).all()
                and (a >= t[0]-1e-8).all() and (a <= t[-1]+1e-8).all(), "Invalid soma events")
        return [int(np.count_nonzero((a > t[0]) & (a <= t[-1])))]
    scope, _, path = key.partition(".")
    if scope in ("link", "state"):
        obj = r if scope == "state" else r["research_links_observation"]
        names = list(obj["columns"])
        require(names.count(path) == 1, "Missing or ambiguous column " + key)
        data = obj["state"][:, names.index(path)]
    else:
        data = r
        for part in (path if scope == "out" else key).split("."):
            data = data[int(part)] if part.isdigit() else data[part]
    a = np.asarray(data, float)
    require(a.shape == np.shape(r["time_s"]) and np.isfinite(a).all(), "Bad trajectory " + key)
    return a.tolist()


def audit(r, cp, start, end, revision):
    import numpy as np
    t, z, final = r["time_s"], r["state"], r["checkpoint"]
    profile = r["research_profile"]
    require(profile["name"] == "extended" and profile["revision"] == revision, "Profile mismatch")
    # Native vesicle release has two states at one physical instant.
    dt=np.diff(t)
    jumps=t[1:][dt==0]
    release_times=[event["time_s"] for event in r.get("release_events",[])]
    require(len(np.unique(jumps))==len(jumps) and np.isin(jumps,release_times).all(),
            "Unexpected repeated time outside a terminal release")
    require(t.ndim == 1 and len(t) >= 2 and np.isfinite(t).all() and (dt >= 0).all()
            and abs(t[0]-start) <= 1e-8 and abs(t[-1]-end) <= 1e-8, "Time grid or endpoints")
    require(final["fingerprint"] and abs(final["time_s"]-end) <= 1e-8, "Invalid checkpoint")
    for obj, key in [(r, None), (r["research_links_observation"], "research_links_v1")]:
        state = obj["state"]
        require(state.shape == (len(t), len(obj["columns"])) and np.isfinite(state).all(), "Invalid state")
        for saved, pos in [(final, -1), (cp, 0)]:
            if saved is None:
                continue
            snap = saved[key] if key else saved
            require(not key or list(snap["columns"]) == list(obj["columns"]), "Link layout changed")
            require(state[pos].shape == np.shape(snap["state"]) and np.allclose(
                state[pos], snap["state"], rtol=1e-12, atol=1e-9), "Checkpoint discontinuity")
    checks = r["checks"]
    errors = [abs(float(v)) for k, v in checks.items() if k != "minimum_state"]
    require(errors and np.isfinite(errors).all() and np.isfinite(checks["minimum_state"])
            and checks["minimum_state"] >= -1.e-7 and max(errors) <= 5.e-5, "Native checks failed")
    require(r["branched_balance_validation"]["status"] == "pass", "Branched balances failed")
    return dict(passed=True, samples=len(t), states=z.shape[1], fingerprint=final["fingerprint"],
                minimum_state=float(checks["minimum_state"]), max_error=max(errors))


class Extended:
    def __init__(self, folder, host, model):
        self.folder, self.host, self.model = folder, host, model

    def __call__(self, tag, phase, params, cp, requested):
        import numpy as np
        path = self.folder / tag
        path.mkdir()
        start = float(cp["time_s"]) if cp is not None else 0.
        end = start + phase["duration_s"]
        sg, base, overrides = inputs(self.host, start, end, params, phase)
        solver = dict(output_step_s=phase["sample_s"], max_step_s=phase["max_step_s"], rtol=1e-8,
                      atol=1e-10, solver_method="BDF", solver_sparse_jacobian=True,
                      center_solver_coordinates=True, retain_dense_solver_output=False)
        if any(k.startswith("astrocyte.") for k in requested):
            solver["astrocyte_readout"]="SV"
        save(path/"protocol.json", dict(phase=phase, options=params, segments=sg, solver=solver,
                                              overrides=overrides, current=base["electrical_schedule"]))
        if any(key.startswith("out.atad3a_observation.") for key in requested):
            # The ATAD3A card uses the independent a_direct start only.
            if cp is not None:
                raise ValueError("ATAD3A continuation needs an explicit observer checkpoint")
            base = dict(base, atad3a=True)
        r = self.model.run_integrated_neuron(sg, **base, **solver, checkpoint=cp,
                                              model_profile="extended", profile_overrides=overrides)
        save(path/"checks.json", dict(native=r["checks"], balance=r["branched_balance_validation"],
                                            profile=r["research_profile"]))
        check = audit(r, cp, start, end, self.model.REVISION)
        if "atad3a_observation" in r:
            observer = r["atad3a_observation"]
            save(path/"atad3a_checkpoint.json", observer["checkpoint"])
            check["atad3a"] = observer["checks"]
        if "astrocyte_observation" in r:
            obs=r["astrocyte_observation"]
            save(path/"astrocyte.json",{k:v for k,v in obs.items() if k not in ("time_s","values","response")})
            np.savez_compressed(path/"astrocyte.npz",time_s=obs["time_s"],values=obs["values"],
                soma=obs["response"]["soma"]["trace"],process=obs["response"]["process"]["trace"])
        save(path/"checkpoint.json", r["checkpoint"])
        save(path/"config.json", r["config"])
        link = r["research_links_observation"]
        np.savez_compressed(path/"trace.npz", time_s=r["time_s"], state=r["state"],
                            columns=np.asarray(r["columns"]), links=link["state"],
                            link_columns=np.asarray(link["columns"]), spikes_s=r["spike_times_s"]["soma"])
        if any(k.startswith(("out.muscle.", "muscle.")) for k in requested):
            # Calibration phases are separate experiments, starting at muscle rest.
            r["muscle"] = self.model.muscle_observation(r, fresh_window=True)
            save(path/"muscle.json", r["muscle"])
        signals = {key: extract(r, key) for key in sorted(requested)}
        if phase['duration_s']==21600:
            import rest_windows as windows
            import json
            rows=json.loads((HERE/'rest_program.json').read_bytes())['signals']
            signals['p5_window']=dict(time_s=list(map(float,r['time_s'])),spikes=extract(r,'spikes')[0],
                                      signals=windows.signal_series(rows,lambda k:extract(r,k)))
        save(path/"signals.json", signals)
        return Block(signals, r["checkpoint"], check)
