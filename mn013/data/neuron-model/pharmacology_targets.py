"""[codex] PH2, 2026-12-23. Functional endpoints, with explicit conditional transfers.

No drug potencies or isoform shares are supplied. The host loads this adapter from
the PH2 build only. It never imports, initializes, or steps the neuron.
"""
from dataclasses import replace
from math import isfinite
import json

REVISION = "MN01.3-PH2"
RNA = {name: i for i, name in enumerate(
    "GABRA1 GABRA2 GABRB2 GRIN2A FXYD7 EIF3E DNM1 CLTC ACTN1 ACTN2 ACTN4".split())}
HH = {"NaV.fast": 0, "K.delayed": 3, "K.slow_background": 12}
FEEDBACK = {"VGCC": 2, "SK": 3}
ISO = ("CAPN1", "CAPN2")
G2 = {"astro.Kir4.1": "f_kir", "astro.NaK": "f_nka",
      "astro.SLC1A2": "f_glt", "astro.SLC1A3": "f_glast", "astro.GLUL": "f_gs",
      "astro.gap": "f_gap", "astro.Kir_neighbor": "f_kir_s", "astro.NaK_neighbor": "f_nka_s",
      "astro.MCT": "f_mct", "astro.glucose": "f_glc", "astro.GSH_synthesis": "f_cys"}
MUSCLE = "muscle.nAChR"
RESCUE = "eIF2B.ISR_rescue"
MOTION = "mitochondria.motile_fraction"
OX = "redox.H2O2_input"
EXTRA = ("PMCA.activity", "local.peptide_hydrolysis", *RNA, *HH, *FEEDBACK, *ISO, RESCUE, MOTION, OX, *G2, MUSCLE)
# Allowed *measured output* of a perturbation. These are NOT assignments of
# molecular mechanism or a conversion from target engagement to a response.
BRIDGES = {
    "SOD1": (OX,),
    "CHMP7": ("NPC.facilitated", "NPC.passive_TDP", "NPC.passive_Ran", "NPC.passive_competitor"),
    "HDAC6": (MOTION, "autophagosome.retrograde", "lysosome.retrograde", "lysosome.anterograde"),
    "Miro1": (MOTION,), "RHOT1": (MOTION,),
    "eIF2B": (RESCUE, "translation.initiation"),
    "HSPA8": ("vesicle.uncoating",),
    "TRPML1": ("lysosome.Fe_export", "autophagosome.LE_fusion"), "MCOLN1": ("lysosome.Fe_export", "autophagosome.LE_fusion"),
    "MMP9": ("vesicle.fusion", MUSCLE),
    "ATP2B2": ("PMCA.activity",), "PMCA2": ("PMCA.activity",),
    "CLU": ("TDP43.capture", "lysosome.activity"),
    "PRNP": ("NMDA.open", "AMPA.capacity"),
    "KCNQ2": ("Kv7.Vhalf", "Kv7.g", "Kv7.tau_on", "Kv7.tau_off", "Kv7.slope"),
    "KCNQ3": ("Kv7.Vhalf", "Kv7.g", "Kv7.tau_on", "Kv7.tau_off", "Kv7.slope"),
    "CACNA1C": ("CaV1.2",), "KCNN": ("SK",),
    "KCNJ10": ("astro.Kir4.1", "astro.Kir_neighbor"), "CHRNA1": (MUSCLE,),
    "GCN2.inhibitor": ("GCN2",), "RQC.proteolysis": ("local.peptide_hydrolysis",),
}


def register(ph):
    for key in EXTRA:
        if key in ph.ROUTES:
            raise ValueError("Duplicate PH2 key " + key)
        mode = "rescue" if key == RESCUE else "positive" if key == "local.peptide_hydrolysis" else "scale"
        bound = 1. if key in ISO or key == RESCUE else None
        ph.ROUTES[key] = ph.Route("ph2", key, mode, bound)
    if any(k not in ph.ROUTES for choices in BRIDGES.values() for k in choices):
        raise ValueError("Missing downstream endpoint")
    for key in (*EXTRA, *BRIDGES):
        ph.UNAVAILABLE.pop(key, None)


def _separate(seen, group, reason):
    if len(set(group) & seen) > 1:
        raise ValueError("Overlapping pharmacology: " + reason)


def compile_inputs(ph, segments, options, records, *, muscle=False, astro=False):
    """Require explicit effect selection and provenance for indirect targets."""
    if not isinstance(records, list):
        raise ValueError("Expected list of PH2 records")
    original = json.dumps(records, allow_nan=False, sort_keys=True, separators=(",", ":"))
    normalized, decisions, shares, seen = [], [], {}, set()
    for row in json.loads(original):
        if not isinstance(row, dict):
            raise ValueError("Missing pharmacology record")
        name = ph._text(row.get("target"))
        mapped = name
        transfer = None
        if name in BRIDGES:
            transfer = row.pop("transfer", None)
            ph._fields(transfer, "endpoint system source")
            for v in transfer.values():
                ph._text(v)
            mapped = transfer["endpoint"]
            if mapped not in BRIDGES[name]:
                raise ValueError("Curve must describe the linked functional endpoint for " + name)
            if name in ("MMP9", "CLU", "PRNP") and row.get("status") != "measured":
                raise ValueError("Evidence-only target requires a measured downstream effect")
            row["target"] = mapped
        if mapped in ISO:
            fraction = ph._num(row.pop("activity_share", None), "baseline calpain activity fraction", True)
            shares[mapped] = fraction
            ph._text(row.pop("share_source", None))
        if mapped in G2 and not astro:
            raise ValueError("G2 needs an explicit S, SV or SM observer")
        if mapped == MUSCLE and not muscle:
            raise ValueError("Muscle endpoint requires muscle_readout")
        normalized.append(row)
        seen.add(mapped)
        decisions.append(dict(target=name, endpoint=mapped, transfer=transfer))
    if sum(shares.values()) > 1. or (shares and "calpain" in seen):
        raise ValueError("Invalid combined calpain allocation")
    _separate(seen, ("VGCC", "CaV1.2"), "whole and partial VGCC")
    _separate(seen, (RESCUE, "translation.initiation"), "total initiation and ISR rescue")
    _separate(seen, ("NaK.pump", "ATP1A3"), "pump and alpha3")
    if "K.slow_background" in seen and any(x.startswith("Kv7.") for x in seen):
        raise ValueError("Specify residual slow K and Kv7 in separate arms")
    sg, out, log = ph.prepare(segments, options, normalized)
    dyn = out.get("_pharm_dynamic", {})
    by_key = {x["target"]: x for x in log["effects"]}
    if shares:
        if any(v > 1. for v in sg[:,3]):
            raise ValueError("Invalid baseline calpain block")
        for i, before in enumerate(sg[:, 3]):
            block = sum(w * (1.-by_key[k]["response"][i]) for k,w in shares.items())
            if block:
                sg[i, 3] = before + (1.-before)*block
        for key in shares:
            dyn.pop(key, None)
        log["combined_calpain_block"] = sg[:, 3].tolist()
    observers = {}
    for key in sorted(seen.intersection({*G2, MUSCLE})):
        values = by_key[key]["response"]
        if len(set(values)) != 1:
            raise ValueError("PH2 observers accept constant effects in one observation only")
        observers[key] = values[0]
        dyn.pop(key, None)
    if not dyn:
        out.pop("_pharm_dynamic", None)
    import hashlib
    log.update(revision=REVISION, submitted=json.loads(original),
               submitted_sha256=hashlib.sha256(original.encode()).hexdigest(),
               mapping=decisions, observer_effects=observers)
    return sg, out, log


def _scaled(array, fields, changes, i):
    if not fields.keys() & changes.keys():
        return array
    if array is None:
        raise ValueError("Missing native response vector")
    result = array.copy()
    for name, slot in fields.items():
        if name in changes:
            value = float(array[slot]) * changes[name][i]
            if not isfinite(value) or value < 0:
                raise ValueError(name)
            result[slot] = value
    return result


def interval(baseline, changes, i):
    """Always rescale the untreated context, including at zero exposure."""
    ctx, rna, shared = baseline
    pairs = list(ctx)
    if "PMCA.activity" in changes:
        for k in (16, 18):
            pairs[k] = ctx[k] * changes["PMCA.activity"][i]
            if not isfinite(pairs[k]):
                raise ValueError("PMCA activity overflow")
    pairs[36] = _scaled(ctx[36], HH, changes, i)
    pairs[40] = _scaled(ctx[40], FEEDBACK, changes, i)
    rna = _scaled(rna, RNA, changes, i)
    if OX in changes and shared is None:
        raise ValueError("Shared redox is disabled")
    if MOTION in changes:
        shared = motility(shared, changes[MOTION][i])
    rescue = changes[RESCUE][i] if RESCUE in changes else 0.
    return tuple(pairs), rna, shared, rescue


def motility(shared, factor):
    """Scale mobile mitochondrial fraction without retuning equilibrium fluxes."""
    if shared is None:
        raise ValueError("Mitochondrial context disabled")
    seq = list(shared)
    idx, = [i for i, item in enumerate(seq) if isinstance(item, dict)
            and "compiled_parameters" in item and "p" in item and "enabled" in item]
    mc = seq[idx]
    if not mc["enabled"]:
        raise ValueError("Mitochondrial transport disabled")
    pack, ref = mc["compiled_parameters"]
    value = mc["p"].motile_fraction * factor
    if not 0. <= value <= 1.:
        raise ValueError("Mitochondrial motile fraction outside [0,1]")
    seq[idx] = dict(mc, p=replace(mc["p"], motile_fraction=value),
                    compiled_parameters=(pack._replace(motile_fraction=value), ref))
    return tuple(seq)


def translation_view(z, rescue, p0):
    if rescue == 0.:
        return z
    view = z.copy()
    view[533] = p0 + (min(1., max(0., z[533])) - p0) * (1.-rescue)
    return view
