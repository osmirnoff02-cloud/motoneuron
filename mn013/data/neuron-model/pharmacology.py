"""[codex] MN01.3 PH1. Explicit functional pharmacodynamics on the MN01.2 input surfaces.

C is free at the stated site. The caller supplies the endpoint, exposure, evidence
and response. No inference from structure, dose in medium, binding or search score.
No parameter estimates are installed by this module.
"""
from dataclasses import dataclass, asdict
from pathlib import Path
from math import exp, log, isfinite
import hashlib
import json

REVISION = "MN01.3-PH2"
HERE = Path(__file__).resolve().parent
UNITS = {"M": 1e6, "mM": 1e3, "uM": 1., "µM": 1., "μM": 1., "nM": .001, "pM": 1.e-6}


@dataclass(frozen=True)
class Route:
    owner: str
    field: object
    mode: str = "scale"
    ceiling: float | None = 1.


# Tuples follow the ORIGINAL order within each schedule (excluding the clock).
# None indicates a challenge or external input, not a pharmacological control.
SCHEDULES = {}


def _group(owner, names, baseline=None, maximum=1.):
    fields = names.split()
    defaults = tuple(baseline if baseline is not None else [1.] * len(fields))
    limits = tuple(maximum if isinstance(maximum, list) else [maximum] * len(fields))
    if len(fields) != len(defaults) or len(fields) != len(limits):
        raise RuntimeError(owner)
    SCHEDULES[owner] = tuple(fields), defaults, limits


_group("energy_schedule", "OXPHOS glycolysis -", maximum=None)
_group("shared_redox_schedule", "- - NADPH.supply", maximum=None)
_group("rna_ligand_schedule", "GABAA.open NMDA.open", [0., 0.])
_group("glycine_schedule", "GlyR.conductance", [0.], None)
_group("nap_open_schedule", "NaP.open")
_group("h_open_schedule", "HCN.open")
_group("soma_kcc2_fraction_schedule", "KCC2.soma")
_group("stmn2_delivery_schedule", "STMN2.delivery")
_group("tardbp_transcription_schedule", "TARDBP.transcription")
_group("calpain_feedback_schedule", "calpain.NPC_feedback")
_group("adar2_feedback_schedule", "ADAR2.feedback")
_group("fragment_seed_schedule", "TDP43.fragment_seed")
_group("qr_rescue_schedule", "GluA2.QR_rescue", [0.])
_group("unc13a_rescue_schedule", "UNC13A.rescue", [0.])
_group("tdp_seeded_capture_schedule", "TDP43.capture TDP43.seed_fraction", [0., 1.], [None, 1.])
_group("nuclear_transport_schedule",
       "importin.binding - RCC1 RanGAP_RanBP NTF2.binding CAS.binding - - - "
       "- carrier.cargo carrier.empty_importin carrier.Ran_complex "
       "carrier.free_CAS_NTF2 carrier.empty_dimer", maximum=2.)
_group("rna_export_schedule", "UAP56.loading TREX2_NXF.handoff RNA.pore DDX19.release XPO1.loading "
       "ribosome.pore RP.binding RP.pore RP.transcription", maximum=2.)
_group("nuclear_schedule", "nuclear.import translation.initiation translation.elongation splicing")
_group("ribosome_schedule", "ribosome.join ribosome.recycle ribosome.rescue -", [1., 1., 1., 0.])
_group("biogenesis_schedule", "rRNA RP.synthesis ribosome.assembly ribosome.maturation "
       "RP.orphan RQC ribosome.retirement", maximum=2.)
_group("maturation_schedule", "late40 late60")
_group("shared_translation_schedule", "RP40.message RP60.message KCNQ2.WT_message KCNQ2.delta_message "
       "PKN.full_message PKN.207_message RNA5S", maximum=[100.] * 6 + [2.])
_group("substrate_schedule_input", "AA.supply tRNA.charging NDPK", maximum=2.)
_group("nuclear_recycling_schedule", "cytosolic.hydrolysis lysosome.hydrolysis lysosome.export "
       "GCN2 GADD34.GCN2 mTOR")
_group("isr_schedule", "- PERK GADD34.ISR", [0., 1., 1.])
_group("local_ribosome_schedule", "local.delivery local.late40 local.late60")
_group("local_translation_schedule", "local.message local.elongation local.AA_exchange local.G_exchange "
       "local.charging local.NDPK")
_group("local_mrna_schedule", "GAP43.production GAP43.departure GAP43.arrival GAP43.decay",
       maximum=[4., 4., 4., 2.])
_group("gap43_regrowth_schedule", "- regrowth.permissive GAP43.function", [0., 1., 1.], 2.)

_group("ribosome_maintenance_schedule", "- maintenance.exchange - maintenance.hydrolysis "
       "maintenance.export maintenance.RP_synthesis maintenance.orphan", [0., 1., 0., 1., 1., 0., 0.])
_group("ribosome_renewal_schedule", "renewal.production renewal.delivery renewal.RP")
_group("ribosome_surplus_schedule", "surplus.cleanup surplus.feedback")
_group("precursor_quality_schedule", "- - - precursor.recognition precursor.RNA_disposal "
       "precursor.protein_disposal precursor.orphan", [0., 0., 0., 1., 1., 1., 1.])
_group("rna_salvage_schedule", "RNA.supply RNA.cyto_hydrolysis RNA.lyso_hydrolysis "
       "RNA.lyso_export RNA.phosphorylation RNA.activation")

# Per-gene columns are generated from the same file as both native adapters.
RP_FILE = HERE.parent / "2026-11-03-individual-ribosomal-proteins/protein_inputs.json"
GENES = tuple(r["gene"] for r in json.loads(RP_FILE.read_bytes())["proteins"])
if len(GENES) != 80 or len(set(GENES)) != len(GENES):
    raise RuntimeError("Unexpected ribosomal protein order")
for name, kinds in (("rp_production_schedule", ("message", "elongation")),
                    ("rp_mrna_kinetics_schedule", ("transcription", "decay"))):
    _group(name, " ".join(f"RP.{g}.{k}" for k in kinds for g in GENES), maximum=None)

ORGANELLES = {
    "endolysosome_schedule": {
        "autophagosome.LE_fusion": "u_LE", "autophagosome.formation": "u_form",
        "autophagosome.retrograde": "u_ret_vac", "lysosome.retrograde": "u_ret_lys",
        "lysosome.anterograde": "u_ant_lys", "KCNQ2.LE_lys": "u_LE_lys",
        "dynamin.endocytosis": "u_dyn", "TMEM106B.synthesis": "synth_T"},
    "lysosome_schedule": {"lysosome.VATPase": "pump_support", "lysosome.leak": "leak_scale"}}

# These quantities feed the native derivatives. They must never reset the resting
# pump / leak closure, the initial gate values or the ATP reference under drug.
DYNAMIC = {
    "Kv7.Vhalf": "shift_mV", "Kv7.g": "conductance", "Kv7.tau_on": "on",
    "Kv7.tau_off": "off", "Kv7.slope": "slope",
    "CaV1.2": "ph_cav", "proteasome.association": "association_support",
    "proteasome.initiation": "initiation_support",
    "NaK.pump": "pump_effective_support", "ATP1A3": "alpha3_support",
    "mito.Ca_uptake": "uptake_support", "respiration": "respiratory_support",
    "proteasome": "proteasome_support", "proteasome.ATPase": "ATPase_support",
    "proteasome.processing": "processing_efficiency",
    "terminal.supply": "terminal_supply_support", "vesicle.filling": "filling_support",
    "vesicle.uncoating": "uncoating_support", "creatine": "creatine_support",
    "terminal.glycolysis": "glycolysis_support", "terminal.oxidative": "oxidative_support",
}
KIND = {"Kv7.Vhalf": "shift_mV", "Kv7.tau_on": "positive", "Kv7.tau_off": "positive",
        "Kv7.slope": "positive"}


def _index():
    result = {}
    main = ("AMPA.open calpain - PKN207.production PKN.cleavage Rab1 BORC lysosome.activity "
            "proteasome.TDP PKN.synthesis vesicle.fusion Fe.import endosome.Fe_export "
            "lysosome.Fe_export NCOA4.delivery ferroportin.export FTH1.axonal_RNA GPX4.catalysis "
            "GSH.supply - ADAR2 AMPA.capacity lysosome.acidification ferritin.proteolysis "
            "endosome.acidification NCOA4.synthesis HERC2 GPX4.protein ferroportin.protein "
            "- SERCA SOCE").split()
    for j, target in enumerate(main, 2):
        if target != "-":
            limit = 1. if j in (2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 22, 24, 25, 26) else None
            result[target] = Route("segments", j, "block" if j in (3, 5, 6) else "scale", limit)
    for owner, (names, _, limits) in SCHEDULES.items():
        for j, target in enumerate(names):
            if target == "-":
                continue
            if target in result:
                raise RuntimeError("Duplicate route " + target)
            mode = "rescue" if target in ("UNC13A.rescue", "GluA2.QR_rescue") else "scale"
            result[target] = Route(owner, j + 2, mode, limits[j])
    for owner, names in ORGANELLES.items():
        for target, k in names.items():
            result[target] = Route(owner, k, "scale", None)
    for target, k in DYNAMIC.items():
        result[target] = Route("dynamic", k, KIND.get(target, "scale"),
                               None if target.startswith("Kv7.") else 1.)
    for target, j in COUPLED.items():
        result[target] = Route("coupled_translation", j)
    for target, j in PORES.items():
        result[target] = Route("post_NPC", j)
    return result


COUPLED = {"RQC.split": 1, "RQC.release": 2, "ELAC1": 5, "TRNT1": 6, "ANKZF1.fraction": 7}
PORES = {"NPC.facilitated": 1, "NPC.passive_TDP": 7, "NPC.passive_Ran": 8,
         "NPC.passive_competitor": 9}


ROUTES = _index()
UNAVAILABLE = {
    "RQC.proteolysis": "Legacy RQC replaced by the position-resolved translation branch",
    "SOD1": "No SOD1-selective driver",
    "CHMP7": "Use a separately measured pore effect only",
    "HDAC6": "No selective link from HDAC6 engagement to transport",
    "TRPML1": "Lysosome proton leak cannot substitute for TRPML1 activity",
    "HSPA8": "Vesicle uncoating is not an HSPA8-specific readout",
    "DNM1": "Endosomal dynamin does not specify the presynaptic DNM1 isoform",
    "ATP2B2": "Calcium clearance does not identify PMCA2",
    "MMP9": "No selective driver in this host",
    "Miro1": "No explicit RHOT1 target in MN01.2",
    "eIF2B": "Downstream ISR is not an eIF2B activity measurement",
    "KCNQ2": "Select Kv7.Vhalf, Kv7.g, kinetics or a message endpoint explicitly",
    "CAPN1": "Effective calpain is not isoform selective",
    "CAPN2": "Effective calpain is not isoform selective",
    "GCN2.inhibitor": "Use measured functional GCN2 response, not compound class",
    "KD": "A binding constant alone supplies no functional action",
}


import sys
import pharmacology_targets as ph2
ph2.register(sys.modules[__name__])


def _num(x, name, positive=False):
    if type(x) not in (int, float) or not isfinite(x) or (positive and x <= 0):
        raise ValueError(f"Invalid {name}: {x!r}")
    return float(x)


def _fields(row, expected):
    if not isinstance(row, dict) or row.keys() != set(expected.split()):
        raise ValueError("Required fields: " + expected)


def _unit(u):
    if not isinstance(u, str) or u not in UNITS:
        raise ValueError("Expected concentration in M, mM, uM, nM or pM")
    return UNITS[u]


def _text(x):
    if not isinstance(x, str) or not x.strip():
        raise ValueError("Nonempty identifier or evidence required")
    return x


def occupancy(free, kd, *, unit, kd_unit):
    """Binding diagnostic only. No route from this value to the host."""
    c = _num(free, "free") * _unit(unit)
    k = _num(kd, "Kd", True) * _unit(kd_unit)
    if c < 0 or not isfinite(c) or not isfinite(k) or k <= 0:
        raise ValueError("Invalid concentration")
    return (c / k) / (1. + c / k) if c < k else 1. / (1. + k / c)


def _response(c, curve, route):
    kind = curve.get("kind") if isinstance(curve, dict) else None
    base = 0. if route.mode in ("shift_mV", "rescue") else 1.
    if kind in ("EC50", "IC50"):
        _fields(curve, "kind half unit hill asymptote")
        half = _num(curve["half"], "half", True) * _unit(curve["unit"])
        n = _num(curve["hill"], "hill", True)
        end = _num(curve["asymptote"], "asymptote")
        if not isfinite(half) or half <= 0:
            raise ValueError("Invalid converted half concentration")
        if kind == "IC50" and (base != 1 or not 0 <= end < 1):
            raise ValueError("IC50 requires reduced residual activity")
        if c == 0:
            value = base
        else:
            u = n * (log(c) - log(half))
            q = exp(-abs(u))
            w = (1. if u >= 0 else q) / (1. + q)
            value = (1. - w) * base + w * end
        values = [end, value]
    elif kind == "measured":
        _fields(curve, "kind unit points")
        points = curve["points"]
        scale = _unit(curve["unit"])
        if not isinstance(points, list) or len(points) < 2:
            raise ValueError("Include baseline and measured response")
        xy = []
        for p in points:
            if not isinstance(p, list) or len(p) != 2:
                raise ValueError("Expected [concentration, response]")
            x, y = _num(p[0], "C") * scale, _num(p[1], "response")
            if not isfinite(x) or (xy and x <= xy[-1][0]):
                raise ValueError("Concentrations must increase")
            xy.append((x, y))
        if xy[0] != (0., base) or not 0 <= c <= xy[-1][0]:
            raise ValueError("Wrong baseline or extrapolation")
        for (lo, a), (hi, b) in zip(xy, xy[1:]):
            if c <= hi:
                value = a + (b - a) * ((c - lo) / (hi - lo))
                break
        values = [p[1] for p in xy] + [value]
    else:
        raise ValueError("Expected functional EC50, IC50 or measured points")
    for v in values:
        if (not isfinite(v) or (route.mode != "shift_mV" and v < 0)
                or (route.mode == "positive" and v <= 0)
                or (route.mode in ("rescue", "block") and v > 1)
                or (route.owner == "ph2" and route.ceiling is not None and v > route.ceiling)):
            raise ValueError("Invalid response for endpoint")
    return value


def _exposure(free, scale, clock):
    if not isinstance(free, list) or not free:
        raise ValueError("Free site concentrations required")
    start = clock[0, 0]
    i = 0
    values = []
    for entry in free:
        if not isinstance(entry, list) or len(entry) != 3:
            raise ValueError("Expected [start_s, end_s, free]")
        a, b, c = [_num(v, "exposure") for v in entry]
        c *= scale
        if a != start or b <= a or c < 0 or not isfinite(c):
            raise ValueError("Noncontiguous or invalid exposure")
        while i < len(clock) and clock[i, 1] <= b:
            values.append(c)
            i += 1
        if not i or clock[i - 1, 1] != b:
            raise ValueError("Split the host segments at all exposure boundaries")
        start = b
    if i != len(clock):
        raise ValueError("Incomplete exposure")
    return values


def _apply(x, y, r):
    if not isfinite(x) or x < 0 or (r.ceiling is not None and x > r.ceiling):
        raise ValueError(f"Invalid control before treatment: {r}")
    if r.mode == "block":
        z = x if y == 1. else 1. - (1. - x) * y
    elif r.mode == "rescue":
        z = x + (1. - x) * y
    else:
        z = x * y
    if not isfinite(z) or z < 0 or (r.ceiling is not None and z > r.ceiling):
        raise ValueError(f"Control out of range: {r}")
    return z


def prepare(segments, options, drugs):
    """Compile a JSON array of endpoint records, without mutating host inputs."""
    import numpy as np
    sg = np.array(segments, dtype=float, copy=True)
    if (sg.ndim != 2 or sg.shape[1] != 34 or not len(sg) or not np.isfinite(sg).all()
            or (sg < 0).any() or (sg[:, 1] <= sg[:, 0]).any()
            or not np.array_equal(sg[1:, 0], sg[:-1, 1])):
        raise ValueError("Invalid MN01.2 segments")
    if not isinstance(drugs, list) or "_pharm_dynamic" in options:
        raise ValueError("Pass a list of functional curves")
    out, dynamic, seen, sites, rows, changed = dict(options), {}, set(), {}, [], set()
    clock = sg[:, :2]
    for item in drugs:
        _fields(item, "compound target site source status unit free curve")
        for k in ("compound", "target", "site", "source"):
            _text(item[k])
        if item["status"] not in ("scenario", "measured"):
            raise ValueError("Unknown evidence status")
        target = item["target"]
        if target in seen:
            raise ValueError("No interaction rule for repeated target " + target)
        seen.add(target)
        r = ROUTES.get(target)
        if r is None:
            raise ValueError(UNAVAILABLE.get(target, "Unmapped target " + target))
        c = _exposure(item["free"], _unit(item["unit"]), clock)
        site = item["compound"], item["site"]
        if sites.setdefault(site, c) != c:
            raise ValueError("Inconsistent free concentrations for one compound and site")
        y = [_response(v, item["curve"], r) for v in c]
        neutral = 0. if r.mode in ("shift_mV", "rescue") else 1.
        audit = dict(target=target, free_uM=c, response=y, route=asdict(r), changed=False)
        rows.append(audit)
        if all(v == neutral for v in y):
            continue
        owner, k = r.owner, r.field
        if owner == "ph2":
            if r.ceiling is not None and max(y) > r.ceiling:
                raise ValueError("Invalid response " + target)
            dynamic[target] = y
            audit["changed"] = True
            continue
        if owner in ("coupled_translation", "post_NPC"):
            if max(y) > 1.:
                raise ValueError("Unsupported gain for " + target)
            dynamic[target] = y
            audit["changed"] = True
            continue
        if owner == "dynamic":
            if r.ceiling is not None and max(y) > r.ceiling:
                raise ValueError("Unsupported gain for " + target)
            dynamic[k] = y
            audit["changed"] = True
            continue
        if owner in ORGANELLES:
            if owner not in changed:
                if out.get(owner) is not None:
                    raise ValueError("Overlapping organelle controls: " + owner)
                out[owner] = [dict(start_s=float(a), end_s=float(b), controls={}) for a, b in clock]
            for row, value in zip(out[owner], y):
                row["controls"][k] = _apply(1., value, r)
            audit["changed"] = True
        else:
            if owner == "segments":
                matrix = sg
            else:
                if owner not in changed:
                    _, default, _ = SCHEDULES[owner]
                    matrix = out.get(owner)
                    matrix = (np.column_stack((clock, np.tile(default, (len(sg), 1))))
                              if matrix is None else np.array(matrix, dtype=float, copy=True))
                    if (matrix.shape != (len(sg), len(default) + 2)
                            or not np.array_equal(matrix[:, :2], clock) or not np.isfinite(matrix).all()):
                        raise ValueError("Incompatible schedule: " + owner)
                    out[owner] = matrix
                matrix = out[owner]
            before = matrix[:, k].tolist()
            matrix[:, k] = [_apply(x, v, r) for x, v in zip(before, y)]
            after = matrix[:, k].tolist()
            audit.update(before=before, after=after, changed=before != after)
        changed.add(owner)
    if "nuclear_transport_schedule" in changed:
        mat = out["nuclear_transport_schedule"]
        if np.any((mat[:, 13] != 1.) & (mat[:, 16] != 1.)):
            raise ValueError("Empty importin and dimer controls overlap")
    if dynamic:
        out["_pharm_dynamic"] = dynamic
    payload = json.dumps(drugs, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sg, out, dict(revision=REVISION, inputs=json.loads(payload),
                         sha256=hashlib.sha256(payload.encode()).hexdigest(),
                         clock_s=clock.tolist(), effects=rows)


def dynamic_values(original, changes, i):
    """Evaluate against untreated values on EVERY interval, including washout."""
    from dataclasses import replace
    import numpy as np
    result = dict(original)
    for key, values in changes.items():
        if key in original:
            result[key] = original[key] * values[i]
    if not changes.keys() & {"shift_mV", "conductance", "on", "off", "slope"}:
        return result
    p = original["absolute_parameters"]
    if p is None or original["current_kp"] is None:
        raise ValueError("Kv7 response requires absolute Kv7 parameters")
    kp = original["current_kp"].copy()
    def get(k, default=1.):
        return changes[k][i] if k in changes else default
    kp[16] += get("shift_mV", 0.)
    kp[17] *= get("slope")
    updates = dict(g_total_nS=p.g_total_nS * get("conductance"))
    if p.gate_on_s is None:
        if get("on") != get("off"):
            raise ValueError("Paired opening/closing kinetics required for this Kv7 profile")
        kp[18] *= get("on")
    else:
        updates.update(gate_on_s=p.gate_on_s * get("on"), gate_off_s=p.gate_off_s * get("off"))
    if not np.isfinite(kp).all() or kp[17] == 0 or kp[18] <= 0:
        raise ValueError("Invalid Kv7 parameter")
    result["current_kp"] = kp
    result["absolute_parameters"] = replace(p, **updates)
    result["absolute_parameters"].validate()
    info = original["kv7_info"]
    if info is not None:
        slow = info["slow_off_s"] * get("off")
        if not isfinite(slow) or slow <= 0:
            raise ValueError("Invalid slow time")
        result["kv7_info"] = dict(info, slow_off_s=slow)
    return result
