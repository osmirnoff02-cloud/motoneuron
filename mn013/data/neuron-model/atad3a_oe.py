"""ATAD3A, N12.1.2/N12.2.2. Matched overexpression contrast only. GPT-6, 2026-12-18.

Use effective half-lives of the same RNA population under both conditions.
Never pass a protein half-life, a pool size or the core's rna_half_h here.
The observation is local and need not be distributed with the model.
"""
import json
import math
from pathlib import Path


def _positive(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0:
        raise ValueError("Expected a finite positive value")
    return x


def half_life_ratio(*, TDP43_OE, GFP_OE):
    """Both estimates must use the same time unit, which cancels here."""
    return _positive(_positive(TDP43_OE) / _positive(GFP_OE))


def reference(observation):
    """Dimensionless targets. The interval uses the reported log-scale SE, unadjusted."""
    if (observation["contrast"] != "TDP43_OE/GFP_OE" or observation["cells"] != "motor neurons"
            or observation["endpoint"] != "half_life" or observation["fit"] is not False):
        raise ValueError("Expected a comparison-only motor-neuron OE half-life observation")
    row = observation["summary"]
    if row["gene"] != "ATAD3A":
        raise ValueError("Expected ATAD3A")
    ratio = half_life_ratio(TDP43_OE=row["TDP43_OE"], GFP_OE=row["GFP_OE"])
    effect = row["log_effect_TDP43_OE_GFP_OE"]
    se = _positive(row["SE_TDP43_OE_GFP_OE"])
    if not math.isclose(math.log(ratio), effect, abs_tol=5e-6):
        raise ValueError("Check log scale, rounding and contrast direction")
    return dict(no_effect=1.0, reported=ratio, first_order_decay_ratio=1.0 / ratio,
                approximate_ci95=tuple(math.exp(effect + z * se) for z in (-1.96, 1.96)),
                padj=row["padj_TDP43_OE_GFP_OE"], fit=False)


def compare(observation, *, TDP43_OE, GFP_OE):
    """Compare predicted effective half-lives. No likelihood or parameter fitting."""
    target = reference(observation)
    pred = half_life_ratio(TDP43_OE=TDP43_OE, GFP_OE=GFP_OE)
    return dict(target, predicted=pred, log_residual=math.log(pred) - math.log(target["reported"]))


def _turnover_time(run, window_s=None):
    """RNA exposure / losses in a single R2.2 window. Nuclear decay is zero in R2.2."""
    import numpy as np

    out = run["atad3a_observation"]
    if out["version"] != "ATAD3A-R2.2":
        raise ValueError("Check RNA loss channels for this model version")
    t = np.asarray(run["time_s"], dtype=float)
    if t.ndim != 1 or t.size < 2 or not np.isfinite(t).all() or t[-1] <= t[0]:
        raise ValueError("Invalid R2.2 observation window")
    dt = np.diff(t)
    if np.any(dt < 0):
        raise ValueError("Time reversed")
    rna, common, specific = (np.asarray(out["signals"][k], dtype=float)
                             for k in ("RNA", "common_loss", "specific_loss"))
    for v in (rna, common, specific):
        if v.shape != t.shape or not np.isfinite(v).all() or np.any(np.diff(v)[dt == 0] != 0):
            raise ValueError("Inconsistent RNA samples")
    if np.any(rna <= 0) or np.any(np.diff(common) < 0) or np.any(np.diff(specific) < 0):
        raise ValueError("Invalid RNA pool or loss counters")
    if window_s is not None:
        a, b = window_s
        if not a < b or not np.any(t == a) or not np.any(t == b):
            raise ValueError("Need both 4sU sampling times in host seconds")
        keep = (t >= a) & (t <= b)
        t, rna, common, specific = (v[keep] for v in (t, rna, common, specific))
        dt = np.diff(t)
    # Subtract prehistory on restart. Synthesis and internal transfers are excluded.
    loss = (common[-1] - common[0]) + (specific[-1] - specific[0])
    exposure = np.sum(dt * (rna[:-1] + rna[1:]) / 2)
    return float(t[-1] - t[0]), _positive(float(exposure)) / _positive(float(loss))


def compare_r22(observation, *, TDP43_OE, GFP_OE):
    """Descriptive turnover proxy for two user-matched runs, never a SLAM-seq fit.

    For single exponential turnover the common ln(2) cancels. Multi-pool turnover
    need not equal the measured half-life of a labelled RNA cohort.
    """
    t, exp = _turnover_time(TDP43_OE)
    u, ctrl = _turnover_time(GFP_OE)
    if not math.isclose(t, u, rel_tol=1e-12):
        raise ValueError("OE windows have different durations")
    result = compare(observation, TDP43_OE=exp, GFP_OE=ctrl)
    return dict(result, proxy="R2.2 RNA exposure / cumulative losses", window_s=t)


def protocol_reference(observation):
    """Local 4sU benchmark. A limit on inference never clamps a simulated state."""
    target = reference(observation)
    expected = dict(id="Barmada_MN_SLAM", analyte="ATAD3A RNA", time_unit="h",
                    time_points_unit="min", time_origin="4sU application",
                    construct="TDP43-EGFP", localization_measured=False)
    if any(observation.get(key) != v for key, v in expected.items()):
        raise ValueError("Expected the matched 4sU RNA comparison")
    if any(observation[key] is not None for key in
           ("nuclear_tdp43", "cytoplasmic_tdp43", "tdp43_protein_fold_change")):
        raise ValueError("No compartment or protein dose was measured")
    cap = _positive(observation["upper_fit_limit"])
    times = [_positive(v) / 60. for v in observation["time_points"]]
    if len(times) != 2 or not times[0] < times[1]:
        raise ValueError("Expected two increasing sampling times")
    row = observation["summary"]
    arms = {}
    for key in ("GFP_OE", "TDP43_OE"):
        half = _positive(row[key])
        lo, hi = (_positive(row[key + "_CI_" + side]) for side in ("low", "high"))
        if not lo <= half <= hi <= cap:
            raise ValueError("Invalid half-life interval or wrong reporting ceiling")
        arms[key] = dict(half_life_h=half, interval_h=[lo, hi], upper_at_limit=hi == cap,
                         first_order_equivalent_per_h=math.log(2.)/half)
    return dict(target, arms=arms, time_after_4su_h=times, reporting_limit_h=cap,
                replicates_reported=observation["replicates_reported"],
                construct=observation["construct"], analyte=observation["analyte"],
                approx_expression_ratio_rna_seq=observation["tdp43_fold_change"],
                localization_measured=False, localization_prior=observation["localization_prior"],
                significant=row["significant_TDP43_effect"], p=row["p_TDP43_OE_GFP_OE"],
                host_effect=False, use="external total-RNA comparison only")


def compare_4su(observation, *, TDP43_OE, GFP_OE, label_start_s):
    """User-matched OE pair only. Compare turnover between actual sampling times.

    Input time is in seconds on a common clock. This does not infer labelling
    efficiency, fit a pulse-chase model or treat 48 hours as a kinetic bound.
    """
    target = protocol_reference(observation)
    if isinstance(label_start_s, bool) or not math.isfinite(label_start_s) or label_start_s < 0.:
        raise ValueError("Expected a nonnegative 4sU time origin in seconds")
    window = [label_start_s + t*3600. for t in target["time_after_4su_h"]]
    model_h = {}
    for key, run in (("TDP43_OE", TDP43_OE), ("GFP_OE", GFP_OE)):
        _, residence_s = _turnover_time(run, window)
        model_h[key] = _positive(math.log(2.) * residence_s / 3600.)
    limited = {k: h >= target["reporting_limit_h"] for k, h in model_h.items()}
    ratio = half_life_ratio(**model_h)
    return dict(target, proxy="R2.2 total RNA exposure / losses times ln(2)",
                window_s=window, model_equivalent_h=model_h, model_at_or_above_limit=limited,
                predicted=ratio, log_residual=None if any(limited.values()) else
                math.log(ratio) - math.log(target["reported"]))


def local_observation():
    from hashlib import sha256
    path = Path(__file__).resolve().parents[3] / 'MN01.1-ATAD3A-local.json'
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != '12518f53835fed1ee94b29f7238e944dcde0d401469e6a9e5fd51405ca2dfda1':
        raise ValueError('Wrong MN01.1 local RNA reference')
    return json.loads(raw)


def atad3a_oe_reference():
    return protocol_reference(local_observation())


def compare_atad3a_oe(*, TDP43_OE, GFP_OE, label_start_s):
    return compare_4su(local_observation(), TDP43_OE=TDP43_OE, GFP_OE=GFP_OE,
                        label_start_s=label_start_s)
