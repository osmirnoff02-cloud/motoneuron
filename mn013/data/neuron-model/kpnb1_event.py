"""One KPNB1 removal at a checkpoint boundary, in cytoplasmic-equivalent µM."""
from math import isclose, isfinite

import numpy as np

KEY = "kpnb1_removal_v1"


def read(checkpoint):
    entry = (checkpoint or {}).get(KEY)
    if entry is None:
        return None
    if set(entry) != {"time_s", "remaining", "before_uM", "removed_uM"}:
        raise ValueError("Invalid KPNB1 event ledger")
    t, left, before, removed = (entry[k] for k in ("time_s", "remaining", "before_uM", "removed_uM"))
    if not (all(isfinite(v) for v in (t, left, before, removed)) and 0 <= t <= checkpoint["time_s"]
            and 0 <= left <= 1 and before >= 0 and removed >= 0
            and isclose(removed, before * (1-left), abs_tol=1e-12)):
        raise ValueError("Inconsistent KPNB1 event ledger")
    return dict(entry)


def apply(state, prior, event, time_s, config):
    """Return a fresh state on a new removal. A replay with the same identity is inert."""
    if event is None:
        return state, prior
    if set(event) != {"time_s", "remaining"}:
        raise ValueError("Expected KPNB1 event time_s and remaining")
    left, when = event["remaining"], event["time_s"]
    if (isinstance(left, bool) or not isfinite(left) or not 0 <= left <= 1 or not isfinite(when)):
        raise ValueError("Invalid KPNB1 intervention")
    if prior is not None:
        if when != prior["time_s"] or left != prior["remaining"]:
            raise ValueError("Conflicting second KPNB1 intervention")
        return state, prior
    if when != time_s:
        raise ValueError("KPNB1 removal must coincide with the start of continuation")
    y = np.array(state, dtype=float, copy=True)
    start, stop = config["nuclear_transport_offset"], config["RNA_export_offset"]
    n = y[start:stop]
    if len(n) not in (33, 37):
        raise ValueError("Unsupported NCT layout")
    _, nrp, rp, rib, *_ = config["RNA_export_layout"]
    proteins = y[stop+rp:stop+rib].reshape(nrp, 4)
    carriers = [4, 5, 6, 7, 8, 9, 10, 11] + ([35, 36] if len(n) == 37 else [])
    if np.any(n[carriers] < 0) or np.any(proteins[:, 1:3] < 0):
        raise ValueError("Negative KPNB1 pool before removal")
    before = n[carriers].sum() + proteins[:, 1:3].sum()
    for side in (0, 1):
        # Same compartment, same subunit stoichiometry as the isolated knockdown.
        for bound, partners in ((6, (2,)), (8, (2, 0)), (10, (18,)), (35, (2, 33))):
            if bound < len(n):
                cut = (1-left)*n[bound+side]
                for free in partners:
                    n[free+side] += cut
        rp_bound = proteins[:, 1+side].copy()
        proteins[:, 3*side] += (1-left)*rp_bound
        proteins[:, 1+side] *= left
    n[carriers] *= left
    return y, dict(time_s=float(when), remaining=float(left), before_uM=float(before),
                   removed_uM=float((1-left)*before))
