"""Local full-length U capture. Host amounts are basal intact-TDP equivalents."""
import numpy as np
from numba import njit


def schedule(segments, supplied):
    rows = np.asarray(supplied, dtype=float)
    if rows.shape != (len(segments), 4) or not np.array_equal(rows[:, :2], segments[:, :2]):
        raise ValueError("Seeded capture requires matching start, end, k, active_fraction")
    if not np.isfinite(rows).all() or np.any(rows[:, 2:] < 0) or np.any(rows[:, 3] > 1):
        raise ValueError("Finite nonnegative capture rate and active fraction in [0,1] required")
    return rows


@njit
def apply(z, derivative, nct_offset, concentration_scale, k, active_fraction, seed_index=41):
    """Add one conservative reaction to the already assembled host/NCT RHS."""
    soluble_U = max(z[6], 0.)
    intact = soluble_U + max(z[7], 0.)
    if intact == 0. or k == 0. or active_fraction == 0.:
        return 0.
    cyt_free_U = max(z[nct_offset], 0.) / concentration_scale * (soluble_U / intact)
    active_seed = active_fraction * max(z[seed_index], 0.)  # slow U (41) or catalytic large N (43)
    captured = k * cyt_free_U * active_seed
    derivative[6] -= captured
    derivative[41] += captured
    derivative[45] += captured  # gross aggregate formation, including capture
    derivative[nct_offset] -= concentration_scale * captured
    derivative[nct_offset + 31] += concentration_scale * captured  # intact loss ledger
    # Nuclear amount stays fixed by this reaction. Its fraction rises as U+P falls.
    derivative[320] += z[320] * captured / intact
    return captured
