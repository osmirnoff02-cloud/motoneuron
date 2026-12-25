"""[codex] 2026-12-10. Conditional UNC13A branch for the extended neuron.

All pools are relative. The last state is a subset of the existing terminal
pool, in units of its nominal capacity. No vesicles are created here.
The rates are scenario inputs, not a fit to the Keuss measurements.
"""
from dataclasses import asdict, dataclass, fields
from math import isfinite, log
from numbers import Real

import numpy as np


@dataclass(frozen=True)
class Parameters:
    productive_rna_half_life_h: float = 6.
    cryptic_rna_half_life_h: float = 1.
    body_protein_half_life_h: float = 24.
    terminal_delivery_tau_h: float = 4.


def next_terminal_pulse(times, cursor, end):
    """Terminal commands are absolute. Resume owns (cursor, end]."""
    if times is not None:
        from bisect import bisect_right
        index = bisect_right(times, cursor)
        if index < len(times) and times[index] <= end:
            return float(times[index])
    return None


COLUMNS = (
    'UNC13A_productive_RNA',
    'UNC13A_cryptic_RNA',
    'UNC13A_body_protein',
    'UNC13A_terminal_protein',
    'UNC13A_blocked_fraction_of_capacity',
)
INITIAL = (1., 0., 1., 1., 0.)


class Branch:
    """N10.2.3, N14.1.1 and N14.2.1. The host owns time and vesicle flux."""

    def __init__(self, parameters, start, nuclear_reference, priming_tau_s):
        if not isinstance(parameters, dict):
            raise ValueError('unc13a_parameters must be a mapping of rates or None')
        if set(parameters).difference(f.name for f in fields(Parameters)):
            raise ValueError('Unknown UNC13A parameter')
        p = Parameters(**parameters)
        values = asdict(p)
        for name, value in values.items():
            if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value) or value <= 0.:
                raise ValueError('Expected a positive finite time for ' + name)
        self.f0 = float(nuclear_reference)
        self.tau = float(priming_tau_s)
        if not (0. < self.f0 < 1. and isfinite(self.tau) and self.tau > 0.):
            raise ValueError('UNC13A requires the host nuclear reference and priming time')
        self.region = slice(start, start + len(COLUMNS))
        self.kr = log(2.) / (3600. * p.productive_rna_half_life_h)
        self.kn = log(2.) / (3600. * p.cryptic_rna_half_life_h)
        self.kp = log(2.) / (3600. * p.body_protein_half_life_h)
        self.kt = 1. / (3600. * p.terminal_delivery_tau_h)
        self.record = dict(
            scheme='UNC13A_relative_v1', parameters={k: float(v) for k, v in values.items()},
            nuclear_reference=self.f0, competence_tau_s=self.tau,
            input='intact nuclear TDP relative to the host reference',
            splice='bounded linear, rescue of the remaining cryptic fraction',
            release='competent subset only, unchanged calcium gate',
            human_calibrated=False)

    def rhs(self, x, dx, z, pool_inflow, splice_support, rescue):
        # Same relative nuclear intact TDP input as nucleus_fluxes. No second
        # TDP pool, alteration of TARDBP or reuse of the STMN2 output.
        nuclear = max(z[6] + z[7], 0.) * min(1., max(0., z[320])) / self.f0
        q = min(1., nuclear) * min(1., max(0., splice_support))
        q += (1. - q) * rescue
        mrna, cryptic, body, terminal, blocked = x[self.region]
        # Both RNA branches share one precursor flux kr. Only the productive
        # RNA drives translation. The shorter lifetime represents effective NMD.
        change = dx[self.region]
        change[0] = self.kr * (q - mrna)
        change[1] = self.kr * (1. - q) - self.kn * cryptic
        change[2] = self.kp * (max(0., mrna) - body)
        change[3] = self.kt * (max(0., body) - terminal)
        # P = z[276], B = blocked. Newly primed vesicles split between the
        # two subsets. Reversible exchange also affects a full resting pool.
        # Between spikes P' is the existing priming flux divided by capacity.
        # At a spike P falls by released/capacity and B does not jump.
        unavailable = 1. - min(1., max(0., terminal))
        change[4] = unavailable * pool_inflow + (unavailable * max(0., z[276]) - blocked) / self.tau

    def blocked(self, x):
        return float(x[self.region][-1])

    def observe(self, states, pool, capacity):
        b = states[:, self.region][:, -1]
        return dict(blocked_quanta=capacity * b,
                    competent_quanta=capacity * (pool - b),
                    terminal_protein_relative=states[:, self.region][:, 3],
                    units='expected vesicle counts, terminal protein relative to reference')
