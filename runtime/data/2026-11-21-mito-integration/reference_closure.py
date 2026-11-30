"""[codex] 2026-11-28. Accepted immutable M2 value type from reference_closure.py.
Legacy ETC request units; not OCR. No recalibration at restart.
"""
from dataclasses import dataclass
import numpy as np

UNITS = ('uM/s ETC protons (soma, legacy request)', 'uM/s ETC protons (process, legacy request)',
         'uM/s oxidative ATP (terminal, legacy request)')
DAMAGE_MODES = ('linear_v1',)


def _triple(value, name, positive=True):
    a = np.asarray(value, float)
    if a.shape != (3,) or not np.isfinite(a).all() or (positive and a.min() <= 0):
        raise ValueError(f'{name}: three finite positive values required')
    return tuple(float(x) for x in a)


@dataclass(frozen=True)
class MitoReferenceClosure:
    rest_calcium_uM: tuple = None
    etc_request_reference: tuple = None
    etc_request_units: tuple = UNITS
    etc_request_source: str = ''
    host_capacity_multiplier: tuple = (1., 1., 1.)
    damage_mode: str = 'linear_v1'
    provenance: str = ''

    def validate(self):
        if self.rest_calcium_uM is not None:
            _triple(self.rest_calcium_uM, 'rest_calcium_uM')
        if self.etc_request_reference is not None:
            _triple(self.etc_request_reference, 'etc_request_reference')
            if not isinstance(self.etc_request_source, str) or not self.etc_request_source.strip():
                raise ValueError('etc_request_reference needs etc_request_source (file and state SHA-256)')
        if tuple(self.etc_request_units) != UNITS:
            raise ValueError('etc_request_units are fixed by the adapter input; do not relabel')
        _triple(self.host_capacity_multiplier, 'host_capacity_multiplier')
        if self.damage_mode not in DAMAGE_MODES:
            raise ValueError(f'damage_mode {self.damage_mode!r} is not implemented; only {DAMAGE_MODES}')
        if not isinstance(self.provenance, str) or not self.provenance.strip():
            raise ValueError('Document the closure origin')

    def is_legacy(self):
        return (self.rest_calcium_uM is None and self.etc_request_reference is None
                and tuple(self.host_capacity_multiplier) == (1., 1., 1.))


def closure(**kw):
    """Normalised constructor (lists from JSON become tuples of floats)."""
    for key in ('rest_calcium_uM', 'etc_request_reference', 'host_capacity_multiplier'):
        if kw.get(key) is not None:
            kw[key] = tuple(float(x) for x in kw[key])
    if 'etc_request_units' in kw:
        kw['etc_request_units'] = tuple(kw['etc_request_units'])
    rc = MitoReferenceClosure(**kw)
    rc.validate()
    return rc


