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


ORIGIN_ATP = 'host_origin'


@dataclass(frozen=True)
class OriginATPReferenceClosure(MitoReferenceClosure):
    """[codex] 2026-12-13 rest-start part 2 r2 based on Claude (R4), proposal for Codex acceptance.

    The accepted closure with one more statement: the rest ATP of the renewal block is
    the host ATP of soma, process and terminal at the construction origin (slots 120,
    136, 282) instead of the module default. A separate type, so that asdict() of the
    accepted type, and with it every stored configuration and fingerprint, is unchanged.
    The kinetic scalar ATP_reference_uM of the renewal parameters is not touched.
    """
    rest_ATP_source: str = ORIGIN_ATP

    def validate(self):
        super().validate()
        if self.rest_ATP_source != ORIGIN_ATP:
            raise ValueError(f'rest_ATP_source must be {ORIGIN_ATP!r} in this type; MitoReferenceClosure keeps the module default')

    def is_legacy(self):
        return False


def closure(**kw):
    """Normalised constructor (lists from JSON become tuples of floats)."""
    for key in ('rest_calcium_uM', 'etc_request_reference', 'host_capacity_multiplier'):
        if kw.get(key) is not None:
            kw[key] = tuple(float(x) for x in kw[key])
    if 'etc_request_units' in kw:
        kw['etc_request_units'] = tuple(kw['etc_request_units'])
    source = kw.pop('rest_ATP_source', '')  # [codex] 2026-12-13 rest-start part 2 r2 based on Claude (R4): a stored source selects the origin-ATP type
    if source not in ('', ORIGIN_ATP):
        raise ValueError(f'Unknown rest_ATP_source {source!r}')
    rc = OriginATPReferenceClosure(**kw) if source == ORIGIN_ATP else MitoReferenceClosure(**kw)
    rc.validate()
    return rc


