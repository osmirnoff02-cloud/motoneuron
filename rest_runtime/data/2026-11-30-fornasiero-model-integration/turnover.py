"""[codex] 2026-11-30. Explicit mouse protein-turnover transfer into N06.2.4.

The source measures protein half-lives, not organelle lifetimes or damage rates.
Using an unweighted median for the existing single protein pool is an assumption.
No neuron default, enzyme capacity, resource supply or initial checkpoint is fitted.
"""
from dataclasses import dataclass, fields, replace
from functools import lru_cache
from pathlib import Path
import copy
import hashlib
import json
import math
import sys

B = Path(__file__).resolve().parent
sys.path.insert(0, str(B.parent / 'neuron-model'))
from model_contracts import load_module

R = load_module(B.parent / '2026-11-21-mito-resource-review/resources.py', '_stable_mito_resources21')
PROFILE = 'fornasiero2018_mouse_cortex_median'


@lru_cache(maxsize=1)
def _catalog():
    return json.loads((B / 'evidence.json').read_text(encoding='utf-8'))


def evidence():
    """Independent copy: measured rows/uncertainty/context; no ODE mutation."""
    return copy.deepcopy(_catalog())


def source_record(profile=PROFILE):
    if profile != PROFILE:
        raise ValueError('Unknown mitochondrial turnover profile: ' + str(profile))
    result = copy.deepcopy(_catalog()['model_profile'])
    result['catalog_sha256'] = hashlib.sha256((B / 'evidence.json').read_bytes()).hexdigest()
    return result


class _SourceValidation:
    def validate(self):
        super().validate()
        source = source_record(self.mito_turnover_source)
        if not math.isclose(self.mito_parameters.protein_half_life_d,
                            source['protein_half_life_d'], rel_tol=0., abs_tol=1e-12):
            raise ValueError('Turnover value disagrees with the named source; use a separate unnamed sensitivity scenario')


@dataclass(frozen=True)
class SourceMitoParameters(_SourceValidation, R.M.MitoCarbonParameters):
    mito_turnover_source: str = PROFILE


@dataclass(frozen=True)
class SourceResourceParameters(_SourceValidation, R.ResourceCarbonParameters):
    mito_turnover_source: str = PROFILE


@dataclass(frozen=True)
class SourceClosedParameters(_SourceValidation, R.ClosedResourceParameters):
    mito_turnover_source: str = PROFILE


@dataclass(frozen=True)
class SourceIndependentParameters(_SourceValidation, R.IndependentNDPKParameters):
    mito_turnover_source: str = PROFILE


CLASSES = {
    R.M.MitoCarbonParameters: SourceMitoParameters,
    R.ResourceCarbonParameters: SourceResourceParameters,
    R.ClosedResourceParameters: SourceClosedParameters,
    R.IndependentNDPKParameters: SourceIndependentParameters,
}


def apply(parameters, profile=PROFILE):
    """Return validated parameters; pass as shared_redox_parameters to the runner.

    Keep every host/resource setting. Only the effective protein half-life and
    its source change. Start a new scenario; incompatible restarts must fail.
    """
    source = source_record(profile)
    redox = load_module(B.parent / '2026-11-28-redox-integration/adapter.py', '_redox28_adapter_codex')
    if type(parameters) is redox.RedoxV3Parameters:
        p = replace(parameters, parent=apply(parameters.parent, profile))
        p.validate()
        return p
    cls = CLASSES.get(type(parameters))
    if cls is None and type(parameters) in CLASSES.values():
        cls = type(parameters)
    if cls is None:
        raise TypeError('Use a supported mitochondrial/resource parameter class')
    values = {f.name: getattr(parameters, f.name) for f in fields(parameters)}
    values['mito_parameters'] = replace(parameters.mito_parameters,
                                       protein_half_life_d=source['protein_half_life_d'])
    values['mito_turnover_source'] = profile
    p = cls(**values)
    p.validate()
    return p


def restore(values):
    """Restore JSON without correcting a mismatching saved value."""
    v = dict(values)
    profile = v.pop('mito_turnover_source')
    if 'mito_resources' in v:
        base = R.parameters_from_dict(v)
    else:
        if isinstance(v.get('mito_parameters'), dict):
            v['mito_parameters'] = R.M.M.MitoRenewalParameters(**v['mito_parameters'])
        base = R.M.MitoCarbonParameters(**v)
    p = CLASSES[type(base)](**{f.name: getattr(base, f.name) for f in fields(base)},
                            mito_turnover_source=profile)
    p.validate()
    return p


def reference_curve(gene, fraction, time_days):
    """First-order surviving old-protein fraction, not precursor-label enrichment.

    Protein- and fraction-specific validation target only. In particular the
    NeuN+ TDP-43 number is not a nuclear degradation or transport rate constant.
    None is returned for an unmeasured half-life; a missing CI remains None.
    """
    rows = [r for r in _catalog()['selected_measurements']
            if r['query_gene'].casefold() == gene.casefold() and r['fraction'] == fraction]
    if len(rows) != 1:
        raise ValueError('Select a catalog gene and fraction explicitly')
    row = copy.deepcopy(rows[0])
    times = [float(t) for t in time_days]
    if any(not math.isfinite(t) or t < 0 for t in times):
        raise ValueError('Finite nonnegative times in days required')
    half = row['half_life_days']
    curve = lambda h: [math.exp(-math.log(2.) * t / h) for t in times]
    ci = row['ci95_reported_plusminus_days']
    return dict(measurement=row, time_days=times,
                surviving_fraction=None if half is None else curve(half),
                lower=None if half is None or ci is None else curve(half-ci),
                upper=None if half is None or ci is None else curve(half+ci),
                assumption='First-order loss, fixed pool; no lysine precursor/recycling model')
