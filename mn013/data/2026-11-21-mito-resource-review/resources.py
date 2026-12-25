"""[codex] 2026-11-21. Explicit, restart-stable mitochondrial resource scenarios.

Reviewed equations: ndpk_share.py. No process-global monkey patch.
Coefficients are fixed configuration values derived once, never recalibrated
from the current checkpoint. Extra AA is an OPEN external input, not recycling.
Both NDPK directions use the native compartment's intervention and equilibrium.
"""
from dataclasses import dataclass, field, asdict, fields
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'neuron-model'))
from model_contracts import load_module
M = load_module(Path(__file__).resolve().parents[1] / '2026-11-21-mito-integration/coupling.py', '_stable_mito_integration21')
RC = load_module(Path(__file__).resolve().parents[1] / '2026-11-21-mito-integration/reference_closure.py', '_mito_reference_closure28')
C, NAMES, NS = M.C, M.NAMES, M.NS
check_view, somatic_check_view, checks = M.check_view, M.somatic_check_view, M.checks
SITES = ((120, 499, (507, 510), (508, 511), 125),
         (136, 576, (592,), (593,), 150))
GATE_KEYS = ('ATP0', 'G0', 'AA0', 'ribo0', 'control0')
GATE_SIZES = (3, 2, 2, 2, 2)
RANGES = dict(ndpk_factor=[0., .25, .5, 1., 3., 10., 100.],
              aa_factor=[0., 1.], equilibrium=[.5, 1., 2.],
              mito_mass_scale=[.13, .25, .5, 1., 2.])

@dataclass(frozen=True)
class ResourceClosure:
    k_per_uM_s: tuple = (0., 0.)
    ndpk_factor: float = 0.
    equilibrium: tuple = (1., 1.)
    aa_uM_s: float = 0.
    aa_factor: float = 0.
    gate_reference: tuple = ()
    provenance: str = 'Disabled resource scenario; not measured human enzyme capacity.'

    def validate(self):
        if len(self.k_per_uM_s) != 2 or len(self.equilibrium) != 2:
            raise ValueError('Two compartment coefficients/equilibria required')
        a = np.asarray((*self.k_per_uM_s, self.ndpk_factor, self.aa_uM_s, self.aa_factor), float)
        if not np.isfinite(a).all() or min(a) < 0:
            raise ValueError('Finite nonnegative resource rates/factors required')
        e = np.asarray(self.equilibrium, float)
        if not np.isfinite(e).all() or min(e) <= 0:
            raise ValueError('Finite positive equilibrium constants required')
        if self.gate_reference:
            g = np.asarray(self.gate_reference, float)
            if g.shape != (11,) or not np.isfinite(g).all() or min(g) <= 0:
                raise ValueError('Gate reference needs 11 finite positive entries')
        if not isinstance(self.provenance, str) or not self.provenance.strip():
            raise ValueError('Document the scenario origin')

@dataclass(frozen=True)
class ResourceCarbonParameters(M.MitoCarbonParameters):
    mito_resources: ResourceClosure = field(default_factory=ResourceClosure)

    def validate(self):
        super().validate()
        if not isinstance(self.mito_resources, ResourceClosure):
            raise ValueError('Explicit ResourceClosure configuration required')
        self.mito_resources.validate()

# [codex] 2026-11-28: optional subclasses preserve the legacy class/configuration.
# ClosedResourceParameters adopts Claude's reviewed M2 candidate, without hooks.
@dataclass(frozen=True)
class ClosedResourceParameters(ResourceCarbonParameters):
    mito_reference_closure: RC.MitoReferenceClosure = field(default_factory=lambda: RC.closure(provenance='legacy'))

    def validate(self):
        super().validate()
        if not isinstance(self.mito_reference_closure, RC.MitoReferenceClosure):
            raise ValueError('Explicit MitoReferenceClosure required')
        self.mito_reference_closure.validate()

@dataclass(frozen=True)
class IndependentNDPKParameters(ClosedResourceParameters):
    """Factorial control: fixed extra NDPK may operate with renewal OFF.

    Adds no AA supply and no new pool. Native ATP/ADP/GTP/GDP and ledgers own
    the reversible reaction. The old parameter classes retain old OFF behavior.
    """
    resources_without_mito: bool = True

    def validate(self):
        super().validate()
        if not isinstance(self.resources_without_mito,bool):
            raise ValueError('resources_without_mito must be bool')
        if self.mito_resources.aa_factor != 0.:
            raise ValueError('Independent NDPK control requires aa_factor=0; AA influx is a separate intervention')

def parameters_from_dict(values):
    """Restore explicit JSON parameters, rejecting unknown fields, never fitting rates."""
    v=dict(values)
    if 'mito_turnover_source' in v:
        turnover=load_module(Path(__file__).resolve().parents[1] / '2026-11-30-fornasiero-model-integration/turnover.py', '_fornasiero_turnover30')
        return turnover.restore(v)
    if isinstance(v.get('mito_parameters'),dict):
        v['mito_parameters']=M.M.MitoRenewalParameters(**v['mito_parameters'])
    if isinstance(v.get('mito_resources'),dict):
        v['mito_resources']=ResourceClosure(**v['mito_resources'])
    if isinstance(v.get('mito_reference_closure'),dict):
        v['mito_reference_closure']=RC.closure(**v['mito_reference_closure'])
    cls=(IndependentNDPKParameters if 'resources_without_mito' in v else
         ClosedResourceParameters if 'mito_reference_closure' in v else ResourceCarbonParameters)
    p=cls(**v);p.validate()
    return p

def with_closure(p,rc,*,resources_without_mito=None):
    """Add reviewed fields to the supported resource branch; fail on unrecognised extensions."""
    supported=(ResourceCarbonParameters,ClosedResourceParameters,IndependentNDPKParameters)
    if hasattr(p,'mito_turnover_source'):
        turnover=load_module(Path(__file__).resolve().parents[1] / '2026-11-30-fornasiero-model-integration/turnover.py', '_fornasiero_turnover30')
        supported += tuple(turnover.CLASSES[c] for c in supported)
    if type(p) not in supported:
        raise TypeError('Use a supported resource parameter class before wrapping other extensions')
    values={f.name:getattr(p,f.name) for f in fields(p)}
    values['mito_reference_closure']=rc
    if resources_without_mito is not None:values['resources_without_mito']=resources_without_mito
    return parameters_from_dict(values)

def reference_at(z):
    return tuple(float(x) for x in np.r_[z[[120, 136, 282]], z[[499, 576]],
        z[497]/20., z[745:765].min(), min(z[330:332]), min(z[564:566]), z[[72, 68]]])

def with_reference(mc, reference):
    out = dict(mc)
    if reference:
        pos = 0
        for key, size in zip(GATE_KEYS, GATE_SIZES):
            out[key] = np.array(reference[pos:pos+size], float)
            pos += size
    return out

def derive(z, off, context, *, ndpk_factor=1., aa_factor=0., rebase_gates=False,
           equilibrium=(1., 1.), provenance):
    """Derive ONE fixed scenario at an explicitly supplied connection state.

    Mass/turnover scans should hold the resulting k fixed unless the purpose is
    explicitly to resize enzyme capacity with every candidate's demand.
    """
    z = np.asarray(z, float)
    mc = context[-2]
    if not mc['enabled']:
        raise ValueError('Derive demand with renewal enabled, then freeze the configuration')
    reference = reference_at(z) if rebase_gates else ()
    mc = with_reference(mc, reference)
    f, _, _, _, _, gt, _ = M.calculate(z, np.zeros(len(z)), off, mc, np.ones(3))
    vr = mc['vr']
    use = np.array([gt[0]/vr[0], (gt[1]+gt[2])/vr[1]])
    k, rows = [], []
    for j, (ai, gi, *_rest) in enumerate(SITES):
        ATP, ADP, GTP, GDP = z[[ai, ai+1, gi, gi+1]]
        force = ATP*GDP-ADP*GTP/equilibrium[j]
        if not np.isfinite(force) or force <= 0:
            raise ValueError('Connection state cannot drive forward NDPK')
        k.append(float(use[j]/force))
        rows.append(dict(force_uM2=float(force), demand_uM_s=float(use[j]),
                         k_per_uM_s=k[-1], Q_over_K=float(ADP*GTP/(ATP*GDP*equilibrium[j]))))
    lost = ((1-mc['p'].proteolysis_aa_yield)*f['proteolysis'].sum()
            +(1-mc['recycling'][2])*f['lysosome_delivery'].sum()) / vr[0]
    result = ResourceClosure(tuple(k), ndpk_factor, tuple(equilibrium), float(lost), aa_factor, reference, provenance)
    result.validate()
    return result, dict(rows=rows, extra_external_AA_uM_s=float(lost), reference_volumes_um3=vr.tolist(),
        basis='Demand-matched fixed scenario; no measured capacity and no finite external AA inventory')

def prepare(base, p, water_ratio, *args, host_ndpk_equilibrium=None, **kwargs):
    p.validate()
    r = p.mito_resources
    if host_ndpk_equilibrium is None:
        raise ValueError('Host NDPK equilibria must be supplied explicitly')
    if not np.array_equal(np.asarray(r.equilibrium), np.asarray(host_ndpk_equilibrium)):
        raise ValueError('Parallel NDPK reactions cannot have different equilibrium constants')
    z, ctx, cfg = M.prepare(base, p, water_ratio, *args, **kwargs)
    mc = with_reference(ctx[-2], r.gate_reference)
    # [codex] 2026-12-13 rest-start part 2 r2 based on Claude (R4): when the rest ATP of the renewal block follows the host origin, a fixed gate
    # reference has to name the same three ATP pools; otherwise the block would not start at its own rest.
    if r.gate_reference and getattr(getattr(p, 'mito_reference_closure', None), 'rest_ATP_source', '') == 'host_origin':
        if not np.array_equal(np.asarray(r.gate_reference[:3], float), np.asarray(base, float)[[120, 136, 282]]):
            raise ValueError('Gate reference ATP differs from the host origin ATP used as the mitochondrial rest input')
    mc['resources'] = r
    mc['resources_without_mito'] = getattr(p,'resources_without_mito',False)
    cfg['mitochondria']['resource_closure'] = dict(parameters=asdict(r),
        external_AA='Extra open external supply, multiplied by native somatic AA supply support; not a closed nutrient system.',
        controls='Somatic substrate NDPK/AA and local translation NDPK schedules are inherited.',
        restart='Fixed coefficients/reference in fingerprint; no checkpoint-dependent recalibration.')
    if hasattr(p,'resources_without_mito'):
        cfg['mitochondria']['resource_closure']['resources_without_mito']=p.resources_without_mito
    return z, (*ctx[:-2], mc, ctx[-1]), cfg

def flux(z, r, supports):
    values = []
    for j, (ai, gi, *_rest) in enumerate(SITES):
        ATP, ADP, GTP, GDP = np.maximum(z[[ai, ai+1, gi, gi+1]], 0.)
        k = r.k_per_uM_s[j]*r.ndpk_factor*supports[j]
        values.append((k*ATP*GDP, k*ADP*GTP/r.equilibrium[j]))
    return values

def finish(z, old, off, *args, resource_controls=None):
    # args: legacy context followed by shared-redox controls.
    mc = args[-3]
    out = M.finish(z, old, off, *args)
    if not mc['enabled'] and not mc.get('resources_without_mito',False):
        return out
    if resource_controls is None:
        raise ValueError('Explicit soma NDPK, process NDPK and soma AA supports required')
    r = mc['resources']
    if r.ndpk_factor > 0:
        for (ai, gi, fwcols, rvcols, cost), (fw, rv) in zip(SITES, flux(z, r, resource_controls)):
            net = fw-rv
            out[gi] += net; out[gi+1] -= net
            out[ai] -= net; out[ai+1] += net; out[cost] += net
            for i in fwcols: out[i] += fw
            for i in rvcols: out[i] += rv
    if r.aa_factor > 0:
        incoming = r.aa_uM_s*r.aa_factor*resource_controls[2]
        out[497] += incoming; out[501] += incoming
    return out

def observe(z, base, off, context):
    out = M.observe(z, base, off, context)
    r, enabled = context[-2]['resources'], context[-2]['enabled']
    out['mitochondrial_renewal']['resource_closure'] = dict(parameters=asdict(r), enabled=enabled or context[-2].get('resources_without_mito',False),
        note='Actual NDPK/import fluxes are in native cumulative ledgers, including intervention schedules. '
             'No unit-support diagnostic is presented as an actual time course.')
    return out
