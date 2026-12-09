"""[codex] 2026-11-21: validated opt-in HK/glycolysis scenario.

Adapted from ../2026-11-21-hk-glycolysis-candidate/hkgly_candidate.py.
Claude's original remains unchanged. This fixes explicit disabling, rejects
unknown selectors/invalid parameters, and permits compartment-specific use.
It does not establish human kinetics or equate the author's benchmark regimes.
Legacy HK expression: EPFL/Blue Brain, Apache-2.0 (see coupling.py).
"""
import numpy as np
from numba import njit

SIDES=('soma','process','terminal')
RANGES={
 'hk_capacity':[5.,20.,60.], 'hk_Km_glucose_uM':[50.],
 'hk_Km_MgATP_uM':[400.,710.], 'hk_MgATP2_fraction':[.58,.72,.88],
 'hk_gly_ATP_ceiling':[2.,9.125343362687586,40.],
 'hk_gly_ATP_slope_magnitude':[2.9001],
}

def validate_parameters(capacity=20.,Km_glucose_uM=50.,Km_MgATP_uM=400.,
                        MgATP2_fraction=.72,gly_ATP_ceiling=9.125343362687586,
                        gly_ATP_order=-2.9001,compartments=('soma','process')):
    vals=np.array([capacity,Km_glucose_uM,Km_MgATP_uM,MgATP2_fraction,
                   gly_ATP_ceiling,gly_ATP_order],dtype=float)
    if not np.isfinite(vals).all():raise ValueError('Non-finite HK/gly parameter')
    if min(capacity,Km_glucose_uM,Km_MgATP_uM)<=0:raise ValueError('Positive capacity and Km required')
    if not 0<MgATP2_fraction<=1:raise ValueError('MgATP2 fraction must be in (0,1]')
    if gly_ATP_ceiling<=1 or gly_ATP_order>=0:raise ValueError('Release ceiling >1 and negative ATP order required')
    if isinstance(compartments,str) or len(set(compartments))!=len(compartments) or any(s not in SIDES for s in compartments):
        raise ValueError('Unique named compartments required')

def validate_context(cq):
    c=np.asarray(cq,dtype=float)
    if c.shape not in ((3,27),(3,35)) or not np.isfinite(c).all():raise ValueError('Finite 3x27 or 3x35 carbon context required')
    if c.shape[1]==35:
        if not np.isin(c[:,27],(0.,1.)).all():raise ValueError('Unknown HK/gly law')
        for row in c[c[:,27]==1.]:
            validate_parameters(*row[[28,29,30,31,33,34]])
            if min(row[0],row[5],row[6],row[9],row[32])<=0:raise ValueError('Positive reference pools, flux, volume and derived Ki required')
    return c

def upgrade_context(cq,*,law=None,g_rest=None,capacity=20.,Km_glucose_uM=50.,
                    Km_MgATP_uM=400.,MgATP2_fraction=.72,
                    gly_ATP_ceiling=9.125343362687586,gly_ATP_order=-2.9001,
                    compartments=('soma','process')):
    """law=None preserves a validated context; 0 explicitly disables all rows.

    A new law=1 normalizes to the ORIGINAL construction reference, never to
    a loaded/damaged checkpoint. Ki is derived, not independently measured.
    """
    c=validate_context(cq)
    if law is None:return c.copy()
    if law not in (0,1):raise ValueError('law must be 0 or 1')
    out=np.zeros((3,35));out[:,:27]=c[:,:27]
    if law==0:return out
    validate_parameters(capacity,Km_glucose_uM,Km_MgATP_uM,MgATP2_fraction,gly_ATP_ceiling,gly_ATP_order,compartments)
    g=np.asarray(g_rest,dtype=float)
    if g.shape!=(3,) or not np.isfinite(g).all() or np.any(g<=0):raise ValueError('Three positive reference glucose values required')
    for j,s in enumerate(SIDES):
        if s not in compartments:continue
        a,q=out[j,5],out[j,6]
        if min(a,q,out[j,0],out[j,9])<=0:raise ValueError('Nonpositive construction reference')
        sg=g[j]/(Km_glucose_uM+g[j]);sa=MgATP2_fraction*a/(Km_MgATP_uM+MgATP2_fraction*a)
        product=capacity*sg*sa
        if product<=1:raise ValueError('Capacity cannot support the original resting flux')
        ki=q/(product-1)
        out[j,27:]=[1.,capacity,Km_glucose_uM,Km_MgATP_uM,MgATP2_fraction,ki,gly_ATP_ceiling,gly_ATP_order]
    return validate_context(out).copy()

@njit
def hk_rate_per_water(c,g,a,q):
    g=max(g,0.);a=max(a,0.);q=max(q,0.)
    if len(c)==27 or c[27]==0.:
        return c[1]*(.51617647*g/(g+50.)*a/(1.+(a/554.)**4)/(1.+q/10.21))
    m=c[31]*a
    return c[28]*c[9]/c[0]*(g/(c[29]+g)*m/(c[30]+m)/(1.+q/c[32]))

@njit
def gly_extra_factor(c,a):
    if len(c)==27 or c[27]==0.:return 1.
    emax=c[33];n=-c[34]*emax/(emax-1.)
    return emax/(1.+(emax-1.)*(max(a,0.)/c[5])**n)
