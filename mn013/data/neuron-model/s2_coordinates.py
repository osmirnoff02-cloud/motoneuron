"""[codex] MN01.1 S2. Local arithmetic for the K4 transport gradients.
Only the numerical representation changes. All returned concentrations and
saved snapshots remain in host coordinates. No model execution on import.
"""
import math
import types
import numpy as np

REV='MN01.1-solver-s2'
SOMA=(185,0,120,121,122,199,200)
PROCESS=(192,134,136,137,138,219,220)
# The two Ca slots are already small excesses over a common baseline.
IDS=np.array([i for pair in zip(SOMA,PROCESS) for i in pair if i not in (0,134)],dtype=np.intp)
IDS.setflags(write=False)

def frame(coupling,physical,anchor):
    """One immutable translation per segment, shared with the Jacobian and events."""
    if (coupling.K!=4 or coupling.count!=27 or not np.array_equal(
            coupling.metadata['columns'][:21],
            ['branched_ring%d_%s_contrast'%(i,f) for f in
             ('voltage_mV','Ca_delta_uM','ATP_uM','ADP_uM','AMP_uM','Na_i_uM','K_i_uM')
             for i in (1,2,3)])):
        raise ValueError('S2 requires the registered G7 K4 geometry')
    if physical.shape!=anchor.shape or np.any(anchor[coupling.offset:coupling.offset+21]):
        raise ValueError('Unexpected pre-centred contrast')
    anchor[IDS]=physical[IDS]
    anchor[[201,202,221,222]]=physical[[201,202,221,222]]
    from k_component import QUIET
    # FIX9L-Q4G. Each nonnegative integral uses its own physical origin,
    # including small debits below the host's 1e6 switch. No relation is
    # imposed between independent debits and payments. G7 K4 only.
    if LONG_NEUTRAL.get():
        if coupling.offset not in (4700,4702):raise ValueError('G7 payment layout')
        pay=[4602,4603,4604,4605,4606,4610,4611,4612,4613]
        if not np.all(np.isfinite(physical[pay])) or np.any(physical[pay]<0.):
            raise ArithmeticError('Unexpected mitochondrial integral')
        anchor[pay]=physical[pay]
    if not QUIET.get():return anchor
    anchor[185:199]=physical[185:199]
    anchor[362:364]=physical[362:364]
    cl=[4417,4418,4423,4424]
    anchor[cl]=physical[cl]
    # Q2C. Translate the large inputs of the quiet Cl and terminal
    # exchange rows, preserving their perturbations in guarded().
    if LONG_NEUTRAL.get():
        shift=coupling.offset-4700
        if shift not in (0,2):
            raise ValueError('Unexpected terminal / lysosome layout')
        # Preserve sub-ulp displacements in the most sensitive inputs
        # to the process ATP reaction and pool rows. Carry the glucose
        # pair and the coupled pyruvate/lactate/redox pools together.
        extra=[282,283,284,4679+shift,4680+shift,4683+shift,257,258,316,4482,4508,4511,4618,4619,4620,4621]
        # FIX9L-Q4P. Preserve the increments of both G6PD inputs
        # and the thioredoxin partner of the NADPH rate.
        if shift==2:
            # The two Kv7 slow gates are additional physical unknowns only in this layout.
            extra.extend((4444,4467,4483,4462,4463,4464,4465,4626,4627))
        anchor[extra]=physical[extra]
    return anchor

def gradients(coupling,y,anchor):
    """Differences left minus right, without rebuilding a large mean at every ring."""
    raw=y[coupling.offset:coupling.offset+21].reshape(7,3)
    rel=np.empty((7,4))
    rel[:,:3]=raw
    rel[:,3]=-np.sum(coupling.weights[:,:3]*raw,axis=1)/coupling.weights[:,3]
    delta=np.empty_like(rel)
    # fsum also handles reversal when the change cancels the origin gradient.
    for i,(s,p) in enumerate(zip(SOMA,PROCESS)):
        delta[i,0]=math.fsum((anchor[s],-anchor[p],y[s],-y[p],-rel[i,0]))
    delta[:,1:]=rel[:,:-1]-rel[:,1:]
    return delta,rel

def fluxes(coupling,physical,y,anchor):
    """Same conductance, mobility, capacities, sign and constant-field law as G7."""
    delta,rel=gradients(coupling,y,anchor)
    m=coupling.metadata
    flows=np.zeros_like(delta)
    flows[1]=m['D_Ca_um2_s']*coupling.q*delta[1]
    flows[2:5]=m['D_adenylate_um2_s']*coupling.q*delta[2:5]
    u=delta[0]/coupling.thermal_mV
    a=np.abs(u)
    b=np.divide(a*np.exp(-a),-np.expm1(-a),out=np.ones_like(a),where=a!=0.)
    # Accumulate the drift contribution in the same relative coordinates.
    # The source of a positive u is the left node. A negative u uses the right.
    ions=(5,6)
    for i in ions:
        s,p=SOMA[i],PROCESS[i]
        for edge in range(4):
            j=edge if u[edge]>=0. else edge+1
            pos=p if j else s
            r=rel[i,j-1] if j else 0.
            drift=u[edge]
            force=math.fsum((delta[i,edge]*b[edge],drift*anchor[pos],drift*y[pos],drift*r))
            flows[i,edge]=coupling.permeability[edge]*force
    return flows,rel

def donor_contrasts(coupling,physical,rel,rate,fallback):
    """Positive pool identity: (mean+delta)/mean - 1 = delta/mean.
    For clipped or empty donors retain the original rule and rejection.
    """
    means=physical[136:139]
    r=rel[2:5]
    if np.any(means<=0.) or np.any(means[:,None]+r<=0.):
        return fallback(means[:,None]+r,rate,coupling.weights[2])
    out=np.zeros_like(r)
    loss=np.minimum(rate,0.)
    demand=-float(loss.sum())
    production=float(np.maximum(rate,0.).sum())
    for i,x in enumerate(loss):
        if x<0.:out[i]=x*(r[i]/means[i])
    if production>0. and demand>0.:
        transferred=-out.sum(axis=0)
        pair=min(demand,production)/demand
        for i,x in enumerate(rate):
            if x>0.:out[i]=transferred*(pair*(x/production))
    return out

def process_rates(local,transport,weights):
    # The uniform local term cancels analytically from all K-1 differences.
    mean=float(np.dot(weights,transport))
    return local+mean,transport[:-1]-mean

class _BoundedScale:
    """Instance-only NumPy view for the two vector abs calls in the pinned BDF step.
    Both scale calculations use the stricter of old and translated coordinates.
    Scalar operations and the original global SciPy namespace are untouched.
    """
    def __init__(self,anchor,indices):
        self.indices=np.asarray(indices,dtype=int)
        self.origin=anchor[self.indices].copy()
        self.shape=anchor.shape
    def __getattr__(self,key):
        return getattr(np,key)
    def abs(self,x):
        result=np.abs(x)
        if np.shape(x)==self.shape:
            i=self.indices
            result[i]=np.minimum(result[i],np.abs(self.origin+x[i]))
        return result

def bound_step(solver,anchor,indices=IDS):
    """Narrow change on the private clone only, before applying the X10B norm."""
    from scipy.integrate._ivp import bdf
    old=solver._rest_step
    if (old.__code__ is not bdf.BDF._step_impl.__code__ or old.__globals__['np'] is not np
            or anchor.shape!=(solver.n,) or not np.isfinite(anchor).all()):
        raise ValueError('Unrecognised BDF scale or anchor')
    local=dict(old.__globals__,np=_BoundedScale(anchor,indices))
    solver._rest_step=types.FunctionType(old.__code__,local,old.__name__)

# [codex] GPT-6, 2026-12-20. FIX9L-Q2C. Active only inside a long continuation.
from contextvars import ContextVar
from contextlib import contextmanager
LONG_NEUTRAL=ContextVar('quiet_long_s2',default=False)

@contextmanager
def long_neutral(enabled):
    previous=LYS_SCALE.set(None)
    token=LONG_NEUTRAL.set(bool(enabled))
    try:
        yield
    finally:
        LONG_NEUTRAL.reset(token)
        LYS_SCALE.reset(previous)

LYS_SCALE=ContextVar('quiet_lysosome_capacitance',default=None)


# FIX9L-Q4J. Keep the physical LDH law and its initial rounded rate.
# Evaluate its CHANGE without adding tiny S2 displacements to pool totals.
def process_ldh(out,frame,config):
    rc=config.get('redox_v3')
    if not rc or not rc['enabled']:return
    _,anchor,y=frame
    if rc['offset']!=4614:raise ValueError('Unexpected redox layout')
    k=rc['constants'][1]
    if ([rc['constant_columns'][i] for i in (0,3,4,23)]!=
        ['N_cyto_uM','K_LDH','k_LDH_per_uM_s','water_ratio']):
        raise ValueError('Unexpected LDH constants')
    N,K,a,w=k[0],k[3],k[4],k[23]
    p,l,h=anchor[4618:4621]
    dp,dl,dh=y[4618:4621]
    # Preserve the original clipped law at and outside its boundaries.
    if not (p>0. and l>0. and 0.<h<N and p+dp>0. and l+dl>0. and 0.<h+dh<N):
        return
    origin=w*a*(p*h-l*(N-h)/K)
    # Both cross terms are necessary. This is the full quadratic law.
    increment=w*a*((p*dh+h*dp+dp*dh)-((N-h)*dl-l*dh-dl*dh)/K)
    delta=(increment-(out[4624]-origin))/w
    out[4618]-=delta
    out[4619]+=delta
    out[4620]-=delta
    out[4624]=origin+increment
