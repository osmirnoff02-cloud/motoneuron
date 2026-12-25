"""[codex] 2026-12-23. R2a selective ISR only. Transferred assay scales, not an MN fit.
Inglis et al. PMC6421407 Fig 1 and Results, DeGracia et al. PMID 9397028.
No checkpoint, trace, recovery error or solver tolerance enters these equations.
"""
from numba import njit
P0=.01
TRNA_HALF_UM=.5
RIBO_HALF_UM=.025
TRNA_FOLD=8.
RIBO_FOLD=20.
# Frozen exposure scenario. Nominal bulk U0 = 25 uM maps to 1 uM,
# a dose from the cell-free assay, not a measured intracellular fraction.
# No renormalization when total tRNA or charging changes.
ACCESSIBLE_FRACTION = 0.04
CLAMP_DIRECT = False
if not 0. < ACCESSIBLE_FRACTION <= 1.:
    raise ValueError('Invalid accessible tRNA fraction')

# Independent reference plus original configuration (300 s, 900 s, gain 12).
# A sweep of these rates changes the equilibrium. Do not refit on the fly.
REFERENCE_RATE_RATIO=(P0/(1.-P0))*(1.+12.)*300./900.

@njit
def assay_response(u):
    return (1.+(TRNA_FOLD-1.)*u/(TRNA_HALF_UM+u))/RIBO_FOLD

@njit
def direct(bulk_u):
    # Availability affects sensing alone. Charging still uses the full pool.
    return assay_response(ACCESSIBLE_FRACTION*bulk_u)

@njit
def rest_g(sub):
    return direct(sub[1]-sub[1]*sub[2])

@njit
def rest_p(iv,nrv):
    on=REFERENCE_RATE_RATIO/nrv[6]
    off=(1.+iv[11])/nrv[7]
    return on/(on+off)

@njit
def translation(pe,p0):
    return (1.-min(1.,max(pe,0.)))/(1.-p0)

@njit
def stopped_uM(z,pool_uM):
    # biogenesis.prepare sets rv[4]=b[0]. Each slot uses that same unit.
    # RP counts must already have passed through production.regulatory_view.
    s=max(z[334],0.)+max(z[335],0.)
    for i in range(6):
        s+=max(z[408+15*i],0.)
    return s*pool_uM

@njit
def gcn2(z,sub,pool_uM,energy):
    u=sub[1]-min(sub[1],max(z[498],0.))
    # Matched control fixes only the direct signal. Stalling, energy and
    # the basal kinase denominator remain live in both members of a pair.
    d=rest_g(sub) if CLAMP_DIRECT else direct(u)
    s=stopped_uM(z,pool_uM)
    # Binding sites available to stalled 80S are unknown. Non-additive limit.
    a=d+(1.-d)*s/(RIBO_HALF_UM+s)
    if energy<=0.:return 0.
    return a*energy/(1.+a*(energy-1.))

@njit
def kinase(z,sub,iv,nrv):
    return (REFERENCE_RATE_RATIO*(max(z[532],0.)/rest_g(sub))/nrv[6]
            +max(z[537],0.)/iv[1])

def record(sub,pool_uM,iv,nrv):
    p=rest_p(iv,nrv)
    if not 0.<p<1. or not pool_uM>0.:raise ValueError('Invalid ISR equilibrium')
    bulk=sub[1]-sub[1]*sub[2]
    return dict(version='R2a',tRNA_accessible_fraction=ACCESSIBLE_FRACTION,
        clamp_direct=CLAMP_DIRECT,bulk_uncharged0_uM=bulk,
        accessible_uncharged0_uM=ACCESSIBLE_FRACTION*bulk,
        p0=p,g0=rest_g(sub),pool_uM=pool_uM,
        tRNA_half_uM=TRNA_HALF_UM,ribosome_half_uM=RIBO_HALF_UM,
        tRNA_fold=TRNA_FOLD,ribosome_fold=RIBO_FOLD,rate_ratio=REFERENCE_RATE_RATIO,
        basis='PMC6421407 and PMID9397028. Assumed accessible fraction, all basal kinase assigned to GCN2. Scenario only.')
