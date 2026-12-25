"""[codex] 2026-12-13. Conditional NCT equilibrium at this host's free guanylates.

The earlier high-Ran fit supplies only a numerical initial guess. No solution
from another cell is used as a concentration target. RP totals and the supplied cytoplasmic stocks are
boundary conditions. Nuclear precursor transit is an explicit inventory. Recompute RNA loading after changing pore occupancy.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

SEED = json.loads(Path(__file__).with_name('seed.json').read_text(encoding='utf8'))
MOLECULES = np.r_[0:24,33:37]
EQUATIONS = np.setdiff1d(MOLECULES,[0,2,4,12,16,20,33])


def solve(z, rate, h):
    n, a = h['nct_module'], h['nrt_module']
    v,w = h['nctv'],h['nrtv']
    no,off = h['nct_offset'],h['nrt_offset']
    shape=h['nrtshape']
    _,nr,rp,rib,car,_,size=shape
    if off-no!=37 or nr!=80 or len(v)!=33:
        raise ValueError('Requires the full extended high-Ran topology')
    # This solver represents a neutral initial control, never an intervention.
    ct,rc=h['nctcontrol'],h['nrtcontrol']
    if not (np.all(ct==1) and np.all(rc==1)):
        raise ValueError('Non-neutral NCT/RNA schedules')
    seed=np.array(list(SEED['fitted_NCT'].values()))
    x0=z[no:off].copy()
    if np.all(x0[MOLECULES]>0):
        seed=x0
    ref=z[off:off+size].copy()
    cargo=ref[rp:rib].reshape(-1,4)
    pre=ref[rib:car].reshape(2,4)
    stocks=cargo.sum(1)
    ready=pre.sum(1)
    if min(stocks.min(),ready.min())<=0:
        raise ValueError('Nonpositive cargo inventory')
    C=h['biov'][0]
    made=rate[1840:1920]
    need=C*(rate[396:398]-rate[568:570]+rate[566:568])
    if min(made.min(),need.min(),pre[:,3].min())<=0 or np.any(rate[714:716]):
        raise ValueError('Active synthesis and undamaged precursors required')
    dc=np.maximum(rate[1840:1920]-rate[1920:2000]-rate[1600:1680],0.)/stocks
    dp=h['biov'][0]*np.maximum(rate[714:716],0.)/ready
    r=v[0]
    units=w[19]
    xpo=w[5]
    T=h['bpv'][9]*(z[6]+z[7])
    totals=np.array([T,v[1],v[2],v[3],v[4],v[5],v[28]])
    groups=[n.GROUPS[k]+([35,36] if k in ('KPNA','KPNB1') else [])
            for k in ('TDP','KPNA','KPNB1','CAS','Ran','NTF2')]+[[33,34,35,36]]
    from capture_origin import partition
    supply=rate[no+32]
    # Use the quotient-rule stationary TDP partition. Host total drift remains observable.
    def build(logx):
        y=np.exp(logx)
        x=np.zeros(37)
        x[MOLECULES]=y[:-2]
        gate,xn=y[-2:]
        m=w[22]*gate
        # At a fixed per-gene unassembled stock, production must supply the
        # cytoplasmic compartment. Keep nuclear free material as the remaining
        # stock: its net change is production minus assembly and degradation.
        kc=w[20]*x[4]
        kn=w[20]*x[5]/r
        uc=w[21]+w[23]*x[18]
        qc=uc+m+dc
        qn=w[21]+w[23]*x[19]/r+m/r+dc
        det=qc*qn-m*m/r
        ac0=(m/r)*kn/det
        ac1=qn*kc/det
        an0=qc*kn/det
        an1=m*kc/det
        j=made/stocks
        # Use ac=ac0+(ac1-ac0)*f and likewise for an, with free amount
        # stocks/(1+ac+an). Solve made - (kc+dc)*cyt + uc*bound_c = 0.
        den=kc+dc-uc*(ac1-ac0)-j*(ac1+an1-ac0-an0)
        cfrac=(j*(1+ac0+an0)+uc*ac0)/den
        ac=ac0+(ac1-ac0)*cfrac
        an=an0+(an1-an0)*cfrac
        free=stocks/(1+ac+an)
        u=ref.copy()
        bound=np.column_stack((cfrac,ac,an,1-cfrac))*free[:,None]
        u[rp:rib]=bound.ravel()
        # Retain the allocation from the paired local balance. At zero
        # damage, hydrolysis = net crossing = net loading = demand. Add the
        # explicitly counted nuclear and transiting precursor inventory.
        move=w[17]*gate
        bc=need/v[15]
        bn=r*(bc+need/move)
        nuclear_free=(w[16]*bn+need)*(r*units)**2/(w[15]*xn*x[19])
        particles=np.column_stack((nuclear_free,bn,bc,pre[:,3]))
        u[rib:car]=particles.ravel()
        tied=units*particles[:,1:3].sum()
        u[car+3:car+5]=[xpo-xn-tied,xn]
        actual,factor=a.common_pore(u,x,w,v,shape)
        control=ct.copy()
        control[1]*=factor
        dx=n.fluxes(x,z[499],z[500],v,control)
        du,dn=a.chemistry(u,x,z[120],w,v,rc,ct,shape)
        dx+=dn
        dx[4:6]+=dc@bound[:,1:3]
        dx[19]+=units*(dp@particles[:,1])
        dx[18]+=units*(dp@particles[:,2])
        effective=partition(supply,h.get('capture_record'),x[0])
        loss=effective*x[[0,1,8,9]]/T
        dx[[0,1,8,9]]-=loss
        dx[6:8]+=loss[2:]
        dx[0]+=effective
        inv=np.array([x[g].sum() for g in groups])
        inv[2]+=bound[:,1:3].sum()
        inv[4]+=tied
        residual=np.r_[dx[EQUATIONS]/.001,(inv-totals)/.1,gate-actual,
                       (du[car+3]+units*(dp@particles[:,2]))/.001]
        return residual,x,u,inv-totals
    fit=least_squares(lambda b:build(b)[0],np.log(np.r_[seed[MOLECULES],.75,SEED['fitted_XPO1_free_c_n'][1]]),
                      bounds=(-42.,8.),max_nfev=180,xtol=2e-13,ftol=2e-13,gtol=2e-13)
    err,x,u,delta=build(fit.x)
    if not np.isfinite(err).all() or abs(err).max()>1e-7 or u.min()<0 or abs(delta).max()>1e-9:
        raise ArithmeticError('NCT equilibrium or inventory failed '+str(err))
    z[390:392]=u[rib:car].reshape(2,4).sum(1)/C
    z[no:off]=x
    z[off:off+size]=u
    z[320]=(x[1]+x[9])/T
    if h['conditional_RNA_export_initialization']:
        # The export preload gets a private reference at the active basal
        # production rate. Never rescale the reference used in the dynamic RHS.
        local_ref=h['lmrref'].copy()
        local_ref[0]=rate[off+4*8+5]
        if not np.isfinite(local_ref[0]) or local_ref[0]<=0:
            raise ValueError('Active GAP43 production required for this origin')
        adjusted,_=h['q3init'].prepare(z,v=w,nv=v,shape=shape,off=off,noff=no,rmkv=h['rmkv'],
            rppv=h['rppv'],p=h['p'],hv=h['hv'],nucv=h['nucv'],kp=h['kp'],lmrref=local_ref,nrt=a)
        z[:]=adjusted
    return dict(free_RanGTP_nucleus_uM=x[19]/r, TDP_total_uM_cyt_equiv=T,
                nuclear_TDP_uM_cyt_equiv=x[1]+x[9],fraction=z[320],
                target='endogenous, fixed rates and inventories',inventory_error_uM=float(abs(delta).max()),
                bound_RP_KPNB1_uM=float(u[rp:rib].reshape(-1,4)[:,1:3].sum()),
                nfev=fit.nfev)


def guanylates(z,evaluate):
    ix=np.array([499,576])
    total=z[ix]+z[ix+1]
    if not np.allclose(total,total[0],rtol=0.,atol=1e-9):
        raise ValueError('Incompatible guanylate reservoirs')
    def residual(g):
        z[ix]=g
        z[ix+1]=total-g
        return evaluate(z)[ix]
    fit=least_squares(residual,z[ix],bounds=(0.,total),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=50)
    if np.max(abs(residual(fit.x)))>1e-9 or np.min(z[np.r_[ix,ix+1]])<=0:
        raise ArithmeticError('GTP/GDP closure failed')
