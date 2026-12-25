"""[codex] 2026-12-13. Conditional local translation and redox preparation.

No integration. The 238 elongation sites carry ribosomes in soma equivalent
units times the local concentration scale. Retain decoder inventories, use
the actual host for maintenance, AA delivery, exchange and GSH rates.
"""
import numpy as np
from scipy.optimize import least_squares

SPECIAL=np.array([746,748,750])
OTHER=np.setdiff1d(np.arange(745,765),SPECIAL)


def queues(z,evaluate,h):
    c=h['coupled_translation']
    v,t=h['ctv'],h['ltv']
    ctl=h['ltcontrol']
    pc,da=c.PC,c.DA
    scale=h['biov'][0]*h['vs']/h['vp']
    energy=z[136]/(h['nucv'][8]+z[136])
    gg=z[576]/(t[14]+z[576])
    foot=int(v[0])
    M=z[607]
    if M<=0 or not np.all(ctl==1) or min(v[2],v[5],v[6],v[8],v[11])<=0:
        raise ValueError('Neutral, active GAP43 translation required')
    tf=np.ones(62)
    tf[pc[int(v[10])]]*=v[9]
    tf/=tf.sum()
    inventory=t[7]*tf
    repair=v[6]*min(1.,z[731]/h['rsv'][6])
    rates=t[11]*z[c.A][da]/(t[12]/20+z[c.A][da])/t[7]*energy*v[8]
    if min(rates.min(),repair)<=0:
        raise ArithmeticError('No decoder charging/repair capacity')
    # Start on a smooth flow profile, never on the four-bin handoff spikes.
    q=z[c.Q].copy()
    b=np.full(c.L,min(M,min(z[564:566])*scale)/t[2]/t[1])
    i=np.arange(c.L)
    slow=np.ones(c.L)
    slow[int(v[10])-1]=v[11]
    coarse=evaluate(z)[660]
    for step in range(160):
        start=max(M-b[:foot].sum(),0.)
        ini=min(min(z[564:566])*scale,start)/t[2]*gg*q[61]/(t[13]*tf[61]+q[61])
        cum=np.r_[0.,b.cumsum()]
        middle=cum[np.minimum(c.L,i+foot)]-cum[i+1]
        occ=cum[np.minimum(c.L,i+foot+1)]-cum[i+1]
        avail=np.clip((M-occ)/np.maximum(M-middle,1e-30),0,1)
        k=t[1]*gg*q[np.roll(pc,-1)]/(t[13]*tf[np.roll(pc,-1)]+q[np.roll(pc,-1)])*avail*slow
        k[-1]=t[1]*gg
        split=v[1]*np.minimum(1.,np.r_[np.zeros(foot),b[:-foot]]/M)*energy
        # The live split kernel loops over 0..L-2. The last site
        # terminates, without a competing RQC split event.
        split[-1]=0.
        if np.min(k+split)<=0:
            raise ArithmeticError('No positive flux through GAP43 queue '+repr((M,ini,step)))
        through=ini*np.cumprod(k/(k+split))
        incoming=np.r_[ini,through[:-1]]
        busy=incoming/(k+split)
        r=split*busy/(v[2]*energy)
        cleave=np.bincount(pc,weights=split*busy,minlength=62)*v[7]
        d=cleave/v[5]
        repaired=cleave/repair
        taken=coarse*q/q.sum()
        if len(v)>12 and v[12]:
            totals=np.bincount(da[:61],weights=q[:61],minlength=20)
            taken=np.r_[coarse/20*q[:61]/totals[da[:61]],0.]
        u=(np.bincount(pc,weights=incoming,minlength=62)+taken)/rates
        charged=inventory-u-d-repaired-np.bincount(pc,weights=busy,minlength=62)
        if charged.min()<=0:
            raise ArithmeticError('Decoder capacity exceeded at this AA supply')
        change=max(np.max(abs(charged-q)/inventory),np.max(abs(busy-b))/M)
        if change<1.e-12:
            break
        q=.5*(q+charged)
        b=.5*(b+busy)
    else:
        raise ArithmeticError('GAP43 steady flux did not converge')
    z[c.B],z[c.R]=busy,r
    z[c.Q],z[c.U],z[c.D],z[c.H]=charged,u,d,repaired
    z[575]=charged.sum()
    z[582]=through[-1]*t[3]/energy/scale
    z[583]=through[-1]*t[21]*3600/(np.log(2)*energy*h['gap_turnover_multiplier'])
    # Actual peptide production includes maintenance, stalls and degradation.
    delta=evaluate(z)
    z[c.PEP]+=t[22]*delta[c.PEP]
    z[584]=z[c.PEP].sum()
    if z[c.PEP].min() < -1e-12:
        raise ArithmeticError('Negative peptide pool')
    return dict(engaged_40S=busy.sum()/scale, RQC_60S=r.sum()/scale,
                post_termination=z[582], completed_per_s=through[-1], scale_uM=scale,
                max_decoder_error=float(np.max(abs(charged+u+d+repaired+
                    np.bincount(pc,weights=busy,minlength=62)-inventory))))


def local_split(z,h,total):
    # One common transcript supplies one pair. The same somatic turnover
    # in both branches therefore leaves equal net replacement for the process.
    v,b,lr=h['rmv'],h['biov'],h['lrv']
    e=z[136]/(z[136]+h['nucv'][8])
    rc=h['rmcontrol']
    retire=np.log(2)/(v[2]*3600)*e*rc[2]
    repair=e*rc[1]*z[643]/(v[1]*(v[7]+z[643]))
    rem=retire*v[3]
    if min(total,rem,repair)<=0:raise ValueError('Inactive maintenance')
    # Retirement of free + of damaged after competition with repair.
    hazard=retire+v[0]*rc[0]*rem/np.array([rem+repair,rem])
    free=total*(1/hazard)/(1/hazard).sum()
    birth=np.log(2)/(b[1]*86400)
    ready=(birth-free/lr[3])*b[4:6]
    if min(free.min(),ready.min())<=0:raise ValueError('Infeasible delivery allocation')
    k=h['nrt_offset']+h['nrtshape'][3]
    z[564:566]=free
    z[k+3:k+8:4]=b[0]*ready
    z[390:392]=z[k:k+8].reshape(2,4).sum(axis=1)/b[0]

def renewal(z,evaluate,h):
    ref=h['rnref']
    v=h['rmv']
    b=h['biov']
    lr=h['lrv']
    e=z[136]/(z[136]+h['nucv'][8])
    rc=h['rmcontrol']
    ratio=h['vs']/h['vp']
    K=h['nucv'][8]
    # At fixed substrate levels solve delivery = maturation = return + loss.
    # Use the same active damage/retirement controls as in this control.
    balanced=len(h['ctv'])>12 and h['ctv'][12]
    view=h['coupled_translation'].coarse_charged_view(z) if balanced else z
    # Delivery and maturation read only free cytoplasmic pre-subunits.
    view=view.copy()
    k=h['nrt_offset']+h['nrtshape'][3]
    view[390:392]=z[k+3:k+8:4]/b[0]
    _,local=h['renewal'].initialize(view[:675],h['rnv'],v,h['ltv'],lr,b,ratio,K)
    ref[:]=local
    damage=v[0]*rc[0]*z[564:566]
    retire=np.log(2)/(v[2]*3600)*e*rc[2]
    repair=e*rc[1]*z[643]/(v[1]*(v[7]+z[643]))
    bad=np.divide(damage,[repair+retire*v[3],retire*v[3]],out=np.zeros(2),
                  where=np.array([repair+retire*v[3],retire*v[3]])>0)
    loss=retire*(z[564:566]+v[3]*bad)
    z[[640,673]]=bad
    z[641:643]=loss*v[4]/(e*rc[3])
    z[649]=loss@np.array(h['ribomass'][13:15])/4*b[0]*ratio*v[5]/(e*rc[4])
    ref[9:11]=bad
    ref[11:13]=loss
    if abs(loss[0]-loss[1])>1e-16:
        raise ArithmeticError('Unequal local replacement')
    # The same existing RNA substrate gate limits Pol I and 5S production.
    # Invert it only when solving the healthy renewal reference.
    gate=min(1.,z[731]/h['rsv'][6])
    if not gate>0:raise ArithmeticError('Inactive NTP reserve')
    ref[5]=(1+loss.mean()/(np.log(2)/(b[1]*86400)))/gate
    ref[6:8]=(z[564:566]/lr[3]+loss)/(view[390:392]/lr[0])
    if not (min(ref[5:8])>0 and max(ref[5:8])<h['rnv'][4]):
        raise ArithmeticError('Delivery exceeds capacity')
    z[675:678]=np.clip(ref[5:8],0,h['rnv'][4])
    d=evaluate(z)
    z[562:564]+=d[562:564]*lr[1:3]
    # Maintenance RP bins at fixed free ribosomes and charge.
    gg=z[576]/(h['ltv'][14]+z[576])
    qg=view[575]/(h['ltv'][13]+view[575])
    _,_,mc=h['renewal'].modulate(z,h['rnv'],ref,h['rncontrol'],
           h['biocontrol'],h['shcontrol'],rc)
    speed=4*h['ltv'][1]*gg*qg/115
    loading=gg/h['ltv'][2]
    sites=v[8]*mc[5]/(b[0]*ratio)
    steady=min(loading*z[564:566].min(),sites/(1/loading+4/speed))
    z[644:648]=steady/speed
    z[648]=steady*h['ltv'][3]/e
    return ref


def pools(z,evaluate,h):
    off=h['shared_offset']
    ids=off+np.array([0,2,3,4,5,6,10,9,48,27,29,30,31,32,7,8,45,56,57,58])
    lipid_total=float(z[off:off+5].sum())
    total_prx=float(z[off+28:off+32].sum())
    # GSH/GSSG, GS-conjugate awaiting export, soma GSH, exported and
    # hydrolysed material. Irrecoverable loss and export integrals are counters.
    start=np.r_[z[497],z[SPECIAL].mean(),z[OTHER].mean(),z[ids]]
    v=h['shared_context'][-1]
    if start[-2]<=0:
        start[-2]=max(1.,v[7]*start[-3]*v[12]/v[16])
    if start[-1]<=0:
        start[-1]=(v[7]*v[8]+v[4])*max(z[497]/(20*v[8]),start[1]/v[3])*1.05
    start=np.maximum(start,1e-6)
    def residual(logx):
        x=np.exp(logx)
        z[497],z[SPECIAL],z[OTHER],z[ids]=x[0],x[1],x[2],x[3:]
        z[574]=z[745:765].sum()
        z[off+1]=lipid_total-z[off]-z[off+2:off+5].sum()
        z[off+28]=total_prx-z[off+29:off+32].sum()
        d=evaluate(z)
        # Restore charging temporarily in the AA balance. Subtract the
        # consumption actually needed to keep each decoder stationary.
        da=d[745:765]+np.bincount(h['coupled_translation'].DA,weights=d[765:827],minlength=20)
        return np.r_[d[497],da[SPECIAL-745].mean(),da[OTHER-745].mean(),d[ids]]
    scale=np.array([.1,.001,.0001,.001,.001,.001,1e-6,1e-7,1e-8,.001,.1,.1,.1,.1,.1,1.e-7,.1,.01,.001,.001,.01,.01,.01])
    fit=least_squares(lambda a:residual(a)/scale,np.log(start),max_nfev=100,
                      xtol=1e-12,ftol=1e-12,gtol=1e-12,bounds=(-32.,32.))
    err=residual(fit.x)
    if z[off+1]<=0 or not fit.success or not np.isfinite(err).all() or z[off+28]<=0 or min(z[ids])<=0:
        raise ArithmeticError('No admissible coupled redox solution')
    return dict(rates_uM_s=err.tolist(),max_rate=float(abs(err).max()),nfev=fit.nfev,
                concentration_reference_uM=np.exp(fit.x).tolist(),soma_GSH_uM=z[off+56]/v[8])
