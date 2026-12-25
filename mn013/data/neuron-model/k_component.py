"""[codex] Additional BDF component test for the independent K and Na amounts.
Use the current absolute precision of ordinary active variables, retain the
relative scale of a nonzero accumulated amount. No effect on Newton stopping.
"""
def wrap(factory,weight=1.):
    import numpy as np
    import math
    from types import FunctionType
    def setup(names,pools,grid,origin,record,notice,**kw):
        parent=factory(names,pools,grid,origin,record,notice,**kw)
        core=kw.get('core',4727)
        if core not in (4727,4729):raise ValueError('K index')
        j=core-1
        class Bound(parent):
            def __init__(self,*args,**opts):
                super().__init__(*args,**opts)
                step=self._rest_step
                prior=step.__globals__['norm']
                tol=np.broadcast_to(self.atol,self.y.shape)
                target=min(tol)
                if target not in (1.e-10,1.e-11) or tol[j]<target:raise ValueError('G7 tolerances')
                stats=record.setdefault('k_component',dict(calls=0,dominant=0))
                stats.update(index=j,na_index=j-1,target=float(target),weight=weight)
                def norm(x):
                    normal=float(prior(x))
                    if record.get('recovery_block') or record.get('centred_weights',{}).get('direct'):
                        # [claude] FIX9E: after a pulse the rates are evaluated directly. The amount
                        # test then measures rounding of a vanishing net flux, not truncation, and
                        # holds the step near one second. All three branches use the same rule.
                        # The second condition is a long rest block whose linear rates were refused.
                        if not math.isfinite(normal):
                            raise ArithmeticError('Nonfinite error')
                        stats['calls']+=1
                        stats['skipped']=stats.get('skipped',0)+1
                        return normal
                    rel=self.rtol*abs(self.y[j])
                    test=abs(float(x[j]))*weight*((tol[j]+rel)/(target+rel))
                    na=self.rtol*abs(self.y[j-1])
                    test=max(test,abs(float(x[j-1]))*weight*((tol[j-1]+na)/(target+na)))
                    if not (math.isfinite(test) and math.isfinite(normal)):
                        raise ArithmeticError('Nonfinite K error')
                    stats['calls']+=1
                    if test>normal:stats['dominant']+=1
                    return max(normal,float(test))
                self._rest_step=FunctionType(step.__code__,dict(step.__globals__,norm=norm),step.__name__)
        return Bound
    return setup

from contextlib import contextmanager
from types import FunctionType, SimpleNamespace
import numpy as np

@contextmanager
def certify_reduced():
    # The ordinary R3 solve can also stall when the K ledger controls step size.
    import ledger_step as ledger
    from scipy.integrate._ivp import bdf
    old=ledger.reduced
    def checked(fun,tn,yp,c,psi,lu,solve,scale,tol,tail,stats):
        def guarded(active,t,x,k,p,factor,linear,weight,eps):
            ans=bdf.solve_bdf_system(active,t,x,k,p,factor,linear,weight,eps)
            ok,n,y,d=ans
            if ok or n<2 or not np.isfinite(y).all() or not np.isfinite(d).all():return ans
            r=k*active(t,y)-p-d
            v=linear(factor,r)/weight
            if not np.isfinite(v).all():return ans
            a=float(bdf.norm(v)/eps)
            b=float(bdf.norm(r/weight)/eps)
            j=int(np.delete(np.arange(len(yp)),tail)[np.argmax(np.abs(v))])
            s=stats.setdefault('strict_reduced',{})
            h=s.setdefault('peak_index',{})
            h[str(j)]=h.get(str(j),0)+1
            s['last']=[a,b,float(np.max(np.abs(v))),j]
            for key,val in (('correction',a),('raw',b)):
                box=s.setdefault(key,{})
                bucket=str(int(np.floor(np.log10(max(1.e-16,val)))))
                box[bucket]=box.get(bucket,0)+1
            if not (a<1 and b<1):return ans
            s['accepted']=s.get('accepted',0)+1
            s['peak']=max(s.get('peak',0.),a,b)
            return True,n,y,d
        reduced=FunctionType(old.__code__,dict(old.__globals__,bdf=SimpleNamespace(solve_bdf_system=guarded)))
        return reduced(fun,tn,yp,c,psi,lu,solve,scale,tol,tail,stats)
    ledger.reduced=checked
    try:
        yield
    finally:
        ledger.reduced=old

from contextvars import ContextVar
from contextlib import contextmanager
import numpy as np

QUIET=ContextVar('g7_quiet_block',default=False)

@contextmanager
def stationary(active):
    mark=QUIET.set(active)
    try:yield
    finally:QUIET.reset(mark)

def instrument(factory):
    def setup(names,pools,grid,origin,record,notice,**kw):
        inner=factory(names,pools,grid,origin,record,notice,**kw)
        anchor=kw.get('s2_anchor')
        core=kw.get('core',4727)
        class Local(inner):
            def __init__(self,*args,**opts):
                super().__init__(*args,**opts)
                if not QUIET.get() or anchor is None or record.get('using_adjacent'):return
                info=record.setdefault('ion_eval',dict(count=0,changed=0,rejected=0,far=0))
                # [claude] FIX9E: in a block longer than 900 s the calcium counters join the linear rows.
                self.fun=guarded(self.fun,self.t,self.y,self.J,anchor,core,info,calcium='centred_weights' in record,
                                 accepted=lambda:(self.t,self.y))
        return Local
    return setup

def guarded(raw,start,state,J,anchor,core,info,calcium=False,accepted=None):
    # At the beginning of a constant-input segment the Jacobian and the
    # direct right hand side are evaluated in the identical centred frame.
    if core not in (4727,4729):raise ValueError('ion layout')
    y0=state.copy()
    base=raw(start,y0)
    physical=np.abs(anchor+y0)
    eps=np.finfo(float).eps
    capacitor=None
    ids=[185,192,199,200,201,202,219,220,221,222,core-2,core-1]
    ids+=list(range(186,192))+list(range(193,199))
    ids+=[0,134,120,121,122,136,137,138,362,363,4417,4418,4423,4424,4429,4432]
    # Same evaluation point for the ATP, ADP and AMP rows, their boundary
    # integrals and their independently computed reaction amounts. These
    # rates come from distinct original rows, never from a balance residual.
    boundary=(156,157,158)
    reactions=(core-5,core-4,core-3)
    if calcium:
        # [claude] FIX9E: same evaluation point for the calcium pool row (134), its boundary
        # integral and its reaction amount.
        boundary=(147,)+boundary
        reactions=(core-6,)+reactions
    info['calcium_rows']=bool(calcium)
    ids.extend(boundary+reactions)
    if calcium:
        # Match calcium and lysosomal storage to the same guarded local expansion.
        shift=core-4727
        ids.extend((115,239,243,4679+shift,4680+shift))
        from s2_coordinates import LONG_NEUTRAL
        if LONG_NEUTRAL.get():
            ids.extend((282,283,284,285,286,287))
            # Same direct RHS gate and default 2e-12 bound for each
            # new rate. Do not bypass the nonlinear resource evaluation.
            ids.extend((257,258,316,4482,4508,4511,4618,4619,4620,4621))
            # Evaluate NADPH, Trx_SH and pentose in the same local frame
            # as G6P. The existing per-row 2e-12 direct check still applies.
            if shift==2:
                ids.extend((4444,4467,4483,4462,4463,4464,4465,4626,4627))
            from s2_coordinates import LYS_SCALE
            capacitor=LYS_SCALE.get()
            if capacitor is None or capacitor[0]!=4679+shift or not (0.<capacitor[1]<np.inf):
                raise ValueError('Missing lysosome parameters')
            # The voltage is evaluated exactly, not independently approximated.
            # Check ownership on the raw RHS before updating the ionic rates.
            off,scale=capacitor
            def voltage(dx):
                h,cl,k,na=dx[off:off+4]
                return scale*(h+k+na-cl)
            if voltage(base)!=base[off+4]:
                raise ArithmeticError('Unexpected lysosomal voltage source')
    rows=np.array(ids)
    mat=J[rows,:].tocsr()
    cols=np.unique(mat.indices)
    if capacitor is not None:
        # Keep the original width guard even for now-flat columns.
        rqc=np.arange(1251,1489,dtype=np.intp)
        cols=np.union1d(cols,rqc)
        inactive=rqc[((anchor[rqc]+y0[rqc])<=0.) & (base[rqc]==0.)]
        info['inactive_rqc']=inactive.tolist()
    if not np.all(np.diff(mat.indptr)>0):
        info['disabled']='missing derivative'
        return raw
    width=np.sqrt(eps)*np.maximum(1.,physical[cols])
    origin=y0[cols]
    local=mat[:,cols]
    init=base[rows]
    if capacitor is not None:
        # Q3. The host resource law enforces saturation and minima for both
        # compartments. A forward Jacobian at the cap can be flat on one
        # side of the cap even when later displacements cross it. Evaluate
        # that entire input vector jointly in the original nonlinear RHS.
        # Include inputs with zero columns, e.g. free somatic 40S.
        resource=np.array([330,331,497,499,564,565,576,*range(745,765)],dtype=np.intp)
        # Re-evaluate the physical release law if inactive states later
        # cross to the positive side. No clipping or rewriting of the state.
        resource=np.concatenate((resource,inactive))
        nonlinear_columns=np.isin(cols,resource)
        info.update(aa_calls=0,aa_delta_peak=0.,aa_columns=cols[(cols>=745)&(cols<765)].tolist(),
                    resource_inputs=resource.tolist(),resource_peak_atp=0.,resource_peak_reaction=0.)
        soma_atp=ids.index(120)
        proc_amount=ids.index(core-5)
    if not np.isfinite(init).all():raise ArithmeticError('nonfinite origin')
    # The limits are in rate units for each row, never a fraction of a
    # vanishing net flux. Failure returns the direct evaluation for all rows.
    bound=np.array([6.4e-11 if i>=core-2 else
                    2.e-10 if i in reactions or i in boundary else 2.e-13 if i in
                    (199,200,201,202,219,220,221,222) else 2.e-12 for i in ids])
    info.update(rows=ids,inputs=cols.tolist(),limits=bound.tolist(),worst={},peak=0.)
    peak=np.zeros(len(ids))
    info['delta']=peak.tolist()
    # Q4P. A step may spend most of its time toggling the all-row test
    # when an ATP slope formed by subtracting large gross fluxes accumulates
    # rounding error relative to a day-old origin. Translate the six independent
    # adenylate rows together to an already accepted state. No trial point
    # or balance residual can become an origin. Never change it within Newton.
    # Q4R. Row 257 is the same physical proton reserve in both
    # layouts. Q4S shares the existing adenylate update across both layouts.
    rebasing=core in (4727,4729) and capacitor is not None and accepted is not None
    if rebasing:
        lanes=np.array([ids.index(i) for i in (136,137,138,core-5,core-4,core-3,257)])
        lane_ids=rows[lanes]
        shift_rhs=np.zeros(len(lanes))
        last_point=start
        info.update(rebases=0,proton_rebases=0,proton_local=0,origin_checks=0)
    def evaluate(t,y):
        nonlocal last_point,shift_rhs
        out=raw(t,y)
        info['count']+=1
        delta=y[cols]-origin
        if not np.all(np.abs(delta)<=width):
            info['far']+=1
            k=str(int(cols[np.argmax(np.abs(delta)/width)]))
            info['worst'][k]=info['worst'].get(k,0)+1
            return out
        candidate=init+local@delta
        if capacitor is not None and np.any(y[resource]!=y0[resource]):
            origin_aa=y0.copy()
            origin_aa[resource]=y[resource]
            nonlinear=raw(start,origin_aa)
            if voltage(nonlinear)!=nonlinear[off+4]:
                raise ArithmeticError('Changed lysosomal source')
            delta[nonlinear_columns]=0.
            adapted=nonlinear[rows]+local@delta
            info['aa_calls']+=1
            info['aa_delta_peak']=max(info['aa_delta_peak'],float(max(abs(adapted-candidate))))
            change=np.abs(adapted-candidate)
            info['resource_peak_atp']=max(info['resource_peak_atp'],float(change[soma_atp]))
            info['resource_peak_reaction']=max(info['resource_peak_reaction'],float(change[proc_amount]))
            candidate=adapted
        if rebasing:
            point,ya=accepted()
            if point>last_point:
                last_point=point
                step_delta=ya[cols]-origin
                if np.all(np.abs(step_delta)<=width):
                    witness=raw(point,ya)[lane_ids].copy()
                    local_aa=y0.copy()
                    local_aa[resource]=ya[resource]
                    step_delta[nonlinear_columns]=0.
                    local0=raw(start,local_aa)[lane_ids]
                    prior=local0+(local@step_delta)[lanes]
                    increment=witness-prior
                    info['origin_checks']+=1
                    defect=np.abs(increment-shift_rhs)/bound[lanes]
                    # Keep the exact original gates below, including the
                    # width gate about the initial point. Only rebase if the
                    # previous and proposed anchors pass the direct check.
                    if .5<=np.max(defect[:6])<=1. and np.all(abs(increment[:6])<=bound[lanes[:6]]):
                        shift_rhs[:6]=increment[:6]
                        info['rebases']+=1
                    # The process proton reserve has an independent anchor.
                    # Change it only near the original rate limit. Retain the
                    # original direct comparison for every Newton evaluation.
                    # A single accepted jump can cross the whole refresh
                    # window. After the first direct refusal, use the exact
                    # rate at the most recent accepted point, with the same
                    # directional derivative. No rejected state or residual
                    # enters the update. Trial vs raw remains mandatory below.
                    if info['worst'].get('row257',0):
                        shift_rhs[6]=increment[6]
                        info['proton_local']+=1
                    elif .875<=defect[6]<=1. and abs(increment[6])<=bound[lanes[6]]:
                        shift_rhs[6]=increment[6]
                        info['proton_rebases']+=1
            candidate[lanes]+=shift_rhs
        diff=np.abs(candidate-out[rows])
        if not np.all(diff<=bound):
            info['rejected']+=1
            k='row'+str(int(rows[np.argmax(diff/bound)]))
            info['worst'][k]=info['worst'].get(k,0)+1
            return out
        info['peak']=max(info['peak'],float(max(diff/bound)))
        np.maximum(peak,diff,out=peak)
        info['delta']=peak.tolist()
        info['changed']+=1
        if capacitor is not None and voltage(out)!=out[off+4]:
            raise ArithmeticError('Another lysosome voltage source')
        out[rows]=candidate
        if capacitor is not None:
            out[off+4]=voltage(out)
        return out
    return evaluate
