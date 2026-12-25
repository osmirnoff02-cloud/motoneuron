"""[codex] G7 FIX5. Resolve small Na/K currents before rounding the net flux.

Only the model's local current arithmetic. No solver, diagnosis threshold or
restoring force. Uses the same inputs as ion_extension, recovery_extension
and ion_homeostasis.finish. All public state and counters stay binary64.
"""
from decimal import Context, Decimal, localcontext
from functools import lru_cache
import math

_CTX = Context(prec=40)
_F = 1e6 / 96485.33212 * 1000.
_ZERO = Decimal(0)
_FLOOR = Decimal.from_float(1e-12)
_MIN_H = Decimal.from_float(1e-30)


def D(x):
    return Decimal.from_float(float(x))


def value(z, frame, index):
    if frame is None:
        return D(z[index])
    _, anchor, local = frame
    return D(anchor[index]) + D(local[index])


def hill(x, half, exponent):
    x = max(_ZERO, x)
    h = int(exponent) if exponent == int(exponent) else exponent
    n = x ** h
    return n / (half ** h + n)


def mixture(x, rv, support):
    return ((1 - rv[1]) * hill(x, rv[2], rv[4])
            + rv[1] * support * hill(x, rv[3], rv[5]))


@lru_cache(maxsize=128)
def reference(sodium, thermal, reversal, half, exponent, rv):
    # The reference is the one used in recovery_extension, no live state
    # is cached. Arbitrary pump support or altered geometry remains live.
    x0 = sodium * (-reversal / thermal).exp()
    return hill(x0, half, exponent) / mixture(x0, rv, 1)


def cycles(na, ko, atp, iv, rv, capacity, alpha3, reversal):
    h = hill(na, iv[6], iv[7])
    if rv[0]:
        base = reference(iv[2], iv[1], reversal, iv[6], iv[7], rv)
        # Retain the original max(h,1e-30) even far outside the rest range.
        h = h / max(h, _MIN_H) * mixture(na, rv, alpha3) * base
    return capacity * h * hill(ko, iv[8], 1) * hill(atp, iv[9], 1)


def local_pump(z, d, ctx, iv, ib, rv, support, alpha3, frame, k_parts=None):
    """After mitochondrial / alpha3 terms, before RNA and leak replacement.

    Channel and NCX ledgers are already in reference volume units. G7
    owns the axial boundary. The obsolete two-node Na/K flux must not
    enter local membrane rates or exterior pools. finish() writes the
    four axial counters from the actual G7 flux once.
    """
    with localcontext(_CTX):
        v = tuple(map(D, iv))
        rec = tuple(map(D, rv))
        gv = ctx[38]
        for j in range(2):
            b = 199 + 20*j
            at = 120 if j == 0 else 136
            vi = 185 + 7*j
            vol = ctx[27+j]
            scale = (D(gv[j])/D(vol)) / (D(gv[0])/D(ctx[27]))
            capacity = v[5] * scale * D(support)
            if ib.shape[1] > 9:
                capacity *= D(ib[j, 9])
            pump = cycles(value(z, frame, b), value(z, frame, b+3),
                          value(z, frame, at), v, rec, capacity, D(alpha3), D(ctx[37][3]))
            # b+15 includes the unrounded increment of the alpha3 replacement.
            increment = pump - D(ib[j, 0])
            err = float(increment - D(d[b+15]))
            d[at] -= err
            d[at+1] += err
            fac = _F / vol
            d[vi] -= 1000. * err / fac / (gv[j]/100.)
            d[b+4] = float(pump)
            if j==1 and k_parts is not None:
                k_parts.append((d[b+4],float(pump-D(d[b+4]))))
            d[b+14] = float(pump/D(fac))
            d[b+15] = float(increment)
            na = -D(d[b+5]) - 3*pump + D(d[b+7]) + D(d[b+8])
            k = -D(d[b+6]) + 2*pump + D(d[b+9])
            d[b], d[b+1] = float(na), float(k)
            if frame is not None:
                shift = D(z[b+2]) - value(z,frame,b+2)
                d[b+10] = float(D(d[b+10]) + shift*v[10]/v[11])
            d[b+2] = float((D(d[b+10]) - na) / v[10])
            if isinstance(k_parts,SodiumCarry):
                k_parts.put(d,b,na)
                k_parts.put(d,b+2,(D(d[b+10])-na)/v[10])
            if frame is not None:
                # The compiled bath term used z[b+3] rounded after translation.
                # Restore only the lost part of that same linear exchange.
                shift = D(z[b+3]) - value(z,frame,b+3)
                d[b+11] = float(D(d[b+11]) + shift*v[10]/v[11])
            d[b+3] = float((D(d[b+11]) - k) / v[10])
            if isinstance(k_parts,SodiumCarry) and frame is not None and frame[0].LONG_NEUTRAL.get():
                k_parts.ion_frame=frame
                if j==0:k_parts.seed={}
                k_parts.seed[b]=(d[b+4],d[b+6],d[b+9],d[b+11])
                k_parts.put(d,b+1,k)
                k_parts.put(d,b+3,(D(d[b+11])-k)/v[10])
            d[b+12] = d[b+13] = 0.


@lru_cache(maxsize=256)
def log_base(x):
    return x.ln()


def log_pool(z, frame, index):
    # Use a fixed log and log1p only near its anchor. Avoid subtracting
    # two rounded concentrations or dividing when the anchor is zero.
    if frame is not None:
        _, anchor, local = frame
        x, dx = float(anchor[index]), float(local[index])
        if x > 2e-12 and abs(dx) <= 0.25*x:
            return log_base(D(x)) + D(math.log1p(dx/x))
    return log_base(max(_FLOOR, value(z, frame, index)))


def passive(z, old, iv, ref, fraction, frame, k_parts=None):
    """Original passive replacement, including the extracellular side."""
    out = old.copy()
    with localcontext(_CTX):
        f = D(fraction)
        for j in range(2):
            b, vi = 199+20*j, 185+7*j
            if hasattr(k_parts,'ion_frame'):
                pump,channel,other,bath=k_parts.seed[b]
                if (old[b+4],old[b+9],old[b+11])==(pump,other,bath):
                    # The sole intervening K flux in this quiet profile is
                    # the channel current. Keep pump, bath and leak independent.
                    inc=D(old[b+6])-D(channel)
                    for pos,step in ((b+1,-inc),(b+3,inc/D(iv[10]))):
                        start,prior=k_parts.saved[pos]
                        target=prior+step
                        budget=8*(ulp(start)+ulp(old[pos])+ulp(channel)+ulp(old[b+6]))
                        if not (isfinite(float(target)) and abs(float(target)-old[pos])<=budget):
                            raise ArithmeticError('K channel replacement outside roundoff')
                        k_parts.put(old,pos,target)
                else:
                    # Explicit pump or bath replacement: no stale low part.
                    k_parts.saved.pop(b+1,None)
                    k_parts.saved.pop(b+3,None)
            vm = value(z, frame, vi)
            current = _ZERO
            for i in range(2):
                e = D(iv[1])*(log_pool(z, frame, b+2+i)-log_pool(z, frame, b+i))
                g = D(ref[j, 3+i])
                delta = f * (g * (e-vm) * D(ref[j, 6]) - D(ref[j, 7+i]))
                out[b+i] = float(D(old[b+i]) + delta)
                out[b+2+i] = float(D(old[b+2+i]) - delta / D(iv[10]))
                if hasattr(k_parts,'ion_frame') or (i==0 and isinstance(k_parts,SodiumCarry)):
                    # Independent validation at the scale of each addition.
                    for pos,step in ((b+i,delta),(b+2+i,-delta/D(iv[10]))):
                        subtotal=k_parts.source(old,pos)+step
                        original=float(out[pos])
                        value_out=float(subtotal)
                        budget=4*(ulp(old[pos])+ulp(float(step))+ulp(original))
                        if not (isfinite(value_out) and abs(value_out-original)<=budget):
                            raise ArithmeticError('passive partial outside summation roundoff range')
                        out[pos]=value_out
                        k_parts.put(out,pos,subtotal)
                background = D(old[b+8+i]) + delta
                out[b+8+i] = float(background)
                if j==1 and k_parts is not None:
                    k_parts.append((out[b+8+i],float(background-D(out[b+8+i]))))
                current += g * (D(ref[j, 1+i]) - e)
            out[vi] = float(D(old[vi]) - 1000*f*current/D(ref[j, 5]))
    return out


def potassium(d,volume,cot_k,electrode,parts,legacy):
    """Independent membrane ledger, in uM um^3/s. No pool or axial derivative."""
    if len(parts) not in (1,2,3):raise ArithmeticError('Missing K source')
    cot_part=getattr(parts,'cot_k',None)
    if len(parts)==3:parts=(parts[0],parts[2])
    # Never restore a low part onto a later replacement, e.g. FXYD.
    low_p=parts[0][1] if parts[0][0]==d[223] else 0.
    low_b=parts[1][1] if len(parts)==2 and parts[1][0]==d[228] else 0.
    rest=cot_part
    carry=rest[1] if rest is not None and rest[0]==cot_k else 0.
    terms=(-d[225], 2*d[223], 2*low_p, d[228], low_b, cot_k, carry, electrode)
    rate=volume*math.fsum(terms)
    limit=16.*math.ulp(1.)*volume*max(1., math.fsum(map(abs,terms)))
    if not (math.isfinite(rate) and abs(rate-legacy)<=limit):
        raise ArithmeticError('K reaction discrepancy beyond roundoff')
    return rate


def sodium(d,volume,acid,cot_na,parts,legacy):
    """Independent process inward amount. Never use concentration or axial rows."""
    if len(parts) not in (1,3):raise ArithmeticError('Missing Na source')
    pump=parts[0][1] if d[223]==parts[0][0] else 0.
    background=parts[1][1] if len(parts)==3 and d[227]==parts[1][0] else 0.
    extrusion=0. if acid is None else d[acid+5]
    rest=getattr(parts,'cot_na',None)
    carry=rest[1] if rest is not None and rest[0]==cot_na else 0.
    terms=(-d[224],-d[223],-d[223],-d[223],-3*pump,d[226],d[227],background,extrusion,cot_na,carry)
    rate=volume*math.fsum(terms)
    limit=16.*math.ulp(1.)*volume*max(1.,math.fsum(map(abs,terms)))
    if not (math.isfinite(rate) and abs(rate-legacy)<=limit):
        raise ArithmeticError('Na reaction discrepancy beyond roundoff')
    return rate

# [codex] 2026-12-20. FIX9L-Q. Appended to the pinned ion_balance module by the builder.
# The no-input G7 voltage law is written once in ionic units and converted back
# to mV/s. No chemical pool or voltage derivative is used to form the current.
from math import fsum, isfinite, log, ulp
import numpy as np

F=1.e6 / 96485.33212 * 1000.

def legacy_axial(z,d,meta):
    cable=meta['old_G_nS']*(z[185]-z[192])
    diff=meta['D_ion_um2_s']*meta['old_connection_factor_um']*(-(z[219]-z[199]+z[220]-z[200]))/F
    diff+=2.*d[147]/F
    C=np.asarray(meta['capacitance_pF'])
    Ci=np.asarray(meta['area_um2'])/100.
    return (-cable/C[0]-diff/Ci[0])*1000.,(cable/C[1:].sum()+diff/Ci[1:].sum())*1000.

def paired_current(d,j,cl,ib,p_low,bg_low):
    b=199+20*j
    # Inward charge (uM/s): channel + leak Na,K, electrogenic Na/K ATPase,
    # net charge per NCX cycle, imposed resting calcium supply, calcium
    # entry including SOCE, and the anion conductance. The 2*NCX0 term is
    # the basal calcium source paired with NCX. PMCA/H, NHE and KCC/NKCC
    # are electroneutral. Current inputs are independent of pool changes.
    inward_ca=d[143] if j else 51.*d[22]
    terms=(-d[b+5],-d[b+6],-d[b+4],-p_low, d[145 if j else 131],
           d[b+8],bg_low[0],d[b+9],bg_low[1],2.*ib[j,8],2.*inward_ca,-cl)
    return fsum(terms),fsum(map(abs,terms))


def quiet_voltage(z,d,iv,ref,ib,clr,meta,frame,parts,injection,ligand,kappas):
    from k_component import QUIET
    if frame is None or not QUIET.get():
        return
    if (meta['K']!=4 or tuple(kappas)!=(50.,50.) or len(parts)!=3 or
            np.any(injection) or np.any(ligand)):
        raise ValueError('Unexpected G7 input in a quiet interval')
    # Match the low parts of the background currents that were retained
    # by passive(). The process already stores both in the K/Na ledger.
    with localcontext(_CTX):
        vm=value(z,frame,185)
        lows=[]
        for i in range(2):
            e=D(iv[1])*(log_pool(z,frame,201+i)-log_pool(z,frame,199+i))
            leak=D(ref[0,3+i])*(e-vm)*D(ref[0,6])
            lows.append(float(leak-D(d[207+i])))
    axial=legacy_axial(z,d,meta)
    for j in range(2):
        v=185+7*j
        k=4417+6*j
        _,g,c,fac,_=clr[j]
        e=iv[1]*log(max(z[k],1e-12)/max(z[k+1],1e-12))
        cl=g*(z[v]-e)*fac
        if hasattr(parts,'chloride'):cl=parts.chloride[j]
        if j==0:
            pl=fsum((ib[0,0],d[214],-d[203]))
            bg=lows
        else:
            pl=parts[0][1] if d[223]==parts[0][0] else 0.
            bg=[x[1] for x in parts[1:]]
        net,gross=paired_current(d,j,cl,ib,pl,bg)
        candidate=1000.*net/fac/c+axial[j]
        # Compare to the intact independent legacy voltage before replacing
        # the evaluation order. This guard is separate from all model gates.
        change=abs(candidate-d[v])*fac*c/1000.
        budget=32*ulp(1.)*max(1.,gross,abs(axial[j])*fac*c/1000.)
        if not isfinite(change) or change>budget:
            raise ArithmeticError(('current identity outside arithmetic error',j,change,budget,candidate,d[v],net,gross))
        d[v]=candidate

# [codex] GPT-6, 2026-12-20. FIX9L-Q2B: retain the lower part of the Na
# pool updates through the final NKCC1 addition. Neither the independent
# channel ledger nor an integrated charge residual is used in this path.
class SodiumCarry(list):
    def __init__(self):
        super().__init__()
        self.saved={}

    def put(self,arr,i,exact):
        self.saved[i]=(float(arr[i]),exact)

    def source(self,arr,i):
        # Discard the carry if an intervening mechanism replaced the rate.
        tag=self.saved.get(i)
        return tag[1] if tag is not None and arr[i]==tag[0] else D(arr[i])

    def add(self,arr,i,delta):
        x=float(arr[i])
        total=self.source(arr,i)+delta
        candidate=float(total)
        legacy=x+float(delta)
        # An additional local arithmetic check. All model tests remain unchanged.
        if not (math.isfinite(candidate) and math.isfinite(legacy) and
                abs(candidate-legacy)<=4*(math.ulp(x)+math.ulp(float(delta))+math.ulp(legacy))):
            raise ArithmeticError('Na pool update outside the summation roundoff range')
        arr[i]=candidate
        self.saved.pop(i,None)

    def transport(self,arr,b,nkcc,ratio):
        with localcontext(_CTX):
            self.add(arr,b,D(nkcc))
            self.add(arr,b+2,-D(nkcc)/D(ratio))

def local_parts(quiet_candidate):
    from k_component import QUIET
    return SodiumCarry() if quiet_candidate and QUIET.get() else []

# [codex] 2026-12-20. Retain the translation terms in two linear exchanges
# before entering the guarded long-block RHS. No use of balance residuals.
def exchange_parts(z,d,frame,tv,vp):
    from k_component import QUIET
    if not QUIET.get():return
    _,a,y=frame
    for j in range(3):
        p=136+j
        t=282+j
        r=285+j
        old=tv[2]*(z[p]-z[t])
        if old!=d[r]:
            raise ArithmeticError('terminal exchange has another owner')
        flux=tv[2]*fsum((a[p],-a[t],y[p],-y[t]))
        change=flux-old
        if not abs(change)<=abs(tv[2])*(ulp(z[p])+ulp(z[t]))+2.*ulp(old):
            raise ArithmeticError('unexpected terminal exchange translation')
        d[p]-=change/vp
        d[t]+=change/tv[1]
        d[r]=flux

def bath_parts(z,d,frame,iv,ref,offset):
    from k_component import QUIET
    if not QUIET.get():return
    _,a,y=frame
    for j in range(2):
        k=offset+j*6
        co=ref[j,4]
        old=(co-z[k+1])/iv[11]
        if old!=d[k+4]-d[k+5]:
            raise ArithmeticError('Cl bath has another owner')
        rate=fsum((co,-a[k+1],-y[k+1]))/iv[11]
        if not abs(rate-old)<=ulp(z[k+1])/iv[11]+3.*ulp(old):
            raise ArithmeticError('unexpected bath translation')
        d[k+1]+=rate-old
        d[k+4]=max(rate,0.)
        d[k+5]=max(-rate,0.)

# [codex] 2026-12-20. Same equations as membrane_links and passive_chloride.
# Use the centred physical inputs. Never obtain a flux by closing a balance.
def signed_transport(z,frame,b,k,rt,capacity,fraction):
    with localcontext(_CTX):
        temperature=D(rt)
        ena=temperature*(log_pool(z,frame,b+2)-log_pool(z,frame,b))
        ek=temperature*(log_pool(z,frame,b+3)-log_pool(z,frame,b+1))
        ecl=temperature*(log_pool(z,frame,k)-log_pool(z,frame,k+1))
        kcc=ecl-ek
        nkcc=(ena+ek)/2-ecl
        return (D(fraction)*D(capacity[0])*kcc/(abs(kcc)+40),
                D(capacity[1])*nkcc/(abs(nkcc)+40))

def precise_leak(z,d,frame,iv,ref,offset,parts):
    if not hasattr(parts,'ion_frame'):return
    if frame is not parts.ion_frame or offset!=4417:raise ValueError('Cl frame')
    parts.chloride=[]
    with localcontext(_CTX):
        for j in range(2):
            k=offset+j*6
            v=185+7*j
            _,g,cap,fac,co=ref[j]
            e=D(iv[1])*(log_pool(z,frame,k)-log_pool(z,frame,k+1))
            vm=value(z,frame,v)
            flux=D(g)*(vm-e)*D(fac)
            old=d[k]
            if old!=d[k+2]-d[k+3]:raise ArithmeticError('Cl flux has another owner')
            # Account for input rounding before the subtraction of ECl from V.
            if abs(float(flux)-old)>32*ulp(1.)*g*fac*max(1.,abs(float(vm)),abs(float(e))):
                raise ArithmeticError('Cl current outside roundoff')
            bath=(D(co)-value(z,frame,k+1))/D(iv[11])
            d[k]=float(flux)
            d[k+1]=float(bath-flux/D(iv[10]))
            parts.put(d,k,flux)
            parts.put(d,k+1,bath-flux/D(iv[10]))
            d[k+2],d[k+3]=max(d[k],0.),max(-d[k],0.)
            d[k+4],d[k+5]=max(float(bath),0.),max(-float(bath),0.)
            parts.chloride.append(float(flux))

def precise_routes(parts,z,out,b,k,rt,capacity,fraction,ratio,channel,legacy_kcc,legacy_nkcc):
    with localcontext(_CTX):
        kcc,nkcc=signed_transport(z,parts.ion_frame,b,k,rt,capacity,fraction)
        for computed,old,scale in zip((kcc,nkcc),(legacy_kcc,legacy_nkcc),capacity):
            if abs(float(computed)-old)>32*ulp(1.)*max(1.,scale,abs(old)):
                raise ArithmeticError('transport outside roundoff')
        potassium=nkcc-kcc
        chloride=D(channel)+2*nkcc-kcc
        for n,delta in ((b,nkcc),(b+1,potassium),(k,chloride)):
            parts.add(out,n,delta)
            parts.add(out,n+(1 if n==k else 2),-delta/D(ratio))
        if b==219:
            reported=float(nkcc)-float(kcc)
            parts.cot_k=(reported,float(potassium-D(reported)))
            parts.cot_na=(float(nkcc),float(nkcc-D(float(nkcc))))
        return float(kcc),float(nkcc),float(chloride)
