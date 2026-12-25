"""[codex] 2026-12-13. Solve a healthy control once, reuse its state and references."""
import hashlib
import json
import numpy as np
import nuclear_start as nuclear
import resource_start as resource

def digest(p):
    return hashlib.sha256(json.dumps(p,sort_keys=True,allow_nan=False).encode()).hexdigest()

RP_COLS=np.array([0,1,2,3,4,7])
RP_IDS=(2160+15*np.arange(80)[:,None]+RP_COLS).ravel()
PROJ_IDS=(403+15*np.arange(2)[:,None]+RP_COLS).ravel()

def particles(z):
    x=z[2160:3360].reshape(80,15)
    if np.any(x[:,[5,6,8,9,10]]!=0):raise ValueError('Expected unstalled control')
    return z[330:332]+np.array([x[:,RP_COLS].sum(),x[:,RP_COLS[1:]].sum()])

def bind(z,h,stock,j):
    # The selected subunits move from free to busy. Only the denominators
    # of basal recruitment change, not the kinetic constants or schedules.
    if (min(z[330:332])<=0 or max(abs(particles(z)-stock))>1e-12 or
        not np.isfinite(j) or j<=0 or j<=h['nrref'][0]):
        raise ValueError('Somatic ribosomes or charging reference')
    h['cybase'][:2]=z[330:332]
    h['isrref'][4:6]=z[330:332]
    h['subref'][0]=j

def rp_control(z,evaluate,h,stock):
    m=evaluate.__globals__['rp_production']
    x=z[m.X].reshape(80,15)
    rv=h['cyc']
    # In WT20_2 there is no basal stalling. Recover the actual initiation
    # from the live RHS, including renewal, message support and free 40S.
    dx=evaluate(z)[m.X].reshape(80,15)
    j=dx[:,0]+x[:,0]/rv[0]
    if min(j)<=0 or np.any(dx[:,5:7]) or np.any(dx[:,8:11]):
        raise ArithmeticError('Requires active, stall-free RP control')
    x[:,0]=j*rv[0]
    x[:,1:5]=(j*m.L/(4*h['nucv'][5]))[:,None]
    x[:,7]=j*rv[1]
    z[403:433]=m.project(x,h['shref'][6:8]).ravel()
    z[330:332]+=stock-particles(z)
    # Rebuild the gross AA/charging reference once at the new incorporation.
    # Preserve the measured-in-model NDPK coefficient, ATP costs and recycle credit.
    bind(z,h,stock,h['subref'][0])
    bind(z,h,stock,float(evaluate(z)[505]))

def slots(no,off,shape,so):
    rp,rib,car=shape[2:5]
    return np.r_[384,385,386,390,391,330,331,RP_IDS,PROJ_IDS,320,322,324,497,499,500,513,686:688,726:732,562:566,574:578,582:585,605:608,640:650,673,675:678,
                 745:1509,no+nuclear.MOLECULES,off+(np.arange(rp).reshape(-1,8)[:,:5]).ravel(),
                 off+rp:off+car+5,so+np.arange(159,165),so+np.array([7,8,45,56,57,58,9,27,28,29,30,31,32,48,0,1,2,3,4,5,6,10])]

def mito_context(h):
    ctx=h['shared_context'][-2]
    return ctx['parent_context'][-2] if 'parent_context' in ctx else ctx

def resource_gates(z,mc):
    # Same independent variables and units as M.calculate. The two compartments
    # use local concentrations for AA/GTP and the host's free subunit coordinates.
    values=dict(AA0=np.array([z[497]/20.,min(z[745:765])]),
                G0=z[[499,576]].copy(),
                ribo0=np.array([min(z[330:332]),min(z[564:566])]))
    for k,v in values.items():
        if np.shape(mc[k])!=(2,) or not np.isfinite(v).all() or min(v)<=0:
            raise ValueError('Invalid basal mitochondrial resource '+k)
    return values

def install_control(z,mc,expected=None):
    if mc['resources'].gate_reference:
        raise ValueError('Do not replace an explicitly prescribed gate reference')
    gates=resource_gates(z,mc)
    packet={k:a.tolist() for k,a in gates.items()}
    if expected is not None and expected!=packet:
        raise ValueError('Mitochondrial control does not match molecular inventory')
    mc.update(gates)
    return packet

def restore(bundle,z,h):
    p=bundle['profile']
    if digest(p)!=bundle['sha256'] or p['version']!='WT20_2-K4-tdp-return-20261215':
        raise ValueError('Molecular origin signature')
    ix=slots(h['nct_offset'],h['nrt_offset'],h['nrtshape'],h['shared_offset'])
    if p['indices']!=ix.tolist() or not np.array_equal(p['background'],z[[185,192,199,200,219,220]]):
        raise ValueError('Wrong background or molecular layout')
    a=np.asarray(p['values'])
    ref=np.array(p['renewal'])
    if a.shape!=ix.shape or a.min()<0 or ref.shape!=h['rnref'].shape or min(ref[:5])<=0:
        raise ValueError('Malformed molecular control')
    so=h['shared_offset']
    if not np.isfinite(a).all():raise ValueError('Nonfinite molecular control')
    total=float(z[so+28:so+32].sum())
    lipids=float(z[so:so+5].sum())
    stock=particles(z)
    total_free=z[564:566].sum()
    ready=(np.log(2)/(h['biov'][1]*86400)-ref[2:4]/h['lrv'][3])*h['biov'][4:6]
    efficiency=np.array(p['rp_loading_scale'])
    if (abs(ref[2:4].sum()-total_free)>1e-12 or min(ready)<=0 or efficiency.shape!=(80,) or
        not np.isfinite(efficiency).all() or min(efficiency)<=0):
        raise ValueError('Invalid paired control')
    h['rp_RNA_reference'][:]/=efficiency
    h['config'].update(RP_translation_effective_denominator_uM=h['rp_RNA_reference'].tolist(),
                       RP_loading_scale=efficiency.tolist())
    z[ix]=a
    if not np.array_equal(ref[2:4],z[564:566]):
        raise ValueError('Mismatched free local subunits')
    k=h['nrt_offset']+h['nrtshape'][3]
    C=h['biov'][0]
    if max(abs(z[k+3:k+8:4]-C*ready))>1e-12 or min(z[384:387])<=0 or z[384]>=h['spv'][0]*h['base'][384]:
        raise ValueError('Wrong cytoplasmic precursor inventory')
    if max(abs(z[k:k+8].reshape(2,4).sum(1)-C*z[390:392]))>1e-12:
        raise ValueError('Precursor projection')
    gate=min(1.,z[731]/h['rsv'][6])
    target=1+ref[11:13].mean()/(np.log(2)/(h['biov'][1]*86400))
    if (min(z[726:732])<=0 or z[730]<h['rsv'][5] or gate!=p['rna_gate'] or
        abs(z[675]-ref[5])>1e-12 or abs(z[675]*gate-target)>1e-12):
        raise ValueError('Wrong RNA stock or renewal capacity')
    rec=np.asarray(p['recycling_uM_s'],float)
    if (rec.shape!=(2,) or not np.isfinite(rec).all() or min(rec)<=0 or min(z[[513,686,687]])<=0
        or abs(rec[1]*h['nrv'][1]-rec[0])>1e-12
        or abs(rec[1]-z[513]/h['nrv'][2]-z[514]/h['nrv'][3])>1e-12):
        raise ValueError('Incompatible peptide control')
    h['nrref'][:]=rec
    h['config'].update(recycling_reference=rec.tolist())
    bind(z,h,stock,p['somatic_residues_uM_s'])
    h['config'].update(substrate_reference=h['subref'].tolist(),ISR_reference=h['isrref'].tolist(),
                       soma_free_reference=h['cybase'][:2].tolist())
    if abs(z[so:so+5].sum()-lipids)>1e-9 or min(z[so:so+11])<=0:
        raise ValueError('Lipid inventory or HNE profile')
    if (abs(z[so+28:so+32].sum()-total)>1e-10 or min(z[so+27:so+33])<=0 or
        not 0<z[so+9]<h['shared_config']['NADPH_reference'][0] or
        abs(z[so+48]*h['shared_config']['NADPH_reference'][9]-p['oxidative_PPP_uM_s'])>1e-9):
        raise ValueError('Inconsistent NADPH, pentose or peroxide control')
    if abs((z[6]+z[7])*z[320]-p['nuclear_reference'])>1e-12 or not 0<p['nuclear_reference']<1:
        raise ValueError('TDP control mismatch')
    # Fixed healthy-control references even on restart or perturbation.
    sensor=np.asarray(p['nutrient_AA_uM'])
    if (sensor.shape!=(2,) or not np.isfinite(sensor).all() or
        min(sensor)<=0 or not np.all(sensor==z[497]) or
        p['exchange_uM']!=h['sub'][0] or len(h['sub'])!=14):
        raise ValueError('Invalid nutrient control')
    h['sub'][12:14]=sensor
    # Restore using only the signed origin, never a checkpoint state.
    mc=mito_context(h)
    installed=install_control(z,mc,p['mito_resource_origin'])
    h['config']['mito_resource_origin']=installed
    return p['nuclear_reference'],ref

def mito_inventory(z,evaluate,h):
    # Absolute amounts, not concentrations. This is a control-only initial
    # condition. Keep all cumulative ledgers at zero and all host rates intact.
    mod=h['shared_module']
    mc=h['shared_context'][-2]
    if 'parent_context' in mc:
        mod=mod.parent
        mc=mc['parent_context'][-2]
    m=mod.M
    start=m.C.NS+m.M.NTOTAL
    if not mc['enabled'] or start!=159 or m.C.NS+m.HOST_START!=165:
        raise ValueError('Unexpected mitochondrial layout')
    q=slice(h['shared_offset']+start,h['shared_offset']+start+6)
    th,te,eta=mc['recycling'][:3]
    energy=np.minimum(1.,m.M.energy_gate(mc['p'],np.maximum(z[[120,136,282]],0.)))
    lys=min(1.,max(z[72],0.)*max(z[68],0.)/max(np.prod(mc['control0']),1e-30))
    if not (min(th,te,lys,*energy)>0 and 0<=eta<=1):
        raise ArithmeticError('No active mitochondrial recycling')
    z[q]=0.
    source=evaluate(z)[q].copy()
    if not np.isfinite(source).all() or min(source)<0 or np.any(source[3:]):
        raise ArithmeticError('Unexpected input into empty return pools')
    j=source[:3]
    z[q]=np.r_[j*th/(lys*energy),eta*j*te/energy]
    residual=evaluate(z)[q]
    if not np.isfinite(residual).all() or np.max(abs(residual))>1e-10:
        raise ArithmeticError('Mitochondrial inventory failed closure')
    return dict(delivery_zmol_s=j.tolist(),release_zmol_s=(eta*j).tolist(),
                inventory_zmol=z[q].tolist(),tau_s=[float(th),float(te)],yield_AA=float(eta),
                energy=energy.tolist(),lysosome=lys,price_ATP_per_AA=mc['export_price'])

def prepare(z,evaluate,h):
    v=h['sub']
    if len(v)!=14 or min(v[12:])<=0:raise ValueError('Missing nutrient references')
    saved=[(h[k],h[k].copy()) for k in ('cybase','isrref','subref','rp_RNA_reference','nrref')]
    mc=mito_context(h)
    original={k:mc[k] for k in ('AA0','G0','ribo0')}
    default=v[12:].copy()
    try:
        result=prepare_control(z,evaluate,h)
        result['legacy_resource_reference']={k:v.tolist() for k,v in original.items()}
        return result
    finally:
        mc.update(original)
        v[12:]=default
        for dest,value in saved:dest[:]=value

def recycling(z,evaluate,h):
    # Fusion coproducts are physical stocks. 688,689 are cumulative releases.
    # Determine the actual first-order coefficient at the control only.
    z[686:688]=1.
    probe=evaluate(z)
    coefficient=probe[688:690]
    formation=probe[686:688]+coefficient
    if not np.isfinite([formation,coefficient]).all() or min(formation)<=0 or min(coefficient)<=0:
        raise ArithmeticError('No finite fusion coproduct origin')
    z[686:688]=formation/coefficient
    actual=evaluate(z)
    # Includes individual excess RP removal, coproducts, and ISR turnover.
    if min(z[513],actual[516],actual[518])<=0:
        raise ArithmeticError('Inactive cytosolic peptide pool')
    z[513]*=actual[516]/actual[518]
    end=evaluate(z)
    rec=np.array([end[521],end[516]+end[517]])
    if (not np.isfinite(rec).all() or min(rec)<=0 or rec[0]>=h['subref'][0]
        or abs(rec[0]-h['nrv'][1]*rec[1])>1e-12):
        raise ArithmeticError('Invalid mature AA credit')
    h['nrref'][:]=rec
    return dict(formation_uM_s=formation.tolist(),release_per_s=coefficient.tolist(),
                basal_credit_uM_s=rec[0],disposal_ATP_uM_s=end[691])

def rna_return(z,evaluate,h):
    # Solve a positive basal state with the original external boundary,
    # controller, NMP activation kinetics and ATP price. Never called in RHS.
    v=h['rsv']
    live=evaluate(z)
    # Include CCA fragments and repair in soma-equivalent units exactly once.
    nuc=live[732]
    lys=live[727]+live[735]
    need=live[738]-live[731]
    probe=z.copy()
    probe[726:730]=1.
    probe[730:732]=v[5:7]
    test=evaluate(probe)
    k=test[734:738]
    j0=test[739]
    if (not np.isfinite(np.r_[k,j0,nuc,lys,need]).all() or min(k)<=0
        or min(j0,nuc,lys,need)<=0 or abs(j0-test[738])>1e-12):
        raise ArithmeticError('Neutral active RNA return required')
    recovered=v[7]*(nuc+lys)
    external=need-recovered
    nmp=v[5]+v[4]*(j0-external)
    # x = 1 - NTP/NTP0. On the active control branch NMP >= NMP0.
    # (j0 + x*NTP0/tau) * (1+x) = need. Use the stable positive root.
    b=v[6]/v[4]
    if external<=0 or nmp<v[5] or need<j0:
        raise ArithmeticError('Outside RNA control branch')
    x=2*(need-j0)/(b+j0+np.sqrt((b+j0)**2+4*b*(need-j0)))
    if not 0<=x<1:raise ArithmeticError('No positive RNA reserve')
    z[726:730]=np.array([nuc,lys,v[7]*lys,v[7]*lys])/k
    z[730:732]=nmp,v[6]*(1-x)
    if min(z[726:732])<=0:raise ArithmeticError('Unexpected empty RNA pool')
    return dict(need=need,nuclear=nuc,lysosomal=lys,recovered=recovered,
                external=external,nominal=j0,gate=1-x,coefficients=k.tolist())

def prepare_control(z,evaluate,h):
    h=dict(h,nct_module=evaluate.__globals__['nct_module'],nrt_module=evaluate.__globals__['nrt_module'],
           renewal=evaluate.__globals__['renewal'],coupled_translation=evaluate.__globals__['coupled_translation'])
    z=z.copy()
    no,off,so=h['nct_offset'],h['nrt_offset'],h['shared_offset']
    ix=slots(no,off,h['nrtshape'],so)
    stock=particles(z)
    history=[]
    previous=z.copy()
    # Handoff put bound messages back into the total. The local synthesis
    # equation acts on this total, hence its equilibrium is arrival / loss.
    total_free=z[564:566].sum()
    rp_ref=h['rp_RNA_reference']
    original=rp_ref.copy()
    rp=evaluate.__globals__['rp_production']
    for iteration in range(40):
        resource.local_split(z,h,total_free)
        install_control(z,mito_context(h))
        # Only update references between iterations of the neutral control.
        h['sub'][12:14]=z[497]
        # The first import solve must use gene-specific basal synthesis,
        # not the old instantaneous short-chain completion spike.
        if not iteration:rp_control(z,evaluate,h,stock)
        fit=nuclear.solve(z,evaluate(z),h)
        # 609 soma decay, 610 departure, 611 transit decay, 612 arrival.
        # 608 is delivery from nuclear export, linked to the same mRNA.
        d0=evaluate(z)
        if min(d0[609]+d0[610],d0[611]+d0[612],d0[613])<=0:
            raise ArithmeticError('Missing mRNA clearance')
        z[605]*=d0[608]/(d0[609]+d0[610])
        z[off+8*4+4]=z[605]
        z[606]*=evaluate(z)[610]/(d0[611]+d0[612])
        z[607]*=evaluate(z)[612]*(h['vs']/h['vp'])/d0[613]
        ref=resource.renewal(z,evaluate,h)
        # The old common multiplier ignored individual RP turnover. Infer
        # translation efficiency at control only, preserve mRNA and schedules.
        rp_control(z,evaluate,h,stock)
        v0=evaluate(z)
        supply=v0[1840:1920]
        demand=v0[396:398]-v0[568:570]+v0[566:568]
        needed=h['biov'][0]*rp.COPY*demand[rp.SUB]+v0[2000:2080]
        if min(supply.min(),needed.min())<=0 or np.any(v0[708:716]):
            raise ArithmeticError('Invalid RP origin')
        rp_ref[:]*=supply/needed
        rp_control(z,evaluate,h,stock)
        # At fixed nuclear RP stock each assembly flux is linear in its
        # own small/large rRNA precursor. Match both to maturation + delivery
        # with unchanged assembly constants. Never adjust the mature stocks.
        now=evaluate(z)
        sink=now[396:398]-now[568:570]+now[566:568]
        built=now[390:392]+sink
        if min(sink.min(),built.min())<=0 or np.any(now[684:686]) or np.any(now[714:716]):
            raise ValueError('Unbalanced or damaged export source')
        # Pol I is modulated by renewal. Processing is first order in the
        # common 47S stock at fixed energy. Verify both products explicitly
        # before inverting this single flux. No new source for either branch.
        production=now[392]
        process=production-now[384]
        if (not 0<process or not 0<production or np.any(now[678:681]) or np.any(now[708:711])
            or not np.allclose(now[385:387]+built,process,rtol=1e-10,atol=1e-18)):
            raise ValueError('Ambiguous processing of pre-rRNA')
        z[384]*=production/process
        if not 0<z[384]<h['spv'][0]*h['base'][384]:
            raise ArithmeticError('Invalid 47S origin or active disposal')
        z[385:387]*=sink/built
        if max(z[385:387]/h['base'][385:387])>=h['spv'][0]:
            raise ArithmeticError('Assembly requires surplus activation')
        queues=resource.queues(z,evaluate,h)
        install_control(z,mito_context(h))
        inventory=mito_inventory(z,evaluate,h)
        peptides=recycling(z,evaluate,h)
        salvage=rna_return(z,evaluate,h)
        pools=resource.pools(z,evaluate,h)
        h['sub'][12:14]=z[497]
        nuclear.guanylates(z,evaluate)
        gates=install_control(z,mito_context(h))
        d=evaluate(z)
        notes=review(z,d,h)
        step=float(np.max(abs(z[ix]-previous[ix])/(1+abs(z[ix]))))
        history.append(dict(iteration=iteration+1,step=step,nuclear=fit,local=queues,inventory=inventory,peptides=peptides,salvage=salvage,pools=pools,review=notes))
        if iteration%5==0:print('molecular pass',iteration+1,'step',round(step,10),'max residual',notes['max_rate'],flush=True)
        if step<2e-13 and notes['rna_balance']['max_fraction']<=1e-7:
            break
        previous[:]=z
    if step>=2e-13 or notes['rna_balance']['max_fraction']>1e-7:raise ArithmeticError('Molecular fixed point did not converge '+str(notes))
    if (max(abs(d[np.r_[384:392,1600:1680,off+h['nrtshape'][2]:off+h['nrtshape'][4]]]))>1e-12
        or max(abs(d[562:566]))>1e-12 or abs(z[564:566].sum()-total_free)>1e-12):
        raise ArithmeticError('Subunit origin '+str(d[384:392])+' '+str(d[562:566])+' '+str(max(abs(d[1600:1680]))))
    if not abs(d[384])<=1e-10*d[392] or d[678] or d[708]:
        raise ArithmeticError('Nonstationary 47S start')
    if notes['max_abs_rate_by_group']['transport_start']>1e-11:
        raise ArithmeticError('Nonstationary cargo movement')
    if max(abs(d[np.r_[330:332,2160+np.arange(1200).reshape(80,15)[:,:11].ravel(),PROJ_IDS]]))>1e-10:
        raise ArithmeticError('Somatic RP control did not converge')
    if max(abs(d[[498,532,533,536,10,11,327,333,337,367,368,369]]))>1e-10:
        raise ArithmeticError('Nonstationary nutrient or STMN2 control')
    # Freeze only the reference throughput. The actual G6PD rate stays dynamic.
    if (max(abs(d[so:so+11]))>1e-10 or
        max(abs(d[so+np.array([5,6,45])]))>1e-14):
        raise ArithmeticError('Lipid or aldehyde origin did not converge')
    red=so+np.r_[9,27:33,48]
    if max(abs(d[red]))>1e-9 or not 0<2*d[so+52] or abs(d[so+23]-2*d[so+52])>1e-9:
        raise ArithmeticError('Redox fixed point')
    if (max(abs(d[[513,514,515,686,687]]))>1e-12 or abs(d[521]-d[523])>1e-12 or d[501]<0):
        raise ArithmeticError('Unbalanced peptide origin or negative AA supply')
    if (max(abs(d[726:732]))>1e-12 or max(abs(d[675:678]))>1e-12 or
        abs(d[739]-salvage['external'])>1e-12 or d[740]!=0 or
        abs(d[742]-d[737]-2*d[738])>1e-12 or abs(d[392]-d[393])>1e-14):
        raise ArithmeticError('Unbalanced RNA origin')
    if max(abs(d[4542:4564]))>1e-8:
        raise ArithmeticError('Mito renewal not stationary '+str(d[4542:4564]))
    p=dict(mito_resource_origin=gates,rna_gate=min(1.,z[731]/h['rsv'][6]),recycling_uM_s=h['nrref'].tolist(),rp_loading_scale=(original/rp_ref).tolist(),somatic_residues_uM_s=float(h["subref"][0]),oxidative_PPP_uM_s=float(d[so+52]),nutrient_AA_uM=h['sub'][12:14].tolist(),exchange_uM=float(h['sub'][0]),version='WT20_2-K4-tdp-return-20261215',indices=ix.tolist(),values=z[ix].tolist(),
           background=z[[185,192,199,200,219,220]].tolist(),renewal=ref.tolist(),
           nuclear_reference=float((z[6]+z[7])*z[320]),status='conditional candidate')
    if h.get('tdp_origin') is not None:p['tdp_capture_origin']=dict(h['tdp_origin'])
    return dict(profile=p,sha256=digest(p),history=history)

def rna_balance(d,off):
    rates=np.asarray(d[off:off+680],float).reshape(85,8)
    if not np.isfinite(rates).all() or rates[:,5].min()<=0:
        raise ArithmeticError('Missing RNA source in active control')
    err=np.max(abs(rates[:,:5]),axis=1)/rates[:,5]
    return dict(max_fraction=float(err.max()),worst_index=int(err.argmax()),
                GAP43_source=float(rates[4,5]),GAP43_export=float(rates[4,7]),
                GAP43_fraction=float(err[4]),classes=len(err))

def review(z,d,h):
    no,off,so=h['nct_offset'],h['nrt_offset'],h['shared_offset']
    rp,rib,car=h['nrtshape'][2:5]
    ids=dict(mito_resource_origin=np.r_[4542:4564],rna_return_origin=np.r_[726:732],peptide_origin=[513,514,515,686,687],assembly_origin=np.r_[384:392,1600:1680,off+rp:off+car],pre47S=[384],transport_start=np.r_[390:392,off+np.arange(rp,rib).reshape(-1,4)[:,:3].ravel(),off+rib:off+car,no+19],
             RP_soma=np.r_[330:332,RP_IDS,PROJ_IDS],lipids=so+np.r_[0:7,10,45],redox_PPP=so+np.r_[9,27:33,48],nutrients=[498,532,533,536],STMN2=[10,11,12,323,324,325,327,333,335,337,367,368,369],RNA_export=off+np.arange(rp).reshape(-1,8)[:,:5].ravel(),mito_inventory_zmol_s=so+np.arange(159,165),guanylate=[499,500,576,577],NCT=no+nuclear.MOLECULES,
             RP_bound=off+np.arange(rp,car).reshape(-1,4)[:,1:3].ravel(),
             XPO1=[off+car+3,off+car+4],GSH=so+np.array([7,8,45,56,57,58]),
             amino_acids=np.r_[497,574,745:765],decoder=np.r_[575,765:1013],
             queues=np.r_[582:585,1013:1509],free_40_60=np.r_[562:566],local_message=[605,606,607],maintenance=np.r_[640:650,673],controller=np.r_[675:678])
    rates={k:float(np.max(abs(d[v]))) for k,v in ids.items()}
    mod=h['shared_module']
    mc=h['shared_context'][-2]
    if 'parent_context' in mc:
        mod=mod.parent
        mc=mc['parent_context'][-2]
    m=mod.M
    k=so+m.C.NS+m.HOST_START
    aux=mod.flux(z,mc['resources'],(h['subcontrol'][2],h['ltcontrol'][5]))
    path=dict(mito_renewal=d[k+4:k+6].tolist(),extra_NDPK=[fw-rv for fw,rv in aux],
              GSH_and_delivery=d[[so+68,so+67]].tolist(),
              redox=[0.,h['shared_context'][-1][4]*(d[so+26]+d[so+44])])
    return dict(rna_balance=rna_balance(d,off),extra_costs=path,local_RNA=z[605:608].tolist(),local_RNA_rates=d[605:608].tolist(),
                nct_projection_rates=d[no:no+24].tolist(),free_subunit_rates=d[562:566].tolist(),
                maintenance_rates=d[640:650].tolist(),max_rate=max(rates.values()),max_abs_rate_by_group=rates,
                guanylates_uM=z[[499,500,576,577]].tolist(),nuclear_RanGTP_uM=z[no+19]/h['nctv'][0],
                TDP_total=float(z[6]+z[7]),TDP_nuclear=float((z[6]+z[7])*z[320]),
                TDP_fraction=float(z[320]),TDP_total_rate=float(d[6]+d[7]),
                TDP_fraction_rate=float(d[320]),GSH_soma_reference_uM=z[so+56],
                free_ribosomes=z[564:566].tolist(),capacity=z[675:678].tolist(),
                aa_soma_uM=z[497],aa_local_uM=z[574],renewal_free_reference=h['rnref'][2:4].tolist())
