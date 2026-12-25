"""[codex] 2026-12-13. N06.2.2. Partition a fixed control demand in reference uM/s.
No input is a pool derivative. Changes in actual service demand after t0 remain payable.
"""
import hashlib,json
import numpy as np

SITES=((120,125),(136,150),(282,289))
OWNERS=('translation_net','mito_renewal','extra_NDPK','GSH_and_delivery','redox')
def signature(profile):
    return hashlib.sha256(json.dumps(profile,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()

def check(a,b,what):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or not np.isfinite([a,b]).all() or not np.allclose(a,b,rtol=1e-11,atol=2e-10):
        raise ArithmeticError(what+' '+repr((a,b)))

def record(a,stage,d):
    a[stage]=d[[125,150,289]].tolist()

def detail(a,h,d):
    s=h['shared_offset']
    mod=h['shared_module']
    if 'parent_context' in h['shared_context'][-2]:mod=mod.parent
    m=mod.M
    b=s+m.C.A.NS
    k=s+m.C.NS+m.HOST_START
    ctx=h['shared_context']
    if 'parent_context' in ctx[-2]:ctx=ctx[-2]['parent_context']
    vr=ctx[-2]['vr']
    v=ctx[-1]
    # Independent reaction ledgers. Guard the conversion from amount to rates
    # per reference volume. ATP equivalents from tRNA charging and GTPase
    # work must not be counted again at the NDPK step.
    check(d[k+4:k+7]@vr,d[k+10]+d[k+12],'mitochondria service + translation')
    check(d[k+2:k+4]@vr[:2],d[k+11]+d[k+13],'mitochondria GTP')
    check(d[k+10:k+12],np.repeat(2*d[k+9],2),'mitochondria charging/elongation')
    check(d[[s+68,s+67]],[2*d[s+59]+3*v[17]*(d[s+66]+d[s+71]),3*v[17]*(d[s+65]+d[s+70])],'GSH and AA')
    check(d[[509,510,511,594]], [2*d[504],d[507],d[508],2*d[589]],'NDPK and local charging')
    check(d[[124,149,301]],3*d[b+14:b+38:8],'gross glycolytic ATP')
    check(d[b+17:b+41:8],d[b+13:b+37:8],'HK')
    a['independent']=dict(mito_volume_um3=vr.tolist(),mito_ATP_amount=float(d[k+4:k+7]@vr),
          mito_charging_amount=d[k+10],mito_service_amount=d[k+12],mito_GTP_amount=d[k+11]+d[k+13],
          GSH_soma_ATP=2*d[s+59],GSH_process_ATP=2*d[s+20]*v[4],
          NDPK_all_net=[d[507]-d[508],d[592]-d[593]],charging_soma_local=d[[509,594]].tolist())
    context=h['lys_coupling']
    lys=context.branch.cost_ref if context is not None and context.branch.p.budget=='replace' else 0.
    a.update(allocated=[float(sum(d[i] for i in (256,329,341,402,496,561)))+lys,float(d[266]),0.],
        HK=d[b+17:b+41:8].tolist(),mito=d[k+4:k+7].tolist(),gly=d[b+14:b+38:8].tolist(),
        terminal_rate=d[282:285].tolist())
    return dict(a)

def freeze(q,background):
    # Use only the intact control. Check the named shared costs against the
    # independent change of the general ledger before permitting replacement.
    a=q['atp_ledger']
    shared=q['origin_review']['extra_costs']
    if set(shared)!=set(OWNERS[1:]):raise ValueError('Shared ledger scope')
    matrix={k:[*shared[k],0.] for k in shared}
    check(a['mito'][:2],shared['mito_renewal'],'mitochondrial ATP sources')
    matrix['mito_renewal']=a['mito']
    check(np.sum(list(matrix.values()),axis=0)+a['HK'],np.subtract(a['after'],a['before']),'duplicate/missing shared cost')
    check(a['after'],a['end'],'lysosome net cost at control')
    check(a['base'],a['ref'],'non-neutral background')
    matrix['translation_net']=np.subtract(a['before'],a['base']).tolist()
    check(matrix['translation_net'][2],0.,'unexpected terminal cost')
    profile=dict(version='inclusive_control_v1',background=background,molecular=q['config']['molecular_profile'],
                 ref=a['ref'],allocated=a['allocated'],owners=matrix)
    packet=dict(profile=profile,sha256=signature(profile))
    validate(packet,profile['molecular'],background)
    return packet

def validate(packet,molecular,background):
    p=packet['profile']
    if (signature(p)!=packet['sha256'] or p['version']!='inclusive_control_v1'
        or not molecular or p['molecular']!=molecular or p['background']!=background
        or set(p['owners'])!=set(OWNERS)):raise ValueError('ATP control identity')
    rows=np.array([p['owners'][k] for k in OWNERS]+[p['allocated'],p['ref']],float)
    if rows.shape!=(7,3) or not np.isfinite(rows).all():raise ValueError('Invalid ATP ledger')
    replace=rows[:5].sum(axis=0)
    if np.any(rows[-1]<=0) or np.any(rows[-2]<0) or np.any(replace<0) or np.any(rows[-2]+replace>rows[-1]):
        raise ValueError('Baseline ATP overdraw')
    return replace/rows[-1]

def apply(d,ratio,base):
    # Block an inconsistent model where previous owners already exceed
    # the remaining demand. Lysosomal baseline cost is reserved at freeze.
    if (sum(d[i] for i in (256,329,341,402,496,561))>base[0]*(1-ratio[0])+1.e-9
            or d[266]>base[1]*(1-ratio[1])+1.e-9):
        raise ArithmeticError('Live background overdraw')
    for j,(idx,counter) in enumerate(SITES):
        value=ratio[j]*base[j]
        d[idx]+=value
        d[idx+1]-=value
        d[counter]-=value
