"""[codex] 2026-12-02. Explicit fresh carbon closure, no late-state refitting.

REST-FIX-005 replaces obsolete CAR15 carbon construction references with the
current host's pre-carbon requests. The same construction rule applies to both
turnover branches. REST-FIX-002/003/004 stay explicit. REST-NUM-002 relaxes only
source-reviewed kinked flux counters, never physical pools. Old runs stay intact.
"""
import argparse
from dataclasses import replace
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import run_rest_v2 as drv
from storage import read, digest
import jacobian as signed_jacobian
spec=importlib.util.spec_from_file_location('_carbon_review_ndpk',
    ROOT/'data/2026-12-01-rest-equilibrium/run_rest_ndpkfix.py')
W=importlib.util.module_from_spec(spec);spec.loader.exec_module(W)
FIELDS=('reference_gly_ATP_uM_s','reference_ETC_H_uM_s',
        'reference_terminal_OX_uM_s','reference_ATP_uM')
# These slots are written as cumulative ledgers and never read by the RHS.
# Physical Cl, AA, charged tRNA and lysosomal ions are deliberately excluded.
COUNTERS=tuple(s+'_'+q for s in ('soma','process') for q in
    ('Cl_membrane_in_uM','Cl_membrane_out_uM','Cl_bath_added_uM','Cl_bath_removed_uM')) + (
    'AA_imported_uM','AA_exported_uM')


def columns_hash(cols):
    return hashlib.sha256(json.dumps(list(cols)).encode()).hexdigest()


def candidate_options(model,schedule,bio):
    out, record=W.ndpk_options(model,schedule,bio)
    fix=bio.get('carbon_fix')
    if not fix or fix.get('id')!='REST-FIX-005':raise ValueError('Explicit carbon fix required')
    red=out['shared_redox_parameters'];parent=red.parent
    changes={}
    for key in FIELDS:
        current=getattr(parent,key)
        old=list(current) if isinstance(current,(tuple,list)) else current
        if old!=fix['before'][key]:raise ValueError('Carbon parent reference changed: '+key)
        val=fix['after'][key]
        changes[key]=tuple(val) if isinstance(val,list) else val
    new=replace(parent,**changes)
    new.validate()
    out['shared_redox_parameters']=replace(red,parent=new)
    return out,record


def candidate_verify(config,bio):
    W.ndpk_verify(config,bio)
    parent=config['shared_redox']['parameters']
    for key in FIELDS:
        actual=parent[key]
        if isinstance(actual,tuple):actual=list(actual)
        if actual!=bio['carbon_fix']['after'][key]:raise ValueError('Missing carbon fix: '+key)


def check_layout(cols,protocol):
    nf=protocol['numerics_fix']
    if nf['ids']!=['REST-NUM-002','REST-NUM-003'] or columns_hash(cols)!=nf['columns_sha256']:
        raise ValueError('Unverified numerical layout; no integration performed')
    allowed=set(nf['counter_names'])
    if allowed!=set(COUNTERS):raise ValueError('Unexpected relaxed state')
    want=[nf['counter_atol'] if c in allowed else nf['physical_atol'] for c in cols]
    if protocol['atol']!=want:raise ValueError('Tolerance changed outside approved counters')
    if nf.get('jacobian_scheme')!='signed_physical_forward':raise ValueError('Unknown Jacobian scheme')


def configure_solver_kwargs(fun,local,protocol,kwargs):
    check_layout(local['state_columns'],protocol)
    kwargs=dict(kwargs)
    kwargs['jac']=signed_jacobian.make_jacobian(fun,protocol['atol'],protocol['rtol'],
        local['sparse_stats'],physical_offset=local['anchor'])
    return kwargs


def candidate_protocol(args,extra):
    # Reuse already reviewed explicit value records, with fresh-run semantics.
    p=W.ndpk_protocol(args,extra['rest_fix'],extra['inert_mask'],extra['counter_atol'],extra['ndpk_fix'])
    source=read(extra['carbon_fix']);entry=source['scenarios'][args.energy+'-'+args.turnover]
    if source.get('fix')!='REST-FIX-005' or not source['checks']['turnover_reference_equal']:
        raise ValueError('Not an audited shared carbon closure')
    p['driver_version']=2;p['author']='codex';p['date']='2026-12-02'
    p['biological']['carbon_fix']=dict(id='REST-FIX-005',before=entry['before'],after=entry['after'],
        source_file=str(extra['carbon_fix'].resolve()),source_sha256=digest(extra['carbon_fix']),
        rule=source['rule'])
    mask=read(extra['inert_mask']);cols=mask['columns']
    if not set(COUNTERS)<=set(cols):raise ValueError('Missing counter labels')
    physical=drv.PRECISION[args.precision][1];counter=extra['counter_atol']
    import math
    if not math.isfinite(counter) or not physical<counter<=1e-6:raise ValueError('Invalid counter atol')
    p['atol']=[counter if c in COUNTERS else physical for c in cols]
    p['numerics_fix']=dict(ids=['REST-NUM-002','REST-NUM-003'],physical_atol=physical,counter_atol=counter,
        counter_names=list(COUNTERS),n_relaxed=len(COUNTERS),columns_sha256=columns_hash(cols),
        jacobian_scheme='signed_physical_forward',
        rule='Only 8 passive Cl gross counters and 2 somatic AA exchange counters; physical pools retain strict tolerances.')
    p['solver']='BDF with full-column signed physical forward sparse Jacobian (REST-NUM-003)'
    c=p['candidate'];c['fixes']=[x for x in c['fixes'] if x!='REST-NUM-001']+['REST-FIX-005','REST-NUM-002','REST-NUM-003','REST-INFRA-002']
    c.update(codex_wrapper=str(Path(__file__).resolve()),codex_wrapper_sha256=digest(__file__),
        driver_v2_sha256=digest(drv.__file__),carbon_scope='Fresh reference closure; never from a prepared checkpoint')
    return p


def main():
    p=drv.parser()
    for name in ('rest-fix','ndpk-fix','carbon-fix','inert-mask'):p.add_argument('--'+name,type=Path)
    p.add_argument('--counter-atol',type=float)
    a=p.parse_args();keys=('rest_fix','ndpk_fix','carbon_fix','inert_mask','counter_atol')
    extra={k:getattr(a,k) for k in keys}
    for k in keys:delattr(a,k)
    if a.resume:
        if any(v is not None for v in extra.values()):raise ValueError('Resume uses sealed settings')
        if 'carbon_fix' not in read(a.output/'protocol.json')['biological']:
            raise ValueError('Legacy runs require their original driver')
    elif any(v is None for v in extra.values()):raise ValueError('New candidate requires all five fix inputs')
    drv.options=candidate_options;drv.verify_config=candidate_verify;drv.verify_solver_layout=check_layout
    drv.configure_solver_kwargs=configure_solver_kwargs
    if not a.resume:drv.new_protocol=lambda args:candidate_protocol(args,extra)
    drv.execute(a)


if __name__=='__main__':main()
