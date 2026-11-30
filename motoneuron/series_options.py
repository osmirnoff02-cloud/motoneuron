"""Build schedules for the six-topic long series from the archived host protocols."""
import numpy as np
from dataclasses import dataclass, fields, replace

def schedule(rt, job, start, end):
    origin=job['protocol_origin_s']
    if not origin <= start < end:
        raise ValueError('Segment lies outside its prepared timeline')
    kind=job['stimulus']
    if kind=='prepare':
        return rt.rt.r.schedule([(start,end,0.,1.,0.)])
    if kind not in ('rest','repeated','continuous'):
        raise ValueError('Unknown long schedule '+kind)
    hours=(end-origin)/3600.
    schedules={name:rt.rt.shared.previous.prior.schedule(name,origin,hours)
               for name in ('control','repeated','continuous')}
    rows=schedules['control' if kind=='rest' else kind]
    # Make the trial and control visit exactly the same segment boundaries.
    cuts=[start,end]+[float(t) for a in schedules.values() for t in a[:,:2].ravel()]
    # Preserve actual load/release boundaries. These additional cuts allow the
    # full host to export intermediate checkpoints, with no physical reset.
    cuts += [origin+v for v in (300.,600.,1800.,3600.,6*3600.,12*3600.) if start<origin+v<end]
    cuts += list(np.arange(origin+86400.,end,86400.))
    # NCT preparation is measured from physical construction time zero.
    # Store exact absolute stops alongside the 300 s-origin load endpoints.
    cuts += [3600.*h for h in (24,72,96,168,312,336,504,528,600,672) if start<3600.*h<end]
    cuts=sorted(set([float(t) for t in cuts if start<=t<=end]))
    out=[]
    for row in rows:
        lo,hi=max(float(row[0]),start),min(float(row[1]),end)
        if hi<=lo:continue
        boundary=[lo]+[t for t in cuts if lo<t<hi]+[hi]
        for a,b in zip(boundary,boundary[1:]):
            r=np.array(row,copy=True);r[:2]=a,b;out.append(r)
    out=np.asarray(out)
    if out.ndim!=2 or out[0,0]!=start or out[-1,1]!=end or not np.array_equal(out[:-1,1],out[1:,0]):
        raise ValueError('Incomplete intervention timeline')
    return out

def apply_forcing(o,segments,settings):
    """Translate only explicitly requested native controls; phase changes use real checkpoints."""
    allowed={'lysosome_pump','lysosome_export','endo_controls','aggregate_lysosome_support','active_H2O2','lysosome_pump_inputs','somatic_AA_supply'}
    if set(settings)-allowed:raise ValueError('Unknown forcing '+str(set(settings)-allowed))
    if 'lysosome_pump' in settings:
        if 'lysosome_parameters' not in o:raise ValueError('Missing lysosomal pump')
        o['lysosome_schedule']=[dict(start_s=a,end_s=b,controls={'pump_support':settings['lysosome_pump']}) for a,b in segments[:,:2]]
    if 'lysosome_pump_inputs' in settings:
        if 'lysosome_parameters' not in o or 'lysosome_schedule' in o:raise ValueError('Missing pump or overlapping controls')
        values=settings['lysosome_pump_inputs']
        if not values or set(values)-{'pump_sat_rel','pump_dG_kT'}:raise ValueError('Unknown reference clamp')
        o['lysosome_schedule']=[dict(start_s=a,end_s=b,controls=dict(values)) for a,b in segments[:,:2]]
    if 'lysosome_export' in settings:
        controls=np.c_[segments[:,:2],np.ones((len(segments),6))]
        controls[:,4]=settings['lysosome_export']
        o['nuclear_recycling_schedule']=controls
    if 'endo_controls' in settings:
        if 'endolysosome_parameters' not in o:raise ValueError('Missing endolysosome branch')
        o['endolysosome_schedule']=[dict(start_s=a,end_s=b,controls=dict(settings['endo_controls'])) for a,b in segments[:,:2]]
    if 'active_H2O2' in settings:
        o['shared_redox_schedule']=np.c_[segments[:,:2],np.ones(len(segments)),
            np.where(segments[:,2]>0,settings['active_H2O2'],1.),np.ones(len(segments))]
    if 'somatic_AA_supply' in settings:
        level=settings['somatic_AA_supply']
        if level not in (0.,1.) or o.get('substrate_schedule_input') is not None:
            raise ValueError('Unexpected amino-acid supply or overlapping schedule')
        o['substrate_schedule_input']=np.c_[segments[:,:2],np.full(len(segments),level),np.ones((len(segments),2))]
    if 'aggregate_lysosome_support' in settings:
        # Native E5 host protocol uses column 9 for this aggregate lysosome intervention.
        if segments.shape[1]<=12:raise ValueError('Incomplete host segment')
        segments[:,9]=settings['aggregate_lysosome_support']
    return o

def configure(o, rt, api, spec):
    red=o['shared_redox_parameters']
    parent=red.parent
    if 'AA_exchange_s' in spec or 'other_basal_GTP_use_uM_s' in spec:
        substrate=o.get('substrate_parameters') or api.TranslationSubstrateParameters()
        o['substrate_parameters']=replace(substrate,**{k:spec[k] for k in ('AA_exchange_s','other_basal_GTP_use_uM_s') if k in spec})
    if not spec.get('mito',True):parent=replace(parent,mito_enabled=False)
    if not spec.get('ndpk',True):parent=replace(parent,mito_resources=replace(parent.mito_resources,ndpk_factor=0.))
    if 'mito_parameters' in spec:
        changes=spec['mito_parameters']
        if not changes or set(changes)-{'flux_gain','calcium_damage_per_d','protein_half_life_d','proteolysis_aa_yield'}:
            raise ValueError('Undeclared mitochondrial parameter')
        parent=replace(parent,mito_parameters=replace(parent.mito_parameters,**changes))
    if 'mito_mass_scale' in spec:parent=replace(parent,mito_mass_scale=spec['mito_mass_scale'])
    if spec.get('prescribed_AA_packets_off'):
        parent=replace(parent,fixed_soma_AA_influx_uM_s=0.,fixed_local_AA_influx_uM_s=0.)
    if 'external_supply' in spec:parent=replace(parent,carbon_external_support=spec['external_supply'])
    if 'PPP_reserve_fold' in spec:parent=replace(parent,PPP_reserve_fold=spec['PPP_reserve_fold'])
    if 'HK_activity' in spec:
        parent=replace(parent,carbon_HK_activity=spec['HK_activity'])
    if 'hk_capacity' in spec:
        @dataclass(frozen=True)
        class SplitResourceHK(type(parent),rt.A.C.SplitHKCarbonCouplingParameters):
            pass
        physical={f.name:getattr(parent,f.name) for f in fields(parent)}
        parent=SplitResourceHK(**physical,hk_capacity=spec['hk_capacity'],hk_gly_ATP_ceiling=spec['hk_gly_ATP_ceiling'])
        parent.validate()
    changed_budget={k:spec[k] for k in ('oxygen_recovery_s','oxygen0_uM','proton_reserve_uM') if k in spec}
    if changed_budget:
        budget=o.get('budget_parameters') or api.BudgetParameters()
        o['budget_parameters']=replace(budget,**changed_budget)
    o['shared_redox_parameters']=replace(red,parent=parent)
    if spec.get('lysosome')=='off':o.pop('lysosome_parameters')
    if 'lysosome_budget' in spec:
        lys=o['lysosome_parameters']
        o['lysosome_parameters']=replace(lys,module_parameters=dict(lys.module_parameters,budget=spec['lysosome_budget']))
    if spec.get('endolysosome')=='off':o.pop('endolysosome_parameters')
    if spec.get('endolysosome')=='observer':o['endolysosome_parameters']=replace(o['endolysosome_parameters'],mode='observer')
    if 'endo_module' in spec:
        en=o['endolysosome_parameters']
        o['endolysosome_parameters']=replace(en,module_parameters=replace(en.module_parameters,**spec['endo_module']))
    if 'NCT_profile' in spec:
        c=o['nuclear_transport_parameters'].competitor_total_uM
        nct=api.NuclearTransportParameters() if spec['NCT_profile']=='legacy' else api.janes_transport_scenario(spec['NCT_profile'])
        o['nuclear_transport_parameters']=replace(nct,competitor_total_uM=c)
    if 'competitor_uM' in spec:o['nuclear_transport_parameters']=replace(o['nuclear_transport_parameters'],competitor_total_uM=spec['competitor_uM'])
    context=spec.get('NCT_resource_context','joint-carbon')
    if context=='base':
        o.pop('shared_redox_parameters')
    elif context=='redox':
        o['shared_redox_parameters']=api.RedoxSupplyParameters()
    elif context!='joint-carbon':raise ValueError('Unknown NCT resource context '+context)
    return o
