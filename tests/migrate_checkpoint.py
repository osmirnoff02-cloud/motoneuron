"""Migrate a verified pre-redox checkpoint using the unchanged release overlay."""
import argparse,copy,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from motoneuron import interface as m
from motoneuron import checkpoint_layout as layout

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('checkpoint',type=Path,nargs='?')
    p.add_argument('--create-parent',action='store_true')
    p.add_argument('--case',default='legacy-C1-G0')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();out=a.output.resolve()
    if out.is_relative_to(ROOT) and not out.is_relative_to(ROOT/'outputs'):
        p.error('Inside the repository, output must be below outputs/')
    out.mkdir(parents=True,exist_ok=False)
    if a.create_parent:
        import numpy as np
        sg=m.rt.rt.r.schedule([(0.,.005,0.,1.,0.)])
        o=m.options(sg,a.case);o['shared_redox_parameters']=o['shared_redox_parameters'].parent
        prepared=layout.prepare(m.rt.rt.host,m.api,sg,o)
        (out/'parent_config.json').write_text(json.dumps(prepared['config'],indent=2,default=str),encoding='utf8')
        print('Starting full 4,715-state parent',flush=True)
        result=m.api.run_integrated_neuron(sg,**o,output_step_s=.001,max_step_s=.001,rtol=1e-8,atol=1e-10,
            solver_method='BDF',solver_sparse_jacobian=True,center_solver_coordinates=True,retain_dense_solver_output=False)
        assert result['state'].shape[1]==4715 and np.isfinite(result['state']).all()
        (out/'checkpoint.json').write_text(json.dumps(result['checkpoint'],indent=2,allow_nan=False),encoding='utf8')
        print('Parent completed',flush=True)
        return
    if a.checkpoint is None:p.error('Supply a parent checkpoint or --create-parent')
    source=json.loads(a.checkpoint.read_bytes())
    sg=m.rt.rt.r.schedule([(source['time_s'],source['time_s']+.005,0.,1.,0.)])
    o=m.options(sg,a.case)
    # The same loaded host, facade and adapter are used; no duplicate source tree.
    migrated,target,report=layout.migrate(m.rt.rt.host,m.api,m.rt.A,sg,o,source)
    assert report['source_states']==4715 and report['target_states']==4727
    assert report['preserved_tail_states']==101
    rejected=[]
    for field in ('endolysosome','lysosome','branched_transport','time_s'):
        bad=copy.deepcopy(source)
        if field=='time_s':bad[field]+=1.
        else:bad[field]['offset']+=1
        try:layout.migrate(m.rt.rt.host,m.api,m.rt.A,sg,o,bad)
        except ValueError:rejected.append(field)
        else:raise AssertionError('Accepted corrupted '+field)
    for filename,value in [('checkpoint.json',migrated),('migration.json',dict(report,rejected_corruption=rejected))]:
        (out/filename).write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf8')
    print(json.dumps(report))
if __name__=='__main__':main()
