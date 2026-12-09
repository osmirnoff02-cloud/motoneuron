"""[codex] 2026-12-02. Independent one-RHS audit; never integrates or resets a run."""
import argparse
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / 'data'
sys.path.insert(0, str(D / '2026-12-01-rest-driver'))
from storage import committed, read, write, digest


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class StopCapture(Exception):
    pass


def capture(model, options, bio, cp=None, trace_stages=False, inspect_callback=None):
    import numpy as np
    t = float(cp['time_s']) if cp else 0.
    sg = model.rt.rt.r.schedule([(t, t + .001, 0., 1., 0.)])
    opt, _ = options(model, sg, bio)
    host = model.rt.rt.host
    original = host.solve_ivp
    coupling = sys.modules['_stable_mito_integration21']
    old_calculate = coupling.calculate
    box = {'stages': []}

    def spy(z, old, off, mc, controls):
        result = old_calculate(z, old, off, mc, controls)
        box['mito_args'] = (z.copy(), old.copy(), off, mc, controls.copy())
        box['mito_result'] = result
        return result

    last = {}
    def trace(frame, event, arg):
        if frame.f_code.co_name != 'rhs' or frame.f_code.co_filename != host.__file__:
            return None
        if event in ('line', 'return'):
            for name in ('old', 'ions', 'matrices', 'recovered', 'budgeted', 'worked', 'result'):
                value = frame.f_locals.get(name)
                if isinstance(value, np.ndarray) and len(value) > 150:
                    ids = [120,121,122,123,124,125,136,137,138,148,149,150]
                    ids += [j for j in (249,259,282,283,288,289,301,302) if j<len(value)]
                    v = value[ids].copy()
                    if name not in last or not np.array_equal(v,last[name]):
                        box['stages'].append(dict(line=frame.f_lineno, name=name, indices=ids, values=v.tolist()))
                        last[name] = v
        return trace

    def stop(fun, span, state, *args, **kwargs):
        loc = inspect.currentframe().f_back.f_locals
        box['locals'] = loc.copy()
        box['state'] = state + loc['anchor']
        if cp is not None and not np.array_equal(box['state'], cp['state']):
            raise ValueError('Checkpoint state changed')
        coupling.calculate = spy
        if trace_stages: sys.settrace(trace)
        try:
            box['rhs'] = fun(span[0], state)
        finally:
            sys.settrace(None)
            coupling.calculate = old_calculate
        if inspect_callback is not None:
            inspect_callback(box, fun, span, state)
        raise StopCapture()

    host.solve_ivp = stop
    try:
        model.api.run_integrated_neuron(sg, **opt, checkpoint=cp, output_step_s=.0005,
            max_step_s=.0005, rtol=1e-8, atol=1e-10, solver_method='BDF',
            solver_sparse_jacobian=False, center_solver_coordinates=True,
            retain_dense_solver_output=False)
    except StopCapture:
        pass
    finally:
        host.solve_ivp = original
        coupling.calculate = old_calculate
    if 'rhs' not in box: raise RuntimeError('RHS not captured')
    return box


def summarize(box):
    import numpy as np
    loc=box['locals']; z=box['state']; dz=box['rhs']; cols=loc['state_columns']
    mz,old,off,mc,ctrl=box['mito_args']
    vals=[dict(index=i,column=cols[i],value=float(z[i]),rate=float(dz[i])) for i in range(len(z))
          if ('ATP' in cols[i] or 'ADP' in cols[i] or 'GTP' in cols[i] or 'glycol' in cols[i]
              or 'proton' in cols[i] or 'OX' in cols[i] or 'carbon_' in cols[i] or 'exchange' in cols[i])]
    f=box['mito_result'][0]
    return dict(states=len(z),fingerprint=loc['fingerprint'],config=loc['config'],
        ATP=z[[120,136,282]],ADP=z[[121,137,283]],GTP=z[[499,576]],
        ATP_rate=dz[[120,136,282]],ADP_rate=dz[[121,137,283]],
        ETC_request=old[[249,259,302]],ETC_actual=dz[[249,259,302]],
        ETC_reference=mc['OXref'],ETC_ratio=old[[249,259,302]]/mc['OXref'],
        mito_rate=f['d'],mito_biogenesis=f['biogenesis'],mito_damage=f['damage'],
        stages=box['stages'],selected_columns=vals,
        local_arrays={k:loc[k] for k in ('budgetref','ionbase','ctx','shared_offset','water_scale') if k in loc and k!='ctx'},
        notes='One exact RHS, not a trajectory. Stage trace is before each Python line executes.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,required=True)
    p.add_argument('--times',type=float,nargs='+',default=[0.])
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if a.output.exists(): raise FileExistsError(a.output)
    a.output.mkdir(parents=True)
    proto=read(a.run/'protocol.json'); bio=proto['biological']
    wrapper=load(D/'2026-12-01-rest-equilibrium/run_rest_ndpkfix.py','_review_ndpk_wrapper')
    opts=wrapper.ndpk_options if 'ndpk_fix' in bio else wrapper.rfx.fixed_options
    print('Loading model',flush=True); model=wrapper.drv.load_model()
    rows=committed(a.run)
    for t in a.times:
        cp=None
        if t:
            row=next(r for r in rows if r['end_s']==t)
            cp=read(a.run/row['checkpoint'])
        print('Capturing',t,flush=True)
        box=capture(model,opts,bio,cp,trace_stages=True)
        report=summarize(box)
        report.update(author='codex',date='2026-12-02',source_run=str(a.run),time_s=t,
            script_sha256=digest(__file__))
        write(a.output/f'audit_{t:g}.json',report)
        import numpy as np
        np.savez_compressed(a.output/f'rhs_{t:g}.npz',state=box['state'],rhs=box['rhs'],columns=np.asarray(box['locals']['state_columns']))
        print(json.dumps({k:report[k] for k in ('states','ATP','ADP','ATP_rate','ETC_ratio')},default=lambda x:x.tolist()),flush=True)


if __name__=='__main__': main()
