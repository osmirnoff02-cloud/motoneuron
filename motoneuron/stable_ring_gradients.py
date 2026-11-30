"""Arithmetic-only pilot for axial gradients between nodes sharing a stored mean."""
import hashlib
import inspect
from pathlib import Path
from textwrap import dedent

import numpy as np

SOURCE_SHA256 = 'c07d3a72cfd0c58cfb14d7bb722ea58a0f3f7c4e61f9ec70bcf8583be0c02717'


def gradients(coupling, state):
    # Soma and the process mean are stored directly. The last ring offset is
    # determined by conservation with its field's native area or water weights.
    fields=np.array([0,5,6])
    stored=state[coupling.offset:coupling.offset+7*(coupling.K-1)].reshape(7,coupling.K-1)[fields]
    weights=coupling.weights[fields]
    last=-np.sum(stored*weights[:,:-1],axis=1)/weights[:,-1]
    offsets=np.column_stack((stored,last))
    soma=state[[185,199,200]]
    mean=state[[192,219,220]]
    return np.column_stack(((soma-mean)-offsets[:,0],offsets[:,:-1]-offsets[:,1:]))


def install(module):
    path=Path(module.__file__)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SOURCE_SHA256:
        raise ValueError('Unreviewed transport source')
    assert tuple(module.SOMA[i] for i in (0,5,6))==(185,199,200)
    assert tuple(module.PROCESS[i] for i in (0,5,6))==(192,219,220)
    native=module.Coupling.finish
    old=dedent(inspect.getsource(native))
    substitutions=[
        ("cable=self.G*(v[0,:-1]-v[0,1:])",
         "differences=gradients(self,z)\n    cable=self.G*differences[0]"),
        ("ion_diff=m['D_ion_um2_s']*self.q*(v[5:,:-1]-v[5:,1:])",
         "ion_diff=m['D_ion_um2_s']*self.q*differences[1:]"),
        ("tail = node_rate[1:-1] - mean",
         "tail = transport[1:-1] - np.dot(self.weights[f],transport[1:]) if f==0 else node_rate[1:-1] - mean")]
    edited=old
    for key,replace in substitutions:
        if edited.count(key)!=1:raise ValueError('Unverified source expression: '+key)
        edited=edited.replace(key,replace)
    local={}
    exec(compile(edited,'<signed stable ring gradients>','exec'),dict(vars(module),gradients=gradients),local)
    stable=local['finish']
    def finish(self,state,host_derivative):
        if self.K==1:return native(self,state,host_derivative)
        return stable(self,state,host_derivative)
    module.Coupling.finish=finish
    return dict(unchanged_source_sha256=SOURCE_SHA256,derived_finish_sha256=hashlib.sha256(edited.encode()).hexdigest(),
                arithmetic='Compute axial voltage/Na/K differences from stored contrasts; remove common voltage reaction before computing voltage contrasts. All adenylate reaction and aqueous flow expressions retain original arithmetic. K=1 retains the full original function.')

