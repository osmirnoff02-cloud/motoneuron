"""[codex] 2026-12-02. REST-NUM-003: full physical forward Jacobian away from zero.

Derived from the native complete-column sparse Jacobian. A negative physical
state is probed in the negative direction: a tiny negative round-off value
must not be differentiated across max(x, 0) with a much larger positive step.
All columns and every nonzero derivative are retained. No state projection,
clamping, sparsity guess, RHS change or tolerance relaxation occurs here.
"""
import numpy as np
from scipy.sparse import csc_matrix


def difference_steps(y,atol,rtol,physical_offset=None):
    physical=y if physical_offset is None else y+physical_offset
    scale=np.maximum(abs(physical),np.asarray(atol)/rtol)
    direction=np.where(physical<0.,-1.,1.)
    trial=y+direction*np.sqrt(np.finfo(float).eps)*np.maximum(abs(y),scale)
    increment=trial-y if physical_offset is None else (trial+physical_offset)-physical
    if np.any(increment==0) or not np.isfinite(increment).all():
        raise ArithmeticError('Physical finite difference increment vanished or is nonfinite')
    return trial,increment


def make_jacobian(fun,atol,rtol,stats,*,physical_offset=None):
    stats['strategy']='full_columns_signed_physical_forward_REST_NUM_003'
    def jac(t,y):
        f=fun(t,y);n=len(y);values=[];indices=[];ptr=[0]
        trial,increment=difference_steps(y,atol,rtol,physical_offset)
        for j in range(n):
            q=y.copy();q[j]=trial[j];v=(fun(t,q)-f)/increment[j]
            k=np.flatnonzero(v)
            indices.extend(k);values.extend(v[k]);ptr.append(len(values))
        stats['calls']+=1;stats['rhs_evaluations']+=n+1;stats['last_nnz']=len(values)
        return csc_matrix((values,indices,ptr),shape=(n,n))
    return jac
