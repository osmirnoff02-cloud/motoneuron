"""[codex] 2026-12-13. G7 process ledger in reference uM * um^3 / s.

Read only reaction counters and membrane routes. Do not infer a single
reaction from a process pool derivative or the transport residual.
"""
import numpy as np

def budget(d,volume,acid_offset,cot,electrode,ck):
    na,k=cot
    source=d[148]+d[149]
    hydro=d[150]+d[151]+d[152]+d[155]+d[223]
    ak=d[153]
    calcium=d[143]+d[146]-d[144]-d[145]-d[244]+d[245]
    extrusion=0. if acid_offset is None else d[acid_offset+5]
    sodium=-d[224]-3*d[223]+d[226]+d[227]+extrusion+na
    potassium=-d[225]+2*d[223]+d[228]+k+electrode
    ans=volume*np.array([calcium,source-hydro+ak+ck,hydro-source-2*ak-ck,ak,sodium,potassium])
    ans[1:4]-=d[285:288]
    if ans.shape!=(6,) or not np.isfinite(ans).all():
        raise ArithmeticError('Malformed process reaction ledger')
    return ans

def compare(d,cap,reactions):
    ix=[134,136,137,138,219,220]
    border=d[[147,156,157,158,231,232]]
    observed=d[ix]*cap
    error=observed-border-reactions
    scale=np.maximum(1.,abs(observed)+abs(border)+abs(reactions))
    if not np.isfinite(error).all() or np.any(abs(error)>1e-8*scale):
        raise ArithmeticError('G7 independent process reaction mismatch Ca ATP ADP AMP Na K: '+repr(error.tolist()))
    return error
