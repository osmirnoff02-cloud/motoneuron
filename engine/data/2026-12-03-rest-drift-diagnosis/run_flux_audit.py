"""Rebuild the pinned host RHS and measure rRNA processing and assembly at saved states."""
from pathlib import Path
from contextlib import contextmanager
import argparse
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'data/2026-12-02-rest-aa-review'))
import execution_guard as guard

PARENT = ROOT / 'tmp/runtime-rest-fix005_claude/cont2-fornasiero-normal'


def block_at(hour, protocol_sha, parent=PARENT):
    index = hour - 241
    marker = parent / f'commit_{index:05d}.json'
    row = guard.read(marker)
    if row['index'] != index or row['end_s'] != hour * 3600 or row['protocol_sha256'] != protocol_sha:
        raise ValueError(f'Invalid parent block for {hour} h')
    guard.verify_entries(row['artifacts'], parent)
    cp = guard.read(parent / row['checkpoint'])
    if cp['time_s'] != row['end_s']:
        raise ValueError('Checkpoint time differs')
    return row, cp, (parent / row['checkpoint']).parent


@contextmanager
def replace_function(owner, name, new):
    saved = getattr(owner, name)
    setattr(owner, name, new)
    try:
        yield
    finally:
        setattr(owner, name, saved)


def audit_at(model, candidate, proto, cp, folder):
    import audit_host
    import numpy as np
    host = model.rt.rt.host
    original = host.bio_replace
    terms = {}

    def record(*args):
        result = original(*args)
        z, _, _, _, _, nuc, _, bio, _, atp0, _, _, bc, _, base, _ = args
        energy = max(z[120], 0.) / (nuc[8]+max(z[120], 0.)) * (nuc[8]+atp0)/atp0
        proc = max(0., z[384])/bio[2]*energy*bc[2]
        asm = result[3][26:28]+result[3][32:34]
        terms.update(transcription=float(result[3][28]), processing=float(proc),
            assembly=asm.tolist(), energy=float(energy), assembly_support=float(bc[2]),
            assembly_kit=z[388:390].tolist(), kit_reference=base[24:26].tolist(),
            assembly_time=float(bio[3]), fiveS_reference=float(base[23]), scale=float(bio[0]),
            pools=z[384:388].tolist(), transcription_support=float(bc[0]))
        return result

    with replace_function(host,'bio_replace',record):
        box = audit_host_codex.capture(model,candidate.candidate_options,proto['biological'],cp)
    candidate.candidate_verify(box['locals']['config'],proto['biological'])
    y, rate = box['state'], box['rhs']
    with np.load(sorted(folder.glob('final_rhs_*.npz'))[-1]) as ref:
        if not np.array_equal(y,ref['state']) or not np.array_equal(rate,ref['rhs']):
            raise ValueError('Reconstructed full state/RHS differs from committed reference')
    damage = rate[709:711]
    residual = rate[385:387] - (terms['processing']-np.asarray(terms['assembly'])-damage)
    if np.max(abs(residual)) > 1e-16:
        raise ArithmeticError(f'Unexplained rRNA flow {residual}')
    cols = box['locals']['state_columns']
    rp = host.individual_rp
    start = cols.index('nrt_RPSA_KPNB1_cytoplasmic_uM')-1
    nuclear = y[start:start+320].reshape(80,4)[:,3]
    normalized = nuclear/(rp.COPIES*terms['scale'])
    limiting=[]
    for sub in (0,1):
        indices=np.flatnonzero(rp.SUB==sub)
        order=indices[np.argsort(normalized[indices])[:3]]
        limiting.append([(rp.GENES[k],float(normalized[k])) for k in order])
    if not np.allclose([q[0][1] for q in limiting],terms['assembly_kit'],rtol=1e-13,atol=0):
        raise ValueError('Indexed nuclear pools do not match actual assembly input')
    terms.update(damage=damage.tolist(), net=rate[385:387].tolist(), residual=residual.tolist(),
                 limiting_nuclear_RP=limiting, full_rhs_bit_exact=True,
                 ATP_ADP=y[120:122].tolist(), GCN2_eIF2=y[532:534].tolist(),mTOR=float(y[536]))
    return terms


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hours',type=int,nargs='+',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    proto=guard.sealed_protocol(PARENT)
    protocol_sha=guard.sha(PARENT/'protocol.json')
    candidate=guard.load_candidate(proto)
    from storage import write
    args.output.mkdir(parents=True,exist_ok=False)
    print('Loading pinned model',flush=True)
    model=candidate.drv.load_model()
    for hour in args.hours:
        row,cp,folder=block_at(hour,protocol_sha)
        guard.verify_entries(guard.read(PARENT/row['sources']))
        terms=audit_at(model,candidate,proto,cp,folder)
        write(args.output/f'flux_{hour}h.json',dict(hour=hour,
            source=guard.sha(__file__),protocol_sha256=protocol_sha,
            checkpoint_sha256=row['artifacts'][row['checkpoint']],**terms))
        print('Audited',hour,terms['net'],terms['limiting_nuclear_RP'],flush=True)


if __name__=='__main__':
    main()
