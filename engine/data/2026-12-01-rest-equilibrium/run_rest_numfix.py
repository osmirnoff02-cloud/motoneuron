"""[claude] 2026-12-02. REST-NUM-001: vector absolute tolerance for inert observer columns.

N06.2.4 / N17.1.3.  Numerical setting, not an equation change.  Runs the Codex rest
driver through run_rest_fix.py (REST-FIX-002/003 unchanged, same closure, same
'biological' block) and changes only the absolute tolerance vector handed to the host.

Defect (stiffness_probe.py, 2026-12-02): after ~3-3.5 h of preparation BDF steps
fall from <=150 s to 1-4 s and the Jacobian is re-evaluated every few steps; Newton
diverges even with a fresh Jacobian.  The diverging components are gross-flux ledger
counters with kinked rates exactly at the rest point: passive chloride
Cl_bath_added/removed and Cl_membrane_in/out (max(+-flux, 0),
data/2026-11-11-kcnq-passive/passive_chloride.py lines 49-52) and the translation
AA_imported/AA_exported counters (max(+-(A - A0), 0), substrates.py line 79).  Their
net fluxes are smooth; at rest the net tends to zero, so the counters sit on the kink.
These columns are 'inert': perturbing them changes no derivative, so they cannot
influence any physical state.  With atol 1e-10 their error scale is ~1e-9 and they force
the step size.  Probe from the same 5 h checkpoint: 120 s needed 36 steps, 6 Jacobians and
13 Newton failures; with atol 1e-8 for inert columns 600 s needed 30 steps, 1 Jacobian and
no failure.

Fix: protocol['atol'] becomes a 4727-vector -- the protocol's own atol (normal 1e-10,
tight 1e-11) for every column that is not inert, and --inert-atol for columns inert in
every classification of build_inert_mask.py.  rtol and all physical tolerances are
unchanged.  The host accepts a vector natively (model_contracts_codex.solver_atol), and
the driver passes protocol['atol'] unchanged, so a resume by any wrapper applies the
same vector.  The solver column order is checked against the mask after every block,
before the commit.  Host balance checks that read the counters (AA_open_balance,
chloride_*_material_balance) remain hard criteria of the driver (5e-5).
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location('run_rest_fix_claude', HERE / 'run_rest_fix.py')
rfx = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rfx)
drv = rfx.drv
from storage import read  # noqa: E402  (driver folder is on sys.path via rfx)

KNOWN_NUM = ('REST-NUM-001',)
_orig_run_block = drv.run_block


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _columns_sha(cols):
    return hashlib.sha256(json.dumps(list(cols)).encode('utf-8')).hexdigest()


def numfix_protocol(args, rest_fix, mask_path, inert_atol):
    protocol = rfx.fixed_protocol(argparse.Namespace(**vars(args), rest_fix=rest_fix))
    mask = json.loads(Path(mask_path).read_text(encoding='utf-8'))
    if mask.get('fix') != 'REST-NUM-001' or mask['columns_sha256'] != _columns_sha(mask['columns']):
        raise ValueError('Mask file is not a REST-NUM-001 mask or its columns hash differs')
    base = protocol['atol']
    if not isinstance(base, float) or not (np.isfinite(inert_atol) and base < inert_atol <= 1e-6):
        raise ValueError('Inert atol must be finite, larger than the protocol atol and <= 1e-6')
    inert = np.asarray(mask['inert'], bool)
    vec = np.full(len(mask['columns']), base)
    vec[inert] = inert_atol
    protocol['atol'] = vec.tolist()
    protocol['numerics_fix'] = dict(
        ids=list(KNOWN_NUM), base_atol=base, inert_atol=inert_atol, n_inert=int(inert.sum()),
        n_columns=len(vec), mask_file=Path(mask_path).resolve().relative_to(ROOT).as_posix(),
        mask_sha256=_sha(mask_path), columns_sha256=mask['columns_sha256'],
        rule='atol = protocol atol for feedback/self_only columns; inert_atol for columns inert in every '
             'classification of the mask; rtol unchanged; no equation, clamp or reset.')
    c = protocol['candidate']
    c['fixes'] = list(c['fixes']) + list(KNOWN_NUM)
    c['numerics_wrapper'] = Path(__file__).resolve().relative_to(ROOT).as_posix()
    c['numerics_wrapper_sha256'] = _sha(__file__)
    c['numerics_date'] = '2026-12-02'
    return protocol


def checked_run_block(model, protocol, work, attempt, cp, start, end, tracker):
    nf = protocol.get('numerics_fix')
    if nf is None or nf.get('ids') != list(KNOWN_NUM):
        raise ValueError('This wrapper runs REST-NUM-001 protocols only')
    if not isinstance(protocol['atol'], list) or len(protocol['atol']) != nf['n_columns']:
        raise ValueError('Protocol atol vector missing or of the wrong length')
    result = _orig_run_block(model, protocol, work, attempt, cp, start, end, tracker)
    schema = read(work / 'schema.json')
    if _columns_sha(schema['columns']) != nf['columns_sha256']:
        raise ValueError('Solver column order differs from the REST-NUM-001 mask; block not committed')
    return result


def main():
    p = drv.parser()
    p.add_argument('--rest-fix', type=Path, help='closure JSON (new runs only)')
    p.add_argument('--inert-mask', type=Path, help='build_inert_mask.py output (new runs only)')
    p.add_argument('--inert-atol', type=float, help='atol for inert columns (new runs only)')
    args = p.parse_args()
    extra = dict(rest_fix=args.rest_fix, inert_mask=args.inert_mask, inert_atol=args.inert_atol)
    for k in extra:
        delattr(args, k)
    if args.resume:
        if any(v is not None for v in extra.values()):
            raise ValueError('Resume uses the sealed protocol; fix arguments rejected')
        if 'numerics_fix' not in read(args.output / 'protocol.json'):
            raise ValueError('Not a REST-NUM-001 run')
    elif any(v is None for v in extra.values()):
        raise ValueError('New runs require --rest-fix, --inert-mask and --inert-atol')
    drv.options = rfx.fixed_options
    drv.verify_config = rfx.fixed_verify
    drv.run_block = checked_run_block
    if not args.resume:
        drv.new_protocol = lambda a: numfix_protocol(a, extra['rest_fix'], extra['inert_mask'], extra['inert_atol'])
    drv.execute(args)


if __name__ == '__main__':
    main()
