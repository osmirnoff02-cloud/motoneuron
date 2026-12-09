"""[claude] 2026-12-02. REST-FIX-004: NDPK resource coefficients re-derived for the current geometry.

N06.2.4 / N17.1.3.  Runs the Codex rest driver through run_rest_numfix.py
(REST-FIX-002/003 and REST-NUM-001 unchanged) and replaces ONLY
`mito_resources.k_per_uM_s` of the mitochondrial resource closure.

Defect (derive_ndpk_rest.py, ndpk_rest_fix004.json): the archived
coefficients (1.1486e-6 / 6.2145e-7 per uM per s) were derived by
resources_codex.derive on the CAR15 host (water 1451.05 / 4.736 um3).  The current build
keeps organelle_target 725.5 / 12.9 / 1 in 418.9 / 347.8 / 1 um3.  At t = 0 the archived
soma coefficient supplies 0.207 of the mitochondrial GTP demand per volume and the process
coefficient 52.3 times it; soma GTP then falls (400 -> 167 uM in 5 h, Yellen x 5.28 d) until
the NDPK force grows, and the GTP grant of mitochondrial biogenesis limits capacity.

Fix: k_per_uM_s := the values of the same derive function at t = 0 of the current build,
Yellen x 5.28 d, REST-FIX-002/003, N1A0G0 cell settings (ndpk_factor 1, aa_factor 0,
gate_reference empty, equilibrium 1/1).  ndpk_factor, equilibrium, aa_uM_s, aa_factor,
gate_reference, organelle_target and every equation are unchanged.  The same k is used in
both turnover branches (no per-branch refit).  The values travel in the sealed protocol
(biological['ndpk_fix']), so runs with and without REST-FIX-004 can never be chained.
"""
import argparse
from dataclasses import fields, replace
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location('run_rest_numfix_claude', HERE / 'run_rest_numfix.py')
nf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nf)
rfx = nf.rfx
drv = nf.drv
read = nf.read

KNOWN_NDPK = ('REST-FIX-004',)
NOTE = (' | [claude] 2026-12-02 REST-FIX-004: k_per_uM_s re-derived by resources_codex.derive at t = 0 of the '
        'current build (WT20_2 uniform K4, Yellen x 5.28 d, REST-FIX-002/003); other fields unchanged.')


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ndpk_options(model, schedule, biological):
    out, record = rfx.fixed_options(model, schedule, biological)
    fix = biological.get('ndpk_fix')
    if not fix or tuple(fix['ids']) != KNOWN_NDPK:
        raise ValueError('NDPK wrapper used without the sealed ndpk_fix record')
    red = out['shared_redox_parameters']
    parent = red.parent
    res = parent.mito_resources
    if list(res.k_per_uM_s) != list(fix['k_per_uM_s_before']):
        raise ValueError('Unexpected resource coefficients; REST-FIX-004 not applicable to this build')
    if res.ndpk_factor != 1. or res.aa_factor != 0. or res.gate_reference:
        raise ValueError('REST-FIX-004 was derived for the N1A0G0 cell only')
    new_res = replace(res, k_per_uM_s=tuple(float(x) for x in fix['k_per_uM_s_after']), provenance=res.provenance + NOTE)
    new_res.validate()
    for g in fields(res):
        if g.name not in ('k_per_uM_s', 'provenance') and repr(getattr(res, g.name)) != repr(getattr(new_res, g.name)):
            raise ValueError('REST-FIX-004 changed resource field ' + g.name)
    new_parent = replace(parent, mito_resources=new_res)
    new_parent.validate()
    if type(new_parent) is not type(parent):
        raise ValueError('Parameter class changed')
    for f in fields(parent):
        if f.name != 'mito_resources' and repr(getattr(parent, f.name)) != repr(getattr(new_parent, f.name)):
            raise ValueError('REST-FIX-004 changed another field: ' + f.name)
    out['shared_redox_parameters'] = replace(red, parent=new_parent)
    return out, record


def ndpk_verify(config, bio):
    rfx.fixed_verify(config, bio)
    want = [float(x) for x in bio['ndpk_fix']['k_per_uM_s_after']]
    sr = config['shared_redox']
    used = [list(sr['parameters']['mito_resources']['k_per_uM_s']),
            list(sr['mitochondria']['resource_closure_codex']['parameters']['k_per_uM_s'])]
    if any([float(x) for x in u] != want for u in used):
        raise ValueError('REST-FIX-004 coefficients not present in the final host config')


def ndpk_protocol(args, rest_fix, mask, inert_atol, ndpk_path):
    protocol = nf.numfix_protocol(args, rest_fix, mask, inert_atol)
    d = json.loads(Path(ndpk_path).read_text(encoding='utf-8'))
    if d.get('fix') != 'REST-FIX-004' or not d['checks']['state_equals_saved_t0']:
        raise ValueError('Not a checked REST-FIX-004 derivation')
    protocol['biological']['ndpk_fix'] = dict(
        ids=list(KNOWN_NDPK), k_per_uM_s_before=d['k_per_uM_s_before'], k_per_uM_s_after=d['k_per_uM_s_after'],
        derivation_file=Path(ndpk_path).resolve().relative_to(ROOT).as_posix(), derivation_sha256=_sha(ndpk_path),
        rule=d['rule'])
    c = protocol['candidate']
    c['fixes'] = list(c['fixes']) + list(KNOWN_NDPK)
    c['ndpk_wrapper'] = Path(__file__).resolve().relative_to(ROOT).as_posix()
    c['ndpk_wrapper_sha256'] = _sha(__file__)
    c['ndpk_date'] = '2026-12-02'
    c['replaced_functions'] = list(c['replaced_functions']) + ['run_rest_codex.run_block (REST-NUM-001 column check)']
    return protocol


def main():
    p = drv.parser()
    p.add_argument('--rest-fix', type=Path, help='closure JSON (new runs only)')
    p.add_argument('--inert-mask', type=Path, help='REST-NUM-001 mask (new runs only)')
    p.add_argument('--inert-atol', type=float, help='atol for inert columns (new runs only)')
    p.add_argument('--ndpk-fix', type=Path, help='derive_ndpk_rest.py output (new runs only)')
    args = p.parse_args()
    extra = dict(rest_fix=args.rest_fix, inert_mask=args.inert_mask, inert_atol=args.inert_atol, ndpk_fix=args.ndpk_fix)
    for k in extra:
        delattr(args, k)
    if args.resume:
        if any(v is not None for v in extra.values()):
            raise ValueError('Resume uses the sealed protocol; fix arguments rejected')
        sealed = read(args.output / 'protocol.json')
        if 'numerics_fix' not in sealed or 'ndpk_fix' not in sealed['biological']:
            raise ValueError('Not a REST-FIX-004 run')
    elif any(v is None for v in extra.values()):
        raise ValueError('New runs require --rest-fix, --inert-mask, --inert-atol and --ndpk-fix')
    drv.options = ndpk_options
    drv.verify_config = ndpk_verify
    drv.run_block = nf.checked_run_block
    if not args.resume:
        drv.new_protocol = lambda a: ndpk_protocol(a, extra['rest_fix'], extra['inert_mask'], extra['inert_atol'],
                                                   extra['ndpk_fix'])
    drv.execute(args)


if __name__ == '__main__':
    main()
