"""[claude] 2026-12-01. REST candidate wrapper around the Codex rest driver.

N06.2.4 / N17.1.3.  Runs data/2026-12-01-rest-driver/run_rest.py unchanged
(imported as a module; no Codex file is edited).  The declared fixes act only on
how the mitochondrial renewal block's resting reference is closed against the
host of the current whole-neuron build; they change no equation, rate law,
damage law, price or resource coefficient.  See changes.md.

REST-FIX-002 -- the block's reference closure (candidate M2,
data/2026-11-28-mito-N0624-fixes/candidate_export.json) froze the legacy
ETC request reference at the CAR15 host (soma water 1451 um3, process 4.7 um3).
The current build (WT20_2 uniform K4, soma 419 um3, process 348 um3) requests
1.80x / 0.49x / 1.00x of those values at its own rest.  The fix re-closes
`etc_request_reference` at the host ETC request of the same scenario's fresh
build at t = 0.

REST-FIX-003 -- the block's ATP gate is normalised at ATP_reference_uM = 2700
and its reference is closed at REST.ATP_uM = 2700, while the host rests at
2912.46 (legacy) or 2894.74 (Yellen) uM, i.e. gate 1.0073.  The block reads
ATP only through E = gate(ATP)/gate(ATP_reference), so setting both the gate
reference and the closure ATP to the host's t = 0 ATP of the same scenario
leaves the solved reference bit-identical (E = 1 exactly in both cases) and
makes E = 1 exactly at the host rest.  ATP_half_uM (300) is unchanged.
The REST patch is a module-global replacement active only during this
process; it is recorded in the sealed protocol and verified in the final config.

No dynamic clamp: after t = 0 the block reads the live host ATP and ETC
request exactly as before.  Values travel inside the sealed protocol
(biological['rest_fix']), so --resume and --from-run accept only runs with
identical fixes; unfixed Codex runs and fixed runs can never be chained.
"""
import argparse
from dataclasses import fields, replace
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

# [claude] 2026-12-09 (Motoneuron 0.10.1). The block reference is solved at build time (scipy root, tol 1e-13);
# other CPUs and BLAS/numpy kernels change its last digits (measured up to ~5e-12 relative), so the check that
# REST-FIX-003 left it unchanged compares within REFERENCE_RTOL instead of exactly.  A change caused by the fix
# itself would be many orders of magnitude larger.
REFERENCE_RTOL = 1e-9


def _close(a, b, rtol=REFERENCE_RTOL):
    if isinstance(a, (list, tuple)) or isinstance(b, (list, tuple)):
        return (isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)) and len(a) == len(b)
                and all(_close(x, y, rtol) for x, y in zip(a, b)))
    if isinstance(a, bool) or isinstance(b, bool) or not isinstance(a, (int, float)) or not isinstance(b, (int, float)):
        return a == b
    return a == b or abs(a - b) <= rtol * max(abs(a), abs(b))

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DRIVER = ROOT / 'data/2026-12-01-rest-driver/run_rest.py'
RENEWAL = (ROOT / 'data/2026-11-21-mitochondria-renewal/mito_renewal.py').resolve()
sys.path.insert(0, str(DRIVER.parent))
_spec = importlib.util.spec_from_file_location('run_rest_codex', DRIVER)
drv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(drv)

KNOWN = ('REST-FIX-002', 'REST-FIX-003')
_orig_options = drv.options
_orig_verify = drv.verify_config
_orig_new_protocol = drv.new_protocol
_patched_rest = []


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _renewal_modules():
    out = []
    for mod in list(sys.modules.values()):
        f = getattr(mod, '__file__', None)
        if f and Path(f).resolve() == RENEWAL and hasattr(mod, 'REST'):
            out.append(mod)
    return out


def _patch_rest(atp):
    mods = _renewal_modules()
    if not mods:
        raise ValueError('Mitochondrial renewal module not loaded; cannot apply REST-FIX-003')
    for mod in mods:
        if tuple(mod.REST.ATP_uM) not in ((2700., 2700., 2700.), (atp, atp, atp)):
            raise ValueError('Unexpected module REST.ATP_uM ' + str(mod.REST.ATP_uM))
        mod.REST = replace(mod.REST, ATP_uM=(atp, atp, atp))
        _patched_rest.append(mod.__name__)


def fixed_options(model, schedule, biological):
    out, record = _orig_options(model, schedule, biological)
    fix = biological.get('rest_fix')
    if not fix or tuple(fix['ids']) != KNOWN:
        raise ValueError('Fix wrapper used without the sealed rest_fix record ' + str(KNOWN))
    R = model.R
    red = out['shared_redox_parameters']
    parent = red.parent
    rc = parent.mito_reference_closure
    if tuple(rc.etc_request_reference) != tuple(fix['etc_request_reference_before']):
        raise ValueError('Unexpected frozen ETC reference; REST-FIX-002 not applicable to this build')
    new_rc = R.RC.closure(
        rest_calcium_uM=rc.rest_calcium_uM,
        etc_request_reference=tuple(fix['etc_request_reference_after']),
        etc_request_units=rc.etc_request_units,
        etc_request_source=fix['etc_request_source'],
        host_capacity_multiplier=rc.host_capacity_multiplier,
        damage_mode=rc.damage_mode,
        provenance=rc.provenance + ' | [claude] 2026-12-01 REST-FIX-002: ETC request reference '
        're-closed at the current build rest (t=0 host request); other fields unchanged.')
    mp = parent.mito_parameters
    if mp.ATP_reference_uM != fix['ATP_reference_before_uM']:
        raise ValueError('Unexpected module ATP reference; REST-FIX-003 not applicable')
    atp = float(fix['ATP_reference_after_uM'])
    keep = getattr(parent, 'resources_without_mito', None)
    step = R.with_closure(parent, new_rc, resources_without_mito=keep)
    new_parent = replace(step, mito_parameters=replace(step.mito_parameters, ATP_reference_uM=atp))
    new_parent.validate()
    if type(new_parent) is not type(parent):
        raise ValueError('Parameter class changed')
    for f in fields(parent):
        if f.name == 'mito_reference_closure':
            continue
        a, b = getattr(parent, f.name), getattr(new_parent, f.name)
        if f.name == 'mito_parameters':
            for g in fields(a):
                if g.name != 'ATP_reference_uM' and repr(getattr(a, g.name)) != repr(getattr(b, g.name)):
                    raise ValueError('Fix changed mito parameter ' + g.name)
        elif repr(a) != repr(b):
            raise ValueError('Fix changed another field: ' + f.name)
    _patch_rest(atp)
    out['shared_redox_parameters'] = replace(red, parent=new_parent)
    return out, record


def fixed_verify(config, bio):
    _orig_verify(config, bio)
    fix = bio['rest_fix']
    mito = config['shared_redox']['mitochondria']
    used = mito['reference_closure']['ETC_request_reference_used']
    if list(used) != list(fix['etc_request_reference_after']):
        raise ValueError('REST-FIX-002 closure not present in the final host config')
    if mito['parameters']['ATP_reference_uM'] != fix['ATP_reference_after_uM']:
        raise ValueError('REST-FIX-003 ATP reference not present in the final host config')
    ref = mito['reference']
    for k, v in fix['unfixed_reference'].items():
        # Live config keeps tuples; the sealed protocol holds JSON lists. Compare within REFERENCE_RTOL (0.10.1).
        live = list(ref[k]) if isinstance(ref[k], (list, tuple)) else ref[k]
        if not _close(live, v):
            raise ValueError('REST-FIX-003 changed the solved block reference: ' + k)
    if not _patched_rest:
        raise ValueError('REST patch not applied')


def fixed_protocol(args):
    protocol = _orig_new_protocol(args)
    closure = json.loads(Path(args.rest_fix).read_text(encoding='utf-8'))
    key = args.energy + '-' + args.turnover
    entry = closure['scenarios'][key]
    atp = entry['ATP_t0_uM']
    if not (atp[0] == atp[1] == atp[2]):
        raise ValueError('Host ATP differs between compartments at t=0; scalar ATP reference not applicable')
    protocol['biological']['rest_fix'] = dict(
        ids=list(KNOWN), scenario=key,
        etc_request_reference_before=closure['frozen_reference'],
        etc_request_reference_after=entry['host_etc_request_t0'],
        etc_request_source=entry['source'],
        ATP_reference_before_uM=2700.,
        ATP_reference_after_uM=atp[0],
        unfixed_reference=entry['unfixed_reference'],
        closure_file=Path(args.rest_fix).resolve().relative_to(ROOT).as_posix(),
        closure_file_sha256=_sha(args.rest_fix))
    protocol['candidate'] = dict(
        author='claude', date='2026-12-01', wrapper=Path(__file__).resolve().relative_to(ROOT).as_posix(),
        wrapper_sha256=_sha(__file__), driver_sha256=_sha(DRIVER),
        fixes=['REST-FIX-001 (Codex driver, infrastructure)'] + list(KNOWN),
        replaced_functions=['run_rest_codex.options', 'run_rest_codex.verify_config', 'run_rest_codex.new_protocol'],
        replaced_globals=['mito_renewal_claude.REST.ATP_uM (all loaded instances, this process only)'])
    return protocol


def main():
    p = drv.parser()
    p.add_argument('--rest-fix', type=Path, help='closure JSON (new runs only)')
    args = p.parse_args()
    if args.resume:
        if args.rest_fix is not None:
            raise ValueError('Resume uses the sealed protocol; --rest-fix rejected')
    elif args.rest_fix is None:
        raise ValueError('New candidate runs require --rest-fix')
    rest_fix = args.rest_fix
    del args.rest_fix
    drv.options = fixed_options
    drv.verify_config = fixed_verify
    if not args.resume:
        drv.new_protocol = lambda a: fixed_protocol(argparse.Namespace(**vars(a), rest_fix=rest_fix))
    drv.execute(args)


if __name__ == '__main__':
    main()
