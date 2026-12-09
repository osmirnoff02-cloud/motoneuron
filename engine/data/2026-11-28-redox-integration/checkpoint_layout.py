"""Conserving redox migration with existing optional post-redox blocks on the native state layout."""
from copy import deepcopy
import inspect
import numpy as np

def prepare(host, api, schedule, options):
    captured = {}
    class Prepared(Exception):
        pass
    def stop(*args, **kwargs):
        frame = inspect.currentframe().f_back.f_locals
        for key in ('base', 'fingerprint', 'schema', 'config', 'shared_context', 'shared_offset', 'state_columns'):
            captured[key] = frame[key]
        raise Prepared
    original = host.solve_ivp
    host.solve_ivp = stop
    try:
        api.run_integrated_neuron(schedule, **options, atol=1e-9, retain_dense_solver_output=False)
    except Prepared:
        pass
    finally:
        host.solve_ivp = original
    if not captured:
        raise RuntimeError('Host preparation was not captured')
    return captured

def connection_fields(owner, metadata):
    """Biological settings and connection-time inventories, excluding derived layout hashes."""
    values = deepcopy(metadata)
    values.pop('offset')
    if owner == 'lysosome':
        values.pop('initial_host_state_sha256')
    elif owner == 'endolysosome':
        values.pop('configuration_digest')
        values['branch']['connection'].pop('host_state_sha256')
    return values

def migrate(host, api, adapter, schedule, options, source):
    redox = options['shared_redox_parameters']
    parent = prepare(host, api, schedule, dict(options, shared_redox_parameters=redox.parent))
    target = prepare(host, api, schedule, options)
    if source.get('state_schema') != parent['schema']:
        raise ValueError('Source schema differs from the selected parent')
    if source.get('fingerprint') != parent['fingerprint']:
        raise ValueError('Source configuration differs from the selected parent')
    if not np.array_equal(source.get('baseline_state'), parent['base']):
        raise ValueError('Source construction baseline differs')
    if source.get('time_s') != schedule[0, 0]:
        raise ValueError('Source time differs from schedule start')
    state = np.asarray(source['state'], dtype=float)
    if state.shape != parent['base'].shape or not np.isfinite(state).all():
        raise ValueError('Source state has the wrong shape or nonfinite values')

    context = target['shared_context']
    insertion = context[-2]['parent_size']
    extra = tuple(adapter.R.NAMES)
    width = len(extra)
    old_columns = tuple(parent['state_columns'])
    new_columns = tuple(target['state_columns'])
    if (new_columns[insertion:insertion+width] != extra
            or new_columns[:insertion] + new_columns[insertion+width:] != old_columns):
        raise ValueError('Redox insertion does not preserve the physical column sequence')
    new_prefix, stores = adapter.transfer_state(state[:insertion], context)
    base_prefix, _ = adapter.transfer_state(parent['base'][:insertion], context)
    if not np.array_equal(np.r_[base_prefix, parent['base'][insertion:]], target['base']):
        raise ValueError('Redox insertion changes an independent baseline or a downstream inventory')
    migrated = dict(source, state=np.r_[new_prefix, state[insertion:]].tolist(),
                    baseline_state=target['base'].tolist(), fingerprint=target['fingerprint'],
                    state_schema=target['schema'])
    owners = {}
    cursor = insertion
    for name in ('endolysosome', 'lysosome', 'branched_transport'):
        old = parent['config'].get(name)
        new = target['config'].get(name)
        if old is None and new is None and source.get(name) is None:
            continue
        if old is None or new is None or source.get(name) != old:
            raise ValueError('Source connection metadata mismatch for '+name)
        if (old['offset'] != cursor or new['offset'] != cursor+width
                or connection_fields(name, old) != connection_fields(name, new)):
            raise ValueError('Redox migration changes the downstream connection for '+name)
        owners[name] = dict(source_offset=cursor, target_offset=cursor+width, count=old['count'])
        cursor += old['count']
        migrated[name] = deepcopy(new)
    if cursor != len(state):
        raise ValueError('A downstream state block has no validated checkpoint representation')
    report = dict(source_states=len(state), target_states=len(migrated['state']), stores=stores,
                  insertion=insertion, downstream=owners, preserved_tail_states=len(state)-insertion,
                  history='Physical suffix and counters copied exactly in the verified column order. Only the two parent C3 pools are redistributed. New LDH and shuttle counters start at migration.')
    return migrated, target, report

