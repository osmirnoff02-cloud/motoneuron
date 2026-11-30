"""[claude] 2026-11-28. Nuclear-transport and guanylate metrics by NAME for saved trajectories (N07.2.1).

No positional index, no fixed volume ratio: every state is addressed by its unique analysis name (schema_claude.NameTable) and every
parameter comes from the passport of the run.  Importing this module runs nothing and writes nothing.

Conventions
  *_uM_cyt_equiv   amount per cytoplasmic reference volume (nuclear pools included); nuclear concentration = value / r of THIS run
  undefined        a ratio whose denominator is zero is not a number: the metric carries status 'undefined' and the reason
  not_applicable   the block the metric needs is switched off in this run (explicitly different from a damaged declared block)
  not_assessed     the window is empty or too short for the question
Metric names carry their scope.  Where the definition of an old metric would change, the old one keeps its name and scope and the new
one gets a different name (pore occupancy, nuclear share of Ran).
"""
import numpy as np
from schema import SchemaError, COMPETITOR_NAMES, competitor_status

DEFINITIONS_VERSION = 'nct-metrics-2 (2026-11-28, budget window rule after the review A3 of Codex)'
SPECIES = ('TDP_c', 'TDP_n', 'KPNA_c', 'KPNA_n', 'KPNB1_c', 'KPNB1_n', 'KPNA_KPNB1_c', 'KPNA_KPNB1_n', 'TDP_KPNA_KPNB1_c', 'TDP_KPNA_KPNB1_n',
           'KPNB1_RanGTP_c', 'KPNB1_RanGTP_n', 'CAS_c', 'CAS_n', 'CAS_KPNA_RanGTP_c', 'CAS_KPNA_RanGTP_n', 'RanGDP_c', 'RanGDP_n', 'RanGTP_c', 'RanGTP_n',
           'NTF2_c', 'NTF2_n', 'NTF2_RanGDP_c', 'NTF2_RanGDP_n')
COUNTERS = ('RCC1_forward', 'RCC1_reverse', 'RanGTP_hydrolyzed', 'carrier_TDP_in', 'carrier_TDP_out', 'passive_TDP_in', 'passive_TDP_out', 'TDP_loss', 'TDP_supply')
# amounts that the model conserves, by species name (the competitor complexes are added when the branch exists)
GROUPS = dict(TDP=('TDP_c', 'TDP_n', 'TDP_KPNA_KPNB1_c', 'TDP_KPNA_KPNB1_n'),
              KPNA=('KPNA_c', 'KPNA_n', 'KPNA_KPNB1_c', 'KPNA_KPNB1_n', 'TDP_KPNA_KPNB1_c', 'TDP_KPNA_KPNB1_n', 'CAS_KPNA_RanGTP_c', 'CAS_KPNA_RanGTP_n'),
              KPNB1=('KPNB1_c', 'KPNB1_n', 'KPNA_KPNB1_c', 'KPNA_KPNB1_n', 'TDP_KPNA_KPNB1_c', 'TDP_KPNA_KPNB1_n', 'KPNB1_RanGTP_c', 'KPNB1_RanGTP_n'),
              CAS=('CAS_c', 'CAS_n', 'CAS_KPNA_RanGTP_c', 'CAS_KPNA_RanGTP_n'),
              Ran=('KPNB1_RanGTP_c', 'KPNB1_RanGTP_n', 'CAS_KPNA_RanGTP_c', 'CAS_KPNA_RanGTP_n', 'RanGDP_c', 'RanGDP_n', 'RanGTP_c', 'RanGTP_n', 'NTF2_RanGDP_c', 'NTF2_RanGDP_n'),
              NTF2=('NTF2_c', 'NTF2_n', 'NTF2_RanGDP_c', 'NTF2_RanGDP_n'))
NUCLEAR_RAN = ('KPNB1_RanGTP_n', 'CAS_KPNA_RanGTP_n', 'RanGDP_n', 'RanGTP_n', 'NTF2_RanGDP_n')
PORE_CARRIERS = ('KPNB1', 'KPNA_KPNB1', 'TDP_KPNA_KPNB1', 'KPNB1_RanGTP', 'CAS', 'CAS_KPNA_RanGTP', 'NTF2', 'NTF2_RanGDP')    # transport_codex.pore_load
NRT_CARRIERS = ('nrt_NXF1_NXT1_cytoplasmic_uM', 'nrt_NXF1_NXT1_nuclear_uM', 'nrt_UAP56_free_nuclear_uM', 'nrt_XPO1_cytoplasmic_uM', 'nrt_XPO1_nuclear_uM')
# resource blocks for which the closure of the somatic GTP budget was verified on saved runs (tests.py, check 8b); anything else is not supported
BUDGET_BLOCKS_VERIFIED = ('shared_supply15', 'shared_carbon15')
# host observables and cumulative ledgers of the historical reader (observe_claude.NEURON / LEDGERS), read by name
NEURON = ('soma_voltage_mV', 'process_voltage_mV', 'soma_Na_i_uM', 'soma_K_i_uM', 'process_Na_i_uM', 'process_K_i_uM',
          'process_K_o_uM', 'ATP_uM', 'ADP_uM', 'process_ATP_uM', 'terminal_ATP_uM', 'translation_GTP_uM', 'translation_GDP_uM',
          'calcium_excess_uM', 'process_excess_Ca_uM', 'TDP_U', 'TDP_P', 'TARDBP_precursor_RNA', 'TARDBP_nuclear_mature_RNA',
          'STMN2_mRNA', 'STMN2_precursor_RNA', 'STMN2_nuclear_productive_RNA', 'STMN2_cryptic_RNA', 'PKN1_full_length', 'PKN207',
          'KCNQ_WT_RNA', 'KCNQ_delta_RNA', 'KCNQ_WT_process_surface', 'KCNQ_delta_process_surface', 'KCNQ_WT_soma_surface',
          'KCNQ_delta_soma_surface')
LEDGERS = ('calcium_entered_uM', 'calcium_removed_uM', 'calcium_excess_AUC_uM_s', 'PMCA_gross_Ca_uM', 'NCX_gross_Ca_uM',
           'soma_NaK_ATP_uM', 'process_NaK_ATP_uM', 'soma_NaK_incremental_ATP_uM', 'process_NaK_incremental_ATP_uM',
           'soma_NaK_charge_pC', 'process_NaK_charge_pC', 'soma_AMPA_Na_out_uM', 'soma_AMPA_K_out_uM',
           'process_AMPA_Na_out_uM', 'process_AMPA_K_out_uM', 'OXPHOS_ATP_uM', 'glycolysis_ATP_uM', 'NDPK_forward_uM',
           'elongation_GTP_hydrolyzed_uM', 'TDP_synthesized', 'TDP_removed')
# pre-registered observables of the strict pairs (protocol of the 2026-11-21 series): old name -> metric of this module
PREREGISTERED = ('nuclear_TDP_fraction', 'TDP_total_uM', 'TDP_N_over_C', 'free_RanGTP_nuc_uM', 'free_RanGDP_cyt_uM', 'ATP_uM', 'ADP_uM',
                 'process_ATP_uM', 'terminal_ATP_uM', 'translation_GTP_uM', 'translation_GDP_uM', 'soma_voltage_mV',
                 'process_voltage_mV', 'soma_Na_i_uM', 'soma_K_i_uM', 'process_Na_i_uM', 'process_K_i_uM', 'TDP_U', 'TDP_P',
                 'STMN2_mRNA', 'PKN1_full_length', 'KCNQ_WT_process_surface', 'KCNQ_WT_soma_surface')
# historical name of a metric -> name here (same definition and scope; the new names say what the scope is)
HISTORICAL_NAMES = dict(Ran_nuclear_fraction='Ran_nuclear_fraction_NCT_block', pore_occupancy='pore_occupancy_NCT_eight_carriers')


def nct(species):
    return 'nct_%s_uM_cyt_equiv' % species


def undefined(reason):
    return dict(status='undefined', reason=reason)


def not_applicable(reason):
    return dict(status='not_applicable', reason=reason)


def not_assessed(reason):
    return dict(status='not_assessed', reason=reason)


def is_value(x):
    return not (isinstance(x, dict) and 'status' in x)


class Run:
    """A validated trajectory: passport + name table + arrays.  Columns are reachable only by unique analysis name."""

    def __init__(self, passport, table, time_s, state, label=''):
        self.passport, self.table, self.label = passport, table, label
        self.time_s, self.state = np.asarray(time_s, float), np.asarray(state, float)
        if self.state.ndim != 2 or self.state.shape[1] != len(table) or len(self.time_s) != len(self.state):
            raise SchemaError('trajectory shape does not fit the name table')
        self.config = passport['config']
        self.nct_cfg = self.config.get('nuclear_transport')

    def has(self, name):
        return self.table.has(name)

    def col(self, name):
        return self.state[:, self.table.index(name)]

    def sum(self, names):
        return self.state[:, self.table.indices(names)].sum(1)

    def names_like(self, prefix, suffix):
        # sorted: the order of summation must not depend on the order of the columns in the file
        return sorted(n for n in self.table.analysis if n.startswith(prefix) and n.endswith(suffix))

    @property
    def r(self):
        r = self.passport['geometry_units'].get('nuclear_to_cytoplasmic_volume')
        if r is None or not r > 0:
            raise SchemaError('the passport has no nuclear / cytoplasmic volume ratio')
        return float(r)

    @property
    def competitor(self):
        return 'no transport block' if self.nct_cfg is None else competitor_status(self.nct_cfg)


def ratio(num, den, what):
    """Elementwise ratio; points with a zero denominator are NaN and counted, never replaced by a huge number."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    ok = den != 0
    if not ok.any():
        return undefined('%s: the denominator is zero at every time point' % what)
    out = np.full(num.shape, np.nan)
    out[ok] = num[ok] / den[ok]
    return out


def effective_parameters(run):
    """Transport parameters as the block really applied them, including inheritance and the inactive scalar permeability."""
    p = run.nct_cfg
    if p is None:
        return not_applicable('no transport block in this run')
    perms = p.get('carrier_permeabilities_s_inv')
    scalar_active = perms is None
    carrier = {c: (p['facilitated_permeability_s_inv'] if scalar_active else float(perms[i])) for i, c in enumerate(PORE_CARRIERS)}
    out = dict(r=p['nuclear_to_cytoplasmic_volume'], pore_load_half_uM=p['pore_load_half_uM'], carrier_permeability_s_inv=carrier,
               scalar_facilitated_permeability_active=scalar_active,
               facilitated_permeability_note='used for all eight carriers' if scalar_active else
               'NOT USED in this run: the eight per-carrier permeabilities replace it; a change of the scalar is not a sensitivity of this configuration')
    status = competitor_status(p)
    if status != 'absent':
        pick = lambda key, fallback, source: (float(p[key]), 'explicit') if p.get(key) is not None else (float(fallback), 'inherited from ' + source)
        out['competitor'] = dict(status=status, total_uM=float(p['competitor_total_uM']),
                                 association_uM_inv_s=pick('competitor_association_uM_inv_s', p['association_uM_inv_s'], 'association_uM_inv_s'),
                                 dissociation_s_inv=pick('competitor_dissociation_s_inv', p['dissociation_s_inv'], 'dissociation_s_inv'),
                                 passive_permeability_s_inv=pick('competitor_passive_permeability_s_inv', p['passive_TDP_permeability_s_inv'], 'passive_TDP_permeability_s_inv'),
                                 carrier_permeability_s_inv=pick('competitor_carrier_permeability_s_inv', carrier['TDP_KPNA_KPNB1'],
                                                                 'the TDP complex (' + ('facilitated_permeability_s_inv' if scalar_active else 'carrier_permeabilities_s_inv[2]') + ')'))
    else:
        out['competitor'] = dict(status='absent')
    return out


def trapezoid(y, t):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(t)) / 2)


def own_pore_load(run, with_competitor, clip):
    """transport_codex.pore_load by names.  clip=True takes max(x, 0) as the model does; clip=False is the historical observer."""
    r = run.r
    g = (lambda n: np.maximum(run.col(n), 0.)) if clip else run.col
    load = sum(g(nct(c + '_c')) + g(nct(c + '_n')) / r for c in PORE_CARRIERS)
    if with_competitor and run.competitor in ('zero', 'positive'):
        load = load + g(COMPETITOR_NAMES[2]) + g(COMPETITOR_NAMES[3]) / r
    return load


def export_load(run):
    """rna_transport_codex.extra_load by names: RNA and ribosomal-protein cargo and pre-ribosome particles on the shared pore."""
    if not run.has(NRT_CARRIERS[0]):
        return not_applicable('no RNA / ribosome export block in this run')
    e = run.config.get('RNA_export')
    if e is None:
        return undefined('RNA export block present but its parameters are not in the passport')
    r = run.r
    g = lambda n: np.maximum(run.col(n), 0.)
    s = lambda names: np.maximum(run.state[:, run.table.indices(names)], 0.).sum(1)
    load = g(NRT_CARRIERS[0]) + g(NRT_CARRIERS[1]) / r + g(NRT_CARRIERS[3]) + g(NRT_CARRIERS[4]) / r
    rna_n, rna_c = run.names_like('nrt_RNA_', '_NXF_nuclear_uM'), run.names_like('nrt_RNA_', '_NXF_cytoplasmic_uM')
    if not rna_n or len(rna_n) != len(rna_c):
        return undefined('RNA export carriers present but the RNA cargo states are not under their analysis names nrt_RNA_*')
    load = load + e['RNA_pore_load_weight'] * (s(rna_n) / r + s(rna_c))
    rp_c, rp_n = run.names_like('nrt_protein_', '_KPNB1_cytoplasmic_uM'), run.names_like('nrt_protein_', '_KPNB1_nuclear_uM')
    if rp_c:
        load = load + s(rp_c) + s(rp_n) / r
    pre_n, pre_c = run.names_like('nrt_pre', '_XPO1_RanGTP_nuclear_uM'), run.names_like('nrt_pre', '_XPO1_RanGTP_cytoplasmic_uM')
    if pre_n:
        load = load + e['ribosome_pore_load_weight'] * (s(pre_n) / r + s(pre_c))
    return load


def transport_metrics(run):
    """Instantaneous transport quantities.  Returns dict(values, status, units, definitions)."""
    if run.nct_cfg is None:
        return dict(values={}, status=dict(all=not_applicable('no transport block in this run')), units={}, definitions=DEFINITIONS_VERSION)
    r, kp = run.r, run.nct_cfg['pore_load_half_uM']
    v, st, u = {}, {}, {}

    def put(name, val, unit):
        (v if is_value(val) else st)[name] = val
        u[name] = unit
    c = lambda s: run.col(nct(s))
    tdp = run.sum([nct(s) for s in GROUPS['TDP']])
    put('nuclear_TDP_fraction', run.col('nuclear_intact_TDP_fraction'), 'fraction (host state)')
    put('TDP_total_uM', tdp, 'uM per cytoplasmic reference volume (amount)')
    put('TDP_N_over_C', ratio((c('TDP_n') + c('TDP_KPNA_KPNB1_n')) / r, c('TDP_c') + c('TDP_KPNA_KPNB1_c'), 'TDP-43 N/C'), 'ratio of concentrations')
    put('TDP_in_carrier_complex_fraction', ratio(c('TDP_KPNA_KPNB1_c') + c('TDP_KPNA_KPNB1_n'), tdp, 'carrier-bound share of TDP-43'), 'fraction of amount')
    put('free_RanGTP_nuc_uM', c('RanGTP_n') / r, 'uM nuclear (concentration)')
    put('free_RanGTP_cyt_uM', c('RanGTP_c'), 'uM cytoplasmic (concentration)')
    put('free_RanGDP_nuc_uM', c('RanGDP_n') / r, 'uM nuclear (concentration)')
    put('free_RanGDP_cyt_uM', c('RanGDP_c'), 'uM cytoplasmic (concentration)')
    put('RanGTP_gradient_N_over_C', ratio(c('RanGTP_n') / r, c('RanGTP_c'), 'RanGTP gradient'), 'ratio of concentrations')
    ran_nct = run.sum([nct(s) for s in GROUPS['Ran']])
    put('Ran_nuclear_fraction_NCT_block', ratio(run.sum([nct(s) for s in NUCLEAR_RAN]), ran_nct, 'nuclear share of Ran inside the transport block'),
        'fraction of amount; scope: the Ran species of the transport block only (the historical Ran_nuclear_fraction)')
    own_hist = own_pore_load(run, with_competitor=False, clip=False)
    put('pore_occupancy_NCT_eight_carriers', own_hist / (kp + own_hist),
        'fraction; scope: eight carrier species of the transport block only (the historical pore_occupancy); not the load the model applies when other cargo shares the pore')
    extra = export_load(run)
    if is_value(extra):
        own = own_pore_load(run, with_competitor=True, clip=True)
        total = own + extra
        put('pore_load_shared_uM', total, 'uM; transport_codex.pore_load + rna_transport_codex.extra_load')
        put('pore_occupancy_shared', total / (kp + total), 'fraction; all cargo that the model puts on the shared pore (carriers, competitor complex, RNA, ribosomal proteins, pre-ribosomes)')
        put('pore_gate_shared', 1 / (1 + total / kp), 'factor applied to facilitated passage')
        units = run.config['RNA_export']['XPO1_Ran_units_per_particle']
        pre_n, pre_c = run.names_like('nrt_pre', '_XPO1_RanGTP_nuclear_uM'), run.names_like('nrt_pre', '_XPO1_RanGTP_cytoplasmic_uM')
        ran_shared = ran_nct + units * (run.sum(pre_n) + run.sum(pre_c))
        put('Ran_total_shared_uM', ran_shared, 'uM per cytoplasmic reference volume; transport block + Ran held by pre-ribosome export complexes')
        put('Ran_nuclear_fraction_shared_pool', ratio(run.sum([nct(s) for s in NUCLEAR_RAN]) + units * run.sum(pre_n), ran_shared, 'nuclear share of all Ran'),
            'fraction of amount; scope: the whole shared Ran pool')
    else:
        for name in ('pore_load_shared_uM', 'pore_occupancy_shared', 'pore_gate_shared', 'Ran_total_shared_uM', 'Ran_nuclear_fraction_shared_pool'):
            st[name] = extra
    status = run.competitor
    if status == 'absent':
        for name in ('competitor_total_uM', 'competitor_nuclear_amount_fraction', 'competitor_free_N_over_C', 'competitor_bound_uM'):
            st[name] = not_applicable('competitor branch is switched off (competitor_total_uM is None)')
    else:
        xc, xn, bc, bn = (run.col(n) for n in COMPETITOR_NAMES)
        tot = xc + xn + bc + bn
        put('competitor_total_uM', tot, 'uM per cytoplasmic reference volume (amount)')
        put('competitor_bound_uM', bc + bn, 'uM per cytoplasmic reference volume (amount in the complex with importins)')
        put('competitor_nuclear_amount_fraction', ratio(xn + bn, tot, 'nuclear share of the competitor (pool is %s)' % status), 'fraction of amount')
        put('competitor_free_N_over_C', ratio(xn / r, xc, 'free competitor N/C (pool is %s)' % status), 'ratio of concentrations')
    return dict(values=v, status=st, units=u, definitions=DEFINITIONS_VERSION, competitor=status, r=r)


def conserved_amounts(run):
    """Totals that the model conserves.  The shared totals are the conserved ones when the export block borrows importin beta and Ran;
    the block-only sums are reported under their own names.  These are not independent extra stocks."""
    if run.nct_cfg is None:
        return dict(values={}, status=dict(all=not_applicable('no transport block in this run')))
    comp = run.competitor in ('zero', 'positive')
    v, st = {}, {}
    for g, members in GROUPS.items():
        names = [nct(s) for s in members]
        if comp and g in ('KPNA', 'KPNB1'):
            names += list(COMPETITOR_NAMES[2:])
        v['%s_total_NCT_block_uM' % g] = run.sum(names)
    # TDP-43 is supplied and lost through the host: the block total is not conserved, the total minus its own net-supply counters is
    v['TDP_total_minus_supply_plus_loss_uM'] = v['TDP_total_NCT_block_uM'] - run.col(nct('TDP_supply')) + run.col(nct('TDP_loss'))
    if comp:
        v['competitor_total_uM'] = run.sum(list(COMPETITOR_NAMES))
    else:
        st['competitor_total_uM'] = not_applicable('competitor branch is switched off')
    rp = run.names_like('nrt_protein_', '_KPNB1_cytoplasmic_uM') + run.names_like('nrt_protein_', '_KPNB1_nuclear_uM')
    if rp:
        v['KPNB1_total_shared_uM'] = v['KPNB1_total_NCT_block_uM'] + run.sum(rp)
    else:
        st['KPNB1_total_shared_uM'] = not_applicable('no ribosomal-protein import states in this run')
    pre = run.names_like('nrt_pre', '_XPO1_RanGTP_nuclear_uM') + run.names_like('nrt_pre', '_XPO1_RanGTP_cytoplasmic_uM')
    if pre and run.config.get('RNA_export') is not None:
        v['Ran_total_shared_uM'] = v['Ran_total_NCT_block_uM'] + run.config['RNA_export']['XPO1_Ran_units_per_particle'] * run.sum(pre)
    else:
        st['Ran_total_shared_uM'] = not_applicable('no pre-ribosome export states or parameters in this run')
    conserved = ['KPNA_total_NCT_block_uM', 'CAS_total_NCT_block_uM', 'NTF2_total_NCT_block_uM', 'TDP_total_minus_supply_plus_loss_uM']
    conserved += ['KPNB1_total_shared_uM' if 'KPNB1_total_shared_uM' in v else 'KPNB1_total_NCT_block_uM', 'Ran_total_shared_uM' if 'Ran_total_shared_uM' in v else 'Ran_total_NCT_block_uM']
    conserved += ['competitor_total_uM'] if comp else []
    return dict(values=v, status=st, conserved=conserved,
                note='KPNA and KPNB1 totals contain both competitor complexes; the competitor complexes contain no Ran.  When the export block is present the '
                     'block-only sums of KPNB1 and Ran are NOT conserved (ribosomal proteins borrow importin beta, pre-ribosome export complexes hold Ran): '
                     'the conserved totals are the shared ones.  TDP_total_NCT_block is not conserved either (synthesis and loss).')


def drift(values):
    """Largest deviation of each conserved total from its first value."""
    return {k: float(np.max(np.abs(a - a[0]))) for k, a in values.items()}


def rangtp_gradient_balance(run, supports=None):
    """Balance of free cytoplasmic RanGTP (transport_codex.fluxes, rna_transport_codex.chemistry), with the competitor term.

        dC/dt = P c6 (N - C) + k_off [CAS.KPNA.RanGTP]_c
                - ( k_GAP c3 + k_rel ([KPNB1]_c + [KPNA.KPNB1]_c + [TDP.KPNA.KPNB1]_c + [X.KPNA.KPNB1]_c) + k_CAS c5 [CAS]_c [KPNA]_c + k_RP sum[RP.KPNB1]_c ) C

    The stationary form  N / C = 1 + (removal - k_off [..]_c / C) / (P c6)  is compared with the stored gradient only where the trajectory is
    stationary for this species; on a transient the residual of the full balance with a finite-difference derivative is reported instead."""
    p = run.nct_cfg
    if p is None:
        return not_applicable('no transport block in this run')
    s = dict(import_binding=1., facilitated_pore=1., RCC1=1., RanGAP_RanBP=1., NTF2_binding=1., CAS_binding=1., passive_pore=1.)
    declared = supports if supports is not None else (run.passport.get('transport_supports') or {}).get('values')
    if declared is None:
        return undefined('the supports of the transport block (schedule multipliers) of this run are not in the passport')
    s.update(declared)
    r = run.r
    c = lambda q: run.col(nct(q))
    C, N = c('RanGTP_c'), c('RanGTP_n') / r
    P = p['passive_Ran_permeability_s_inv'] * s['passive_pore']
    if P <= 0:
        return undefined('passive Ran permeability (with its support) is zero')
    terms = dict(GAP=np.full(len(C), p['RanGAP_s_inv'] * s['RanGAP_RanBP']),
                 importin_binding=p['Ran_release_uM_inv_s'] * (c('KPNB1_c') + c('KPNA_KPNB1_c') + c('TDP_KPNA_KPNB1_c')),
                 CAS_assembly=p['CAS_assembly_uM_inv2_s'] * s['CAS_binding'] * c('CAS_c') * c('KPNA_c'))
    if run.competitor in ('zero', 'positive'):
        terms['competitor_complex_unloading'] = p['Ran_release_uM_inv_s'] * run.col(COMPETITOR_NAMES[2])
    rp = run.names_like('nrt_protein_', '_KPNB1_cytoplasmic_uM')
    if rp:
        e = run.config.get('RNA_export')
        if e is None:
            return undefined('ribosomal-protein states present but RNA_export parameters are not in the passport')
        terms['ribosomal_protein_unloading'] = e['RP_Ran_release_uM_inv_s'] * run.sum(rp)
    removal = sum(terms.values())
    source = p['dissociation_s_inv'] * c('CAS_KPNA_RanGTP_c')
    out = dict(terms_over_P={k: (v / P) for k, v in terms.items()}, definitions=DEFINITIONS_VERSION, supports=s)
    pos = C > 0
    saved, rebuilt = np.full(len(C), np.nan), np.full(len(C), np.nan)
    saved[pos] = N[pos] / C[pos]
    rebuilt[pos] = 1 + (removal[pos] - source[pos] / C[pos]) / P
    out['gradient_saved'], out['gradient_stationary_formula'] = saved, rebuilt
    out['points_with_zero_cytoplasmic_RanGTP'] = int((~pos).sum())
    t = run.time_s
    rhs = P * (N - C) + source - removal * C                    # the right-hand side of the balance, from the saved states
    throughput = (P * N + source + (removal + P) * C) / 2       # mean of gross inflow and gross outflow
    if len(C) < 3 or not np.all(np.diff(t) > 0):
        out['stationary'] = not_assessed('fewer than three strictly increasing time points: the derivative cannot be estimated')
        return out
    # transient check: the balance integrated over the window (trapezoid on the saved grid) against the actual change of the pool
    scale = trapezoid(throughput, t)
    out['integral_balance'] = dict(change_of_pool_uM=float(C[-1] - C[0]), integral_of_right_hand_side_uM=trapezoid(rhs, t),
                                   relative_residual=float((C[-1] - C[0] - trapezoid(rhs, t)) / scale) if scale > 0 else None,
                                   note='trapezoid on the saved output grid: an approximation whose error falls with the output step; it is not a solver tolerance')
    # stationarity is judged from the data alone: finite-difference derivative of the saved pool against the throughput
    dC = np.gradient(C, t)
    steady = pos & (throughput > 0) & (np.abs(dC) < 1e-6 * np.where(throughput > 0, throughput, 1.))
    out['relative_derivative'] = np.where(throughput > 0, dC / np.where(throughput > 0, throughput, 1.), np.nan)
    if steady.any():
        out['stationary'] = dict(status='assessed', points=int(steady.sum()), of_points=int(len(C)), criterion='|dC/dt| < 1e-6 of the throughput (finite differences of the saved pool)',
                                 max_relative_mismatch=float(np.max(np.abs(rebuilt[steady] / saved[steady] - 1))))
    else:
        out['stationary'] = not_applicable('transient trajectory: |dC/dt| is not below 1e-6 of the throughput at any saved point; the stationary formula is not a valid check here '
                                           '(see integral_balance)')
    return out


BUDGET_WINDOW_RULE = ('grid-exact-1: the requested window must lie inside the saved data and both of its bounds must be saved time points '
                      '(equal within tolerance_s, default 0); nothing is clipped to the available fragment and cumulative counters are not interpolated; '
                      'at a repeated time the window starts at the last and ends at the first occurrence')


def window_rows(t, t_start_s, t_end_s, tolerance_s=0.):
    """Rows of a requested window under BUDGET_WINDOW_RULE: dict(status='covered', first, last) or dict(status='not_covered', reason, inner)."""
    t = np.asarray(t, float)
    inner = np.flatnonzero((t >= t_start_s) & (t <= t_end_s))
    out = dict(status='not_covered', inner=(int(inner[0]), int(inner[-1])) if len(inner) >= 2 and t[inner[-1]] > t[inner[0]] else None)
    if not t_end_s > t_start_s:
        out['reason'] = 'the requested window %g..%g s is empty or reversed' % (t_start_s, t_end_s)
        return out
    if t_start_s < t[0] - tolerance_s or t_end_s > t[-1] + tolerance_s:
        out['reason'] = 'the requested window %g..%g s is not covered by the saved data %g..%g s' % (t_start_s, t_end_s, t[0], t[-1])
        return out
    i0, i1 = np.flatnonzero(np.abs(t - t_start_s) <= tolerance_s), np.flatnonzero(np.abs(t - t_end_s) <= tolerance_s)
    off = [('start %.17g s' % t_start_s) for x in (i0,) if len(x) == 0] + [('end %.17g s' % t_end_s) for x in (i1,) if len(x) == 0]
    if off:
        out['reason'] = 'window bound not on the saved grid (%s): the bound lies between saved points and cumulative counters are not interpolated' % ', '.join(off)
        return out
    return dict(status='covered', first=int(i0[-1]), last=int(i1[0]))


def gtp_budget(run, t_start_s, t_end_s, tolerance_s=0., diagnostic_partial=False):
    """Mean budget of the somatic GTP pool over ONE requested window; every term over the same window, the local transfer integrated on the saved grid.

    d GTP/dt = (NDPK_forward - NDPK_reverse) - elongation - (RCC1_forward - RCC1_reverse) - (GTP_soma - GTP_local) / tau / (V_soma / V_process)

    The window is the REQUESTED one (BUDGET_WINDOW_RULE).  If the data do not cover it, or a bound is not a saved time point, the result is
    not_assessed with the reason and carries no closure.  diagnostic_partial=True additionally returns, under the key partial_diagnostic, the
    budget of the saved points inside the request, labelled as not being the budget of the requested window."""
    need = ('translation_GTP_uM', 'translation_GDP_uM', 'elongation_GTP_hydrolyzed_uM', 'NDPK_forward_uM', 'NDPK_reverse_uM')
    missing = [n for n in need if not run.has(n)]
    if missing:
        return not_applicable('no somatic guanylate module in this run: %s' % missing)
    for b in run.table.blocks:
        name = b['name']
        if 'mito' in name:
            return dict(status='not_supported', reason='block %s: the mitochondrial branch has its own GTP use and NDPK share; these terms are not implemented here, and an absent term must not be read as zero' % name)
        if (name.startswith('shared_') and name not in BUDGET_BLOCKS_VERIFIED) or b.get('supported') is False:
            return dict(status='not_supported', reason='block %s: its terms in the somatic GTP budget have not been reviewed; the budget is not reported rather than reported without them' % name)
    t = run.time_s
    requested = [float(t_start_s), float(t_end_s)]
    rows = window_rows(t, t_start_s, t_end_s, tolerance_s)
    if rows['status'] != 'covered':
        res = dict(status='not_assessed', reason=rows['reason'], requested_window_s=requested, data_window_s=[float(t[0]), float(t[-1])], window_rule=BUDGET_WINDOW_RULE)
        if diagnostic_partial and rows['inner'] is not None:
            part = _gtp_budget_terms(run, rows['inner'][0], rows['inner'][1])
            res['partial_diagnostic'] = dict(diagnostic_note='budget of the saved points inside the requested window only; it is NOT the budget of the requested window and closes no check of it',
                                             covered_fraction_of_request=float((part['actual_window_s'][1] - part['actual_window_s'][0]) / (t_end_s - t_start_s)), **part)
        return res
    out = _gtp_budget_terms(run, rows['first'], rows['last'])
    out.update(status='assessed', requested_window_s=requested, window_s=out['actual_window_s'], window_rule=BUDGET_WINDOW_RULE)
    return out


def _gtp_budget_terms(run, first, last):
    t = run.time_s
    sl = slice(first, last + 1)
    tw = t[sl]
    dt = tw[-1] - tw[0]
    d = lambda name: float((run.col(name)[last] - run.col(name)[first]) / dt)
    G = run.col('translation_GTP_uM')[sl]
    out = dict(actual_window_s=[float(tw[0]), float(tw[-1])], points=int(len(tw)), elongation=d('elongation_GTP_hydrolyzed_uM'), NDPK_net=d('NDPK_forward_uM') - d('NDPK_reverse_uM'),
               dGTP_dt=float((G[-1] - G[0]) / dt), GTP_mean_uM=trapezoid(G, tw) / dt, unit='uM of the somatic cytoplasmic reference volume per s')
    if run.nct_cfg is not None:
        out['Ran_net_RCC1_exchange'] = d(nct('RCC1_forward')) - d(nct('RCC1_reverse'))
    else:
        out['Ran_net_RCC1_exchange'] = 0.
        out['Ran_note'] = 'no transport block in this run'
    if run.has('local_translation_GTP_uM'):
        lt, geo = run.config.get('local_translation_effective'), run.passport['geometry_units']
        if lt is None or geo.get('soma_volume_um3') is None:
            out['local_transfer'] = undefined('local pool present but its exchange time or the compartment volumes are not in the passport')
        else:
            vp = np.pi * geo['process_radius_um'] ** 2 * geo['process_length_um'] * geo['process_accessible_fraction']
            flux = (G - run.col('local_translation_GTP_uM')[sl]) / lt[16] / (geo['soma_volume_um3'] / vp)
            out['local_transfer'] = trapezoid(flux, tw) / dt
            out['local_transfer_end_value'] = float(flux[-1])
            out['local_transfer_note'] = 'window mean of the saved values on the saved grid (trapezoid); the end value is shown only for comparison'
    else:
        out['local_transfer'] = 0.
    if is_value(out['local_transfer']):
        out['closure'] = out['NDPK_net'] - out['elongation'] - out['Ran_net_RCC1_exchange'] - out['local_transfer'] - out['dGTP_dt']
    ref, sub = run.config.get('substrate_reference'), run.config.get('translation_substrates')
    if ref is not None and sub is not None:
        basal = 2 * ref[0]
        gate = min(1., out['GTP_mean_uM'] / (sub['elongation_half_GTP_uM'] + out['GTP_mean_uM']) * (sub['elongation_half_GTP_uM'] + sub['GTP0_uM']) / sub['GTP0_uM'])
        out['basal_elongation_original'] = basal
        out['elongation_above_original_basal'] = dict(absolute=out['elongation'] - basal, relative=(out['elongation'] - basal) / basal)
        out['elongation_above_GTP_corrected_basal'] = dict(absolute=out['elongation'] - basal * gate, relative=(out['elongation'] - basal * gate) / (basal * gate), gate=gate)
        out['NDPK_extra_basal_use_in_sizing'] = sub.get('other_basal_GTP_use_uM_s', 0.)
        out['note'] = 'GTP0 is an initial assumption of the model, not a target; the two excesses use different bases and must not be mixed'
    return out

def observables(run):
    """Name-based replacement of observe_claude.observables: transport metrics (values only) plus the host observables that exist."""
    m = transport_metrics(run)
    o = dict(m['values'])
    u = dict(m['units'])
    for n in NEURON:
        if run.has(n):
            o[n] = run.col(n)
            u[n] = 'state unit of ' + n
    return o, u, m['status']


def counters(run):
    """Name-based replacement of observe_claude.counters: cumulative ledgers, to be differenced by the caller."""
    o = {}
    if run.nct_cfg is not None:
        o.update({'nct_' + n: run.col(nct(n)) for n in COUNTERS})
    o.update({n: run.col(n) for n in LEDGERS if run.has(n)})
    return o


def selected(run):
    """The pre-registered observables of the strict pairs.  A missing one is an error, never a silent omission."""
    o, _, status = observables(run)
    missing = [n for n in PREREGISTERED if n not in o]
    if missing:
        raise SchemaError('pre-registered observables not available in this run: %s (%s)' % (missing, {k: status[k] for k in missing if k in status}))
    return {n: o[n] for n in PREREGISTERED}
