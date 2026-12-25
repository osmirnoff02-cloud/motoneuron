"""[codex] 2026-12-10. Optional research links. No solver or independent clock.

Equations and scenario sets from Claude's calpain_npc v1–v3 and
stmn2_axon_delivery_bench. The companion algebra checks compare both sources.
Keep relative pools outside the conserved physical-state schema.
"""
import numpy as np

NPC_CHANNELS = {
    'uniform': (.8, 2., 2.),
    'cargo_leak': (0., 2., 1.),
    'carrier_and_cargo_leak': (.8, 2., 1.),
    'carrier': (.8, 1., 1.),
    'ran_leak': (0., 1., 2.),
}
TRANSIT = {name + ('_loss' if loss else ''): (1.5, hours, n, loss)
           for name, hours, n in [('base', 4., 1), ('fast', .3, 1), ('slow', 24., 1),
                                  ('long', 96., 1), ('n4', 4., 4)]
           for loss in (False, True)}
TRANSIT.update(hl0p8=(.8, 4., 1, False), hl3=(3., 4., 1, False))
NUPS = ('NUP153', 'NUP62', 'NUP88')
HALF_LIVES_D = (1.661401738, 6.544973224, 7.339531957)
KEY = 'research_links_v1'


def fraction_schedule(segments, raw, name):
    a = np.asarray(raw, float)
    if (a.shape != (len(segments), 3) or not np.isfinite(a).all()
            or not np.array_equal(a[:, :2], segments[:, :2])
            or np.any((a[:, 2] < 0.) | (a[:, 2] > 1.))):
        raise ValueError(name + ' requires matching [start_s, end_s, fraction in 0..1]')
    return a.copy()


def transcription(net, precursor, processing_tau_s, factor):
    # Experiment 02. Scale inflow only. Processing of existing RNA continues.
    return net + (factor - 1.) * (net + max(precursor, 0.) / processing_tau_s)


def take_options(kw):
    return {k: kw.pop(k) for k in (
        'calpain_npc_scenario', 'calpain_activity_rest', 'calpain_turnover_share',
        'stmn2_delivery_scenario', 'stmn2_delivery_schedule', 'stmn2_use_spectrin',
        'tardbp_transcription_schedule', 'calpain_feedback_schedule', 'research_links_initial',
        'unc13a_parameters', 'unc13a_rescue_schedule', 'adar2_parameters',
        'adar2_feedback_schedule', 'fragment_seed_schedule', 'qr_rescue_schedule') if k in kw}


class Links:
    def __init__(self, options, segments, ncts, nucleus, feedback_gain, *,
                 nuclear_reference=None, priming_tau_s=None):
        self.record = {}
        self.columns = []
        self.schedules = {}
        self.npc = options.get('calpain_npc_scenario')
        self.delivery = options.get('stmn2_delivery_scenario')
        self.spectrin = options.get('stmn2_use_spectrin', False)
        if type(self.spectrin) is not bool:
            raise ValueError('stmn2_use_spectrin must be a boolean')
        if self.npc is not None:
            if self.npc not in NPC_CHANNELS or ncts is None:
                raise ValueError('Named NPC scenario and detailed nuclear transport required')
            # These channels have one owner. Independent group interventions survive.
            if np.any(ncts[:, [3, 8]] != 1.) or np.any(ncts[:, 9:12] != 1.):
                raise ValueError('Do not apply pore damage twice via the NCT schedule')
            self.rest = float(options.get('calpain_activity_rest', np.nan))
            self.share = float(options.get('calpain_turnover_share', .2))
            if not (np.isfinite(self.rest) and self.rest > 0 and 0 <= self.share < 1):
                raise ValueError('Provide matched positive calpain_activity_rest and share in [0,1)')
            self.rates = np.log(2.) / (86400. * np.array(HALF_LIVES_D))
            self.channels = NPC_CHANNELS[self.npc]
            self.record['npc'] = dict(scenario=self.npc, activity_rest=self.rest,
                                      share=self.share, half_life_d=list(HALF_LIVES_D),
                                      channels=list(self.channels), weighting='equal')
            self.columns.extend(NUPS)
        elif 'calpain_activity_rest' in options or 'calpain_turnover_share' in options:
            raise ValueError('Missing calpain_npc_scenario')
        if self.delivery is not None:
            if self.delivery not in TRANSIT or nucleus is None:
                raise ValueError('Named delivery scenario and nuclear STMN2 required')
            half, hours, n, loss = TRANSIT[self.delivery]
            self.ka = np.log(2.) / (3600. * half)
            self.q = n / (3600. * hours)
            self.d = self.ka if loss else 0.
            self.feedback = feedback_gain if self.spectrin else 0.
            if not 0 <= self.feedback <= 1:
                raise ValueError('Spectrin delivery gain outside [0,1]')
            self.record['delivery'] = dict(scenario=self.delivery, half_life_h=half,
                                           transit_h=hours, stages=n, loss=loss,
                                           use_spectrin=self.spectrin, feedback_gain=self.feedback)
            self.columns.extend(f'STMN2_transit_{i+1}' for i in range(n))
        elif self.spectrin or options.get('stmn2_delivery_schedule') is not None:
            raise ValueError('Missing stmn2_delivery_scenario')
        for name in ('stmn2_delivery_schedule', 'tardbp_transcription_schedule', 'calpain_feedback_schedule'):
            if options.get(name) is not None:
                if name == 'calpain_feedback_schedule' and self.npc is None:
                    raise ValueError('Calpain feedback requires the NPC branch')
                if name != 'calpain_feedback_schedule' and nucleus is None:
                    raise ValueError(name + ' requires nuclear biosynthesis')
                self.schedules[name] = fraction_schedule(segments, options[name], name)
        self.transit_end = len(self.columns)
        self.unc13a = None
        self.pool_initial = [1.] * len(self.columns)
        if options.get('unc13a_parameters') is not None:
            if nucleus is None or nuclear_reference is None or priming_tau_s is None:
                raise ValueError('UNC13A requires nuclear biosynthesis and active staged terminal recycling')
            import unc13a as unc
            self.unc13a = unc.Branch(options['unc13a_parameters'], len(self.columns),
                                     nuclear_reference, priming_tau_s)
            self.columns.extend(unc.COLUMNS)
            self.pool_initial.extend(unc.INITIAL)
            self.record['unc13a'] = self.unc13a.record
        if options.get('unc13a_rescue_schedule') is not None:
            if self.unc13a is None:
                raise ValueError('UNC13A correction requires an enabled UNC13A branch')
            self.schedules['unc13a_rescue_schedule'] = fraction_schedule(
                segments, options['unc13a_rescue_schedule'], 'unc13a_rescue_schedule')
        self.size = self.pools = len(self.columns)
        self.adar2 = None
        if options.get('adar2_parameters') is not None:
            from adar2_feedback import Branch
            self.adar2 = Branch(self, options, segments, fraction_schedule)
            self.size = self.pools = len(self.columns)
        elif any(k in options for k in ('adar2_feedback_schedule','fragment_seed_schedule','qr_rescue_schedule')):
            raise ValueError('ADAR2 controls require the matching state layout')
        self.initial = options.get('research_links_initial')
        if self.initial is not None and not self.size:
            raise ValueError('No auxiliary states requested')

    def add_gates(self, branch):
        # [claude] 2026-12-16, N04.3.3. Named nonnegative states behind the pools, before the membrane ledgers.
        if self.size != self.pools or branch.region is not None:
            raise ValueError('Gates are added once, before the membrane ledgers')
        if set(branch.columns) & set(self.columns) or set(branch.schedules) & set(self.schedules):
            raise ValueError('Duplicate auxiliary name')
        branch.region = slice(self.size, self.size + len(branch.columns))
        self.columns.extend(branch.columns)
        self.pool_initial.extend(branch.initial)
        self.schedules.update(branch.schedules)
        self.record['nap_hcn'] = branch.record
        self.size = self.pools = len(self.columns)

    def add_membrane(self, membrane):
        if membrane.ledgers:
            self.record['membrane'] = membrane.record
            self.columns.extend(membrane.ledgers)
            self.size = len(self.columns)

    def check_hcn(self, values):
        for i,name in enumerate(self.columns):
            if name in ('NaP_HCN_soma_h_closed','NaP_HCN_process_h_closed'):
                a = np.asarray(values)[...,i]
                if not np.all(np.isfinite(a) & (a >= 0.) & (a <= 1.)):
                    raise ValueError('Invalid closed fraction '+name)

    def restore(self, checkpoint):
        saved = (checkpoint or {}).get(KEY)
        if checkpoint is not None and 'nap_hcn' in self.record and saved is None:
            raise ValueError('A fresh NaP/HCN origin or matching checkpoint is required')
        if saved is not None:
            if (saved['parameters'] != self.record or saved['columns'] != self.columns
                    or self.initial is not None or not self.size):
                raise ValueError('Research links differ from checkpoint or were reinitialized')
            value = saved['state']
        elif self.initial is not None:
            if not isinstance(self.initial, dict) or set(self.initial) != set(self.columns[:self.pools]):
                raise ValueError('Provide every named initial research pool exactly once')
            value = [self.initial[k] for k in self.columns[:self.pools]] + [0.] * (self.size - self.pools)
        elif self.size and checkpoint is not None:
            raise ValueError('Explicit research_links_initial required when adding links to a checkpoint')
        else:
            value = np.r_[np.asarray(self.pool_initial, float), np.zeros(self.size - self.pools)]
        x = np.array(value, float)
        if x.shape != (self.size,) or not np.isfinite(x).all() or np.any(x[:self.pools] < 0):
            raise ValueError('Invalid initial research link state')
        self.check_hcn(x)
        if self.npc is not None:
            self.pore_factors(x[:3])
        return x

    def checkpoint(self, x):
        if not self.size:
            return {}
        self.check_hcn(x)
        return {KEY: dict(parameters=self.record, columns=self.columns, state=x.tolist())}

    def pore_factors(self, n):
        phi, cargo, ran = self.channels
        damage = 1. - np.mean(n, axis=-1)
        controls = np.stack([1. - phi * damage, 1. + (cargo - 1.) * damage,
                             1. + (ran - 1.) * damage], axis=-1)
        if not np.isfinite(controls).all() or np.any((controls < 0.) | (controls > 2.)):
            raise ValueError('NUP state implies pore supports outside [0,2]')
        return controls

    def pore(self, x, activity, controls, dx, row=0):
        n = x[:3]
        if not np.isfinite(activity) or activity < 0:
            raise ValueError('Invalid instantaneous calpain activity')
        schedule = self.schedules.get('calpain_feedback_schedule')
        feedback = 1. if schedule is None else schedule[row, 2]
        dx[:3] = self.rates * ((1. - n) - feedback * self.share * (activity / self.rest - 1.) * n)
        out = np.ones(max(14, len(controls)))
        out[:len(controls)] = controls
        out[1], out[7], out[8] = self.pore_factors(n)
        out[9] = out[7]
        return out

    def finish(self, x, dx, z, result, row, nucv, axonal_gain, *, splice_support=1.):
        if self.delivery is not None:
            offset = 3 if self.npc is not None else 0
            t, dt = x[offset:self.transit_end], dx[offset:self.transit_end]
            gate = 1. - self.feedback * np.clip(1. - z[180], 0., 1.)
            if 'stmn2_delivery_schedule' in self.schedules:
                gate *= self.schedules['stmn2_delivery_schedule'][row, 2]
            # Normalized readout from the existing body pool. No extra synthesis.
            dt[:] = -(self.q * gate + self.d) * t
            dt[0] += (self.q + self.d) * z[11]
            dt[1:] += (self.q + self.d) * gate * t[:-1]
            result[12] = self.ka * (axonal_gain * gate * t[-1] - z[12])
        if 'tardbp_transcription_schedule' in self.schedules:
            factor = self.schedules['tardbp_transcription_schedule'][row, 2]
            result[321] = transcription(result[321], z[321], nucv[1], factor)
        if self.unc13a is not None:
            correction = self.schedules.get('unc13a_rescue_schedule')
            self.unc13a.rhs(x, dx, z, result[276], splice_support,
                            0. if correction is None else correction[row, 2])

    def observe(self, samples, count):
        if not self.size and not self.schedules:
            return {}
        info = dict(parameters=self.record, columns=self.columns, schedules=self.schedules)
        if self.size:
            states = np.vstack(samples)
            if states.shape != (count, self.size) or not np.isfinite(states).all() or np.any(states[:, :self.pools] < 0.):
                raise ArithmeticError('Invalid sampled research link states')
            self.check_hcn(states)
            info['state'] = states
            if self.npc is not None:
                info['facilitated_cargo_Ran'] = self.pore_factors(states[:, :3])
        return {'research_links_observation': info}
