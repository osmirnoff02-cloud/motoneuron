"""[claude] 2026-11-24. N11.1.1, step L2: candidate module "lysosome core" for the soma.

Status: candidate on a bench. NOT connected to the full neuron; shared code and defaults unchanged.

What it adds to the existing effective queues of the host (recycling.py: lysosomal
peptides L -> free amino acids A -> export):
  * an explicit lumen of one representative lysosome (population of N identical lysosomes):
    pH, membrane potential, Cl-, K+, Na+ (the validated Ishida 2013 bench, donor_ishida2013_claude);
  * the V-ATPase of the Grabe-Oster rotor program (vatpase_grabe2000_claude, grid pump_grid.json),
    driven by the ATP free energy of the host (ATP, ADP, Pi) and by a Michaelis-Menten substrate factor;
  * pH dependence of lysosomal hydrolysis and of the proton-coupled part of amino-acid export;
  * the ATP cost of acidification, as a ledger in uM of the soma volume;
  * protons that leave the lumen together with exported amino acids.

Reference closure (keeps the host's resting state unchanged):
  * the reference lumen is a steady state by construction: ClC-7 at equilibrium (Cl_L from it),
    K+ and Na+ have no pathway by default, pump = leak + proton-coupled export;
  * the passive outflow at the reference equals the initial alkalinisation rate after V-ATPase block
    times buffer and volume (Maxson 2022, HeLa); this sets P_H;
  * the pump number N_V is then the outflow divided by the rate of one rotor unit at the reference;
  * hydrolysis and export multipliers are exactly 1 at the reference.
Every number that is not derived is a scenario value; sources and status are in LYSOSOME_CORE_SOURCES.
"""
from dataclasses import dataclass, fields, replace
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
NA = 6.02214076e23
FARADAY = 96485.33212
R_GAS = 8.314462618
LN10 = math.log(10.)


@dataclass(frozen=True)
class LysosomeCoreParameters:
    # population and geometry
    lysosomes_per_soma: float = 300.
    diameter_um: float = 0.339
    buffer_mM_per_pH: float = 23.5
    C0_uF_cm2: float = 1.
    psi_out_mV: float = -50.
    psi_in_mV: float = 0.
    RTF_mV: float = 25.69
    # reference lumen
    pH_ref: float = 4.31
    psi_total_ref_mV: float = -10.
    K_L_ref_mM: float = 5.
    Na_L_ref_mM: float = 145.
    alkalinization_pH_per_min: float = .198
    # [claude] 2026-11-24, L3: proton-leak law. 'ghk' = H+ conductance (Ishida 2013 form);
    # 'carrier_HK' = saturable electroneutral H+/K+ exchange (H+ out, K+ in), half-saturated at carrier_pK,
    # with K+ recycled by a K+ channel (P_K_cm_s > 0 required). Chosen form is a scenario; see L3 note.
    leak_law: str = 'ghk'             # [claude] 2026-11-25, L4a: back to 'ghk' together with the pH-dependent buffer
                                      # (L3 default was 'carrier_HK' with a constant buffer)
    carrier_pK: float = 6.5
    # [claude] 2026-11-25, L4a: regulated V1/V0 assembly. assembly_ref = assembled fraction of the lysosomal pumps at
    # the reference (1.0 = no regulation, the L2/L3 behaviour). Target fraction follows luminal pH through the
    # membrane/cytosol ratio r = a/(1-a): r = r_ref * exp(ln(G_max) * (s(pH) - s(pH_ref))), s = logistic((pH-mid)/width),
    # so that full neutralisation multiplies r by at most G_max (Stransky & Forgac 2015: chloroquine 2.6x in HEK293T).
    assembly_ref: float = .3          # L4a default; resting assembled fraction not measured (grid 1 / 0.5 / 0.3 / 0.2 / 0.1)
    assembly_gain_max: float = 2.6
    assembly_pH_mid: float = 6.0
    assembly_pH_width: float = .3
    assembly_tau_s: float = 60.
    # [claude] 2026-11-25, L4a addendum 3: optional pH-dependent buffer. buffer_hi_mM_per_pH <= 0 keeps the constant
    # buffer (buffer_mM_per_pH). Otherwise beta = buffer_mM_per_pH at pH <= buffer_pH_lo, buffer_hi_mM_per_pH at
    # pH >= buffer_pH_hi, log-linear in between. Motivation: HeLa estimates of one laboratory, 23.5 mM/pH at resting pH
    # (Maxson 2022) and about 3 mM/pH after drift to pH ~6 (Johnson 2016 Fig. 4b); the pH of the first is not read.
    buffer_hi_mM_per_pH: float = 3.0  # L4a default (Johnson 2016 Fig. 4b); 0 restores the constant buffer of L2/L3
    buffer_pH_lo: float = 5.0
    buffer_pH_hi: float = 6.1
    # cytosol of the soma (saved resting run of the full neuron; pH_C is a scenario value)
    pH_C: float = 7.2
    K_C_mM: float = 140.3
    Na_C_mM: float = 6.37
    Cl_C_mM: float = 8.78
    # counter-ion pathways
    ClC_per_um2: float = 3450.
    clc_n: float = 2.
    P_K_cm_s: float = 0.              # L4a: back to 0 with 'ghk' (L3 used 7.1e-7 to recycle K+ for the carrier)
    P_Na_cm_s: float = 0.
    P_Cl_cm_s: float = 0.
    # pump energetics and kinetics
    dG0_kJ_mol: float = 30.5
    Pi_mM: float = 1.
    temperature_K: float = 310.15
    ATP_Km_uM: float = 62.
    ADP_Ki_uM: float = 37.
    Pi_Ki_mM: float = 10.5
    H_per_ATP: float = 2.
    # hydrolysis and export
    hydrolysis_pH50: float = 5.5
    hydrolysis_hill: float = 2.
    export_H_coupled_fraction: float = .5
    export_pK: float = 6.4            # L4a: conditional on the module's own pH 1-2 h after pump block (Abu-Remaileh alanine):
                                      # 6.16-6.69 with the L4a defaults; L3 value 7.0 was conditional on the carrier law
    H_per_coupled_AA: float = 1.
    # host reference (saved resting run; used only for the closure)
    soma_volume_um3: float = 1451.0499718918395
    ATP_ref_uM: float = 2911.42
    ADP_ref_uM: float = 13.234
    input_ref_uM_s: float = 0.0024624151   # residues entering the lysosomal queue at rest; export = recoverable * input
    provenance: str = ('Bench candidate, 2026-11-24. Geometry: HeLa lysosome diameter 339 nm (de Araujo 2020 Table 1 from '
                       'Yordanov 2019). Buffer 23.5 mM/pH and alkalinisation 0.198 pH/min after concanamycin A: Maxson 2022 HeLa. '
                       'pH_ref 4.31: Hasan 2023 human iPSC i3Neurons (cortical, not motor neurons). Cytosolic ions, ATP, ADP, '
                       'export: saved resting run of the full neuron (A_OFF_cont_L1). ClC-7 density, law and leaflet potentials: '
                       'Ishida 2013. Pump: Grabe-Oster rotor program (rat/bovine-calibrated). ATP Km, ADP Ki, Pi Ki: David & Baron '
                       '1994 chicken kidney vesicles. Lysosome number, psi_ref, Pi, dG0, hydrolysis pH law and export coupling: '
                       'scenario assumptions without a measured motor-neuron value.')

    def vector(self):
        names = [f.name for f in fields(self) if f.name not in ('provenance', 'leak_law')]
        if self.leak_law not in ('ghk', 'carrier_HK'):
            raise ValueError('leak_law must be ghk or carrier_HK')
        if self.leak_law == 'carrier_HK' and self.P_K_cm_s <= 0:
            raise ValueError('carrier_HK needs a K+ channel (P_K_cm_s > 0) to recycle K+')
        v = np.array([float(getattr(self, n)) for n in names])
        if not np.all(np.isfinite(v)):
            raise ValueError('non-finite lysosome parameter')
        positive = ('lysosomes_per_soma', 'diameter_um', 'buffer_mM_per_pH', 'C0_uF_cm2', 'RTF_mV', 'alkalinization_pH_per_min',
                    'K_C_mM', 'Cl_C_mM', 'clc_n', 'Pi_mM', 'temperature_K', 'ATP_Km_uM', 'ADP_Ki_uM', 'Pi_Ki_mM', 'H_per_ATP',
                    'hydrolysis_hill', 'soma_volume_um3', 'ATP_ref_uM', 'ADP_ref_uM', 'input_ref_uM_s')
        for n in positive:
            if getattr(self, n) <= 0:
                raise ValueError('%s must be positive' % n)
        for n in ('Na_C_mM', 'K_L_ref_mM', 'Na_L_ref_mM', 'ClC_per_um2', 'P_K_cm_s', 'P_Na_cm_s', 'P_Cl_cm_s', 'H_per_coupled_AA'):
            if getattr(self, n) < 0:
                raise ValueError('%s must be non-negative' % n)
        if self.buffer_hi_mM_per_pH < 0 or (self.buffer_hi_mM_per_pH > 0 and self.buffer_pH_hi <= self.buffer_pH_lo):
            raise ValueError('buffer law parameters out of range')
        if not (0. < self.assembly_ref <= 1. and self.assembly_gain_max >= 1. and self.assembly_pH_width > 0
                and self.assembly_tau_s > 0):
            raise ValueError('assembly parameters out of range')
        if self.P_Cl_cm_s > 0 and self.ClC_per_um2 > 0:
            # ClC-7 equilibrium and Cl- Nernst equilibrium cannot both hold at an arbitrary (pH_ref, psi_ref):
            # the reference would not be a steady state (found on the bench 2026-11-24)
            raise ValueError('closure does not support a Cl- channel together with ClC-7')
        if not 0 <= self.export_H_coupled_fraction <= 1:
            raise ValueError('export_H_coupled_fraction outside [0, 1]')
        if not (3.5 <= self.pH_ref <= 7.0 and 6.0 <= self.pH_C <= 8.0):
            raise ValueError('pH outside the supported range')
        if not self.provenance.strip():
            raise ValueError('provenance required')
        return v


# Scenario grids (not measured confidence limits). Registry: research/neuron-parameter-ranges.md.
LYSOSOME_CORE_RANGES = dict(
    lysosomes_per_soma=[100., 300., 1000.], diameter_um=[.339, .41, .68], buffer_mM_per_pH=[23.5, 40., 60.],
    pH_ref=[4.31, 4.5, 4.8], psi_total_ref_mV=[-30., -10., 20.], alkalinization_pH_per_min=[.1, .198, .4],
    pH_C=[7.0, 7.2, 7.4], ClC_per_um2=[0., 3450., 10000.], Pi_mM=[.5, 1., 3.], dG0_kJ_mol=[28., 30.5, 32.],
    ATP_Km_uM=[62., 95., 191.], ADP_Ki_uM=[17., 37., 100.], H_per_ATP=[2., 10. / 3.],
    hydrolysis_pH50=[5.0, 5.5, 6.0], hydrolysis_hill=[1., 2., 3.],
    export_H_coupled_fraction=[0., .5, 1.], export_pK=[6.2, 6.4, 6.7], H_per_coupled_AA=[0., 1., 2.],
    carrier_pK=[6.0, 6.5, 7.0], P_K_cm_s=[7.1e-7, 7.1e-6],
    assembly_ref=[1., .5, .3, .2, .1], assembly_gain_max=[1.5, 2.6, 4.], assembly_pH_mid=[5.5, 6.0, 6.5],
    assembly_pH_width=[.2, .3, .5], assembly_tau_s=[60., 300., 900.])
LYSOSOME_CORE_SWITCHES = dict(leak_law=['carrier_HK', 'ghk'])

LYSOSOME_CORE_SOURCES = {
    'diameter_um': 'de Araujo 2020 Traffic 21:60, Table 1 (from Yordanov 2019): HeLa 339 nm, HT1080 410 nm; Ishida 2013 rat liver 680 nm',
    'buffer_mM_per_pH': 'Maxson 2022 JCB e202107174: 23.5 mM/pH (HeLa, NH4Cl pulse); Ishida 2013 used 40; Van Dyke 1993 60->20 (via Ishida)',
    'alkalinization_pH_per_min': 'Maxson 2022: 0.198 +- 0.1 pH/min initial rate after concanamycin A (HeLa)',
    'pH_ref': 'Hasan 2023 Mol Neurodegener 18:87: 4.31 +- 0.16 control human iPSC i3Neurons (GRN KO 4.81 +- 0.24)',
    'ATP_Km_uM': 'David & Baron 1994 JBC 269:30158: 62 uM kidney, 191 uM osteoclast vesicles; Arai 1993 JBC 268:5649: 95 uM rat liver lysosomal enzyme',
    'ADP_Ki_uM': 'David & Baron 1994: competitive, 37 uM kidney, 17 uM osteoclast',
    'Pi_Ki_mM': 'David & Baron 1994: non-competitive, 10.5 mM kidney, 5.5 mM osteoclast',
    'H_per_ATP': 'Donor rotor 2 (6 sites, 3 ATP/turn); mammalian structure 10 H+/3 ATP as cited by Maxson 2022 (Abbas 2020)',
    'ClC_per_um2': 'Ishida 2013: 5000 ClC-7 per 0.68 um lysosome (fit), i.e. about 3450 per um2',
    'lysosomes_per_soma': 'unknown for motor neurons; scenario only',
    'psi_total_ref_mV': 'scenario; Ishida 2013 ClC-7 steady states -11..+9 mV on the bench',
    'hydrolysis_pH50': 'assumption; no measured pH-activity law of neuronal lysosomal proteolysis read',
    'export_pK': 'L3 conditional calibration: Abu-Remaileh 2017 alanine 0.14 -> 0.06 per min after V-ATPase block (HEK-293T) '
                 'gives pK 7.0 at the module pH 7.13 after 1 h block; the cell pH in that experiment was not measured',
    'leak_law': 'L3: Johnson 2016 Fig. 4c (HeLa) alkalinisation after concanamycin A is nearly linear 5.2 -> 6.9; '
                'an H+ conductance fails the pre-set criterion, saturable H+/K+ exchange (pK 6.0-7.0) passes with buffer 23.5',
    'carrier_pK': 'L3: accepted 6.0 / 6.5 / 7.0 (RMS 0.089 / 0.077 / 0.095 pH against Fig. 4c); molecular identity unknown',
    'P_K_cm_s': 'Ishida 2013 Table 1 (valinomycin-scale value, Hartmann & Verkman 1990); here only recycles K+ for the carrier',
}

_GRID = None


def pump_grid():
    global _GRID
    if _GRID is None:
        g = json.loads((HERE / 'pump_grid.json').read_text(encoding='utf-8'))
        _GRID = dict(dG=np.array(g['dG_kT'], float), psi=np.array(g['psi_mV'], float), pH=np.array(g['pH'], float),
                     J=np.array(g['J_V_H_per_s'], float), pH_cyt=g['pH_cyt'])
    return _GRID


def _locate(ax, x):
    x = min(max(x, ax[0]), ax[-1])
    i = int(min(np.searchsorted(ax, x, side='right') - 1, len(ax) - 2))
    return i, (x - ax[i]) / (ax[i + 1] - ax[i])


def pump_unit_rate(pH_L, psi_mV, dG_kT, counter=None):
    """Trilinear interpolation of J_V (H+/s into the lumen per rotor unit), values clamped to the grid."""
    g = pump_grid()
    if counter is not None and not (g['dG'][0] <= dG_kT <= g['dG'][-1] and g['psi'][0] <= psi_mV <= g['psi'][-1]
                                    and g['pH'][0] <= pH_L <= g['pH'][-1]):
        counter['clamped'] = counter.get('clamped', 0) + 1
    i, a = _locate(g['dG'], dG_kT); j, b = _locate(g['psi'], psi_mV); k, c = _locate(g['pH'], pH_L)
    J = g['J']
    out = 0.
    for di, wa in ((0, 1 - a), (1, a)):
        for dj, wb in ((0, 1 - b), (1, b)):
            for dk, wc in ((0, 1 - c), (1, c)):
                out += wa * wb * wc * J[i + di, j + dj, k + dk]
    return out


def ghk_cation_efflux(U, c_lumen, c_bath):
    # [claude] 2026-11-24, L3: |U| clipped at 60 (1.5 V) only to keep trial solver steps finite; physical states stay far below
    U = min(max(U, -60.), 60.)
    if abs(U) < 1e-9:
        return c_lumen - c_bath
    return U * (c_lumen - c_bath * math.exp(-U)) / (-math.expm1(-U))


def ghk_anion_influx(U, c_lumen, c_bath):
    U = min(max(U, -60.), 60.)
    if abs(U) < 1e-9:
        return c_bath - c_lumen
    return U * (c_lumen - c_bath * math.exp(U)) / (-math.expm1(U))


def clc_turnover(dmu_mV):
    x = .5 + .5 * math.tanh((dmu_mV + 250.) / 75.)
    return x * .3 * dmu_mV + (1. - x) * 1.5e-5 * dmu_mV ** 3


class LysosomeCore:
    """Closed reference and right-hand side for one representative lysosome plus a host stand-in queue."""

    STATE = ('pH_L', 'Cl_L_mM', 'K_L_mM', 'Na_L_mM', 'psi_mV',
             'host_lysosomal_peptides_uM_aa', 'host_lysosomal_free_AA_uM',
             'ledger_pump_H_mM', 'ledger_leak_H_mM', 'ledger_ClC_H_mM', 'ledger_AA_H_mM',
             'ledger_ATP_used_uM_soma', 'ledger_input_uM', 'ledger_hydrolyzed_uM', 'ledger_exported_uM',
             'ledger_returned_uM', 'ledger_lost_uM',
             'ledger_K_channel_out_mM', 'ledger_Na_channel_out_mM', 'ledger_carrier_K_in_mM',
             'assembled_fraction')

    def __init__(self, p=None, *, hydrolysis_s=1800., export_s=900., recoverable=.8):
        self.p = p = p or LysosomeCoreParameters()
        p.vector()
        self.hydrolysis_s, self.export_s, self.recoverable = hydrolysis_s, export_s, recoverable
        r_cm = p.diameter_um / 2 * 1e-4
        self.V_L = 4. / 3. * math.pi * r_cm ** 3 * 1e-3            # litres
        self.S_cm2 = 4. * math.pi * r_cm ** 2
        self.mV_per_mM = FARADAY * self.V_L / (p.C0_uF_cm2 * 1e-6 * self.S_cm2)
        self.per_s = self.S_cm2 * 1e-6 / self.V_L * 1e3             # cm/s * mM -> mM/s
        self.per_ion = 1e3 / (NA * self.V_L)                        # ions/s -> mM/s
        self.uM_soma_per_ion = 1e6 / (NA * p.soma_volume_um3 * 1e-15)
        self.N_ClC = p.ClC_per_um2 * self.S_cm2 * 1e8
        self.psi_ref = p.psi_total_ref_mV - (p.psi_out_mV - p.psi_in_mV)
        # ClC-7 equilibrium sets the reference luminal chloride
        s = self.surface_conc(p.pH_ref, 1., 0., 0.)
        lnClL0 = ((p.clc_n + 1.) * self.psi_ref + p.RTF_mV * math.log(s['H_L'] / s['H_C'])) / (p.clc_n * p.RTF_mV) \
            + math.log(s['Cl_C'])
        si = math.exp(-p.psi_in_mV / p.RTF_mV)
        self.Cl_ref = math.exp(lnClL0) * si
        # a permeant cation must sit at its Nernst equilibrium for the reference to be a steady state
        so = math.exp(-p.psi_out_mV / p.RTF_mV)
        nernst = lambda c_bath: c_bath * so * math.exp(-self.psi_ref / p.RTF_mV) / si
        self.K_ref = nernst(p.K_C_mM) if p.P_K_cm_s > 0 else p.K_L_ref_mM
        self.Na_ref = nernst(p.Na_C_mM) if p.P_Na_cm_s > 0 else p.Na_L_ref_mM
        # reference host and pump state
        self.dG_ref = self.dG_kT(p.ATP_ref_uM, p.ADP_ref_uM)
        self.sat_ref = self.saturation(p.ATP_ref_uM, p.ADP_ref_uM)
        self.L_ref = None
        # passive outflow at the reference = alkalinisation rate * buffer * volume (H+/s per lysosome)
        out_ref = p.alkalinization_pH_per_min / 60. * self.beta(p.pH_ref) / self.per_ion
        # [claude] 2026-11-24: export derived from the queue's own reference (a rounded audit value left a
        # 1.6e-5 relative mismatch and failed check C1 on the first run)
        self.export_ref = recoverable * p.input_ref_uM_s
        self.AA_H_ref = self.coupled_AA_H(1., self.export_ref)       # H+/s per lysosome at h = h_ref
        leak_ref = out_ref - self.AA_H_ref
        if leak_ref <= 0:
            raise ValueError('coupled export alone exceeds the measured outflow')
        U = self.psi_ref / p.RTF_mV
        if p.leak_law == 'carrier_HK':
            # electroneutral H+/K+ exchange carries the whole leak at the reference; the K+ channel returns
            # the same K+ flux, which sets K_ref slightly above its Nernst value
            self.P_H = 0.
            self.J_carrier_ref = leak_ref                               # H+/s per lysosome
            so = math.exp(-p.psi_out_mV / p.RTF_mV)
            X = leak_ref * self.per_ion / (p.P_K_cm_s * self.per_s)    # required GHK term, mM
            KC0 = p.K_C_mM * so
            KL0 = (X * (-math.expm1(-U)) / U + KC0 * math.exp(-U)) if abs(U) > 1e-9 else X + KC0
            self.K_ref = KL0 / si
            # [claude] 2026-11-25: thermodynamic limit added. 1:1 electroneutral exchange stops when
            # H_L/H_C = K_L/K_C (surface factors cancel for two monovalent cations). The first version
            # (2026-11-24) lacked this term and drove the lumen above cytosolic pH after pump block.
            self.carrier_drive_ref = self.carrier_drive(p.pH_ref, self.K_ref)
            if self.carrier_drive_ref <= 0:
                raise ValueError('carrier cannot export protons at the reference state')
        else:
            self.J_carrier_ref = 0.
            s = self.surface_conc(p.pH_ref, self.Cl_ref, self.K_ref, self.Na_ref)
            self.P_H = leak_ref * self.per_ion / (self.per_s * ghk_cation_efflux(U, s['H_L'], s['H_C']))
        self.J_unit_ref = pump_unit_rate(p.pH_ref, self.psi_ref, self.dG_ref)
        if self.J_unit_ref <= 0:
            raise ValueError('pump cannot acidify at the reference state')
        self.N_V = out_ref / self.J_unit_ref                 # assembled pumps at the reference
        self.N_total = self.N_V / p.assembly_ref              # assembled + disassembled (V0 with a free V1 pool)
        self.out_ref = out_ref
        self.h_ref = self.export_h(p.pH_ref)
        self.a_ref = self.hydrolysis_a(p.pH_ref)
        self.counter = {}

    # ---- laws ----
    def surface_conc(self, pH_L, Cl, K, Na):
        p = self.p
        so = math.exp(-p.psi_out_mV / p.RTF_mV); si = math.exp(-p.psi_in_mV / p.RTF_mV)
        return dict(H_L=10. ** (-pH_L) * 1e3 * si, H_C=10. ** (-p.pH_C) * 1e3 * so, K_L=K * si, K_C=p.K_C_mM * so,
                    Na_L=Na * si, Na_C=p.Na_C_mM * so, Cl_L=Cl / si, Cl_C=p.Cl_C_mM / so)

    def dG_kT(self, ATP_uM, ADP_uM):
        p = self.p
        RT = R_GAS * p.temperature_K / 1000.
        return (p.dG0_kJ_mol + RT * math.log(max(ATP_uM, 1e-9) * 1e-6 / (max(ADP_uM, 1e-9) * 1e-6 * p.Pi_mM * 1e-3))) / RT

    def saturation(self, ATP_uM, ADP_uM):
        p = self.p
        a = max(ATP_uM, 0.)
        return a / (p.ATP_Km_uM * (1. + max(ADP_uM, 0.) / p.ADP_Ki_uM) + a) / (1. + p.Pi_mM / p.Pi_Ki_mM)

    def hydrolysis_a(self, pH_L):
        p = self.p
        return 1. / (1. + 10. ** (p.hydrolysis_hill * (pH_L - p.hydrolysis_pH50)))

    def beta(self, pH_L):
        """Luminal buffer capacity, mM per pH unit."""
        p = self.p
        if p.buffer_hi_mM_per_pH <= 0:
            return p.buffer_mM_per_pH
        u = min(max((pH_L - p.buffer_pH_lo) / (p.buffer_pH_hi - p.buffer_pH_lo), 0.), 1.)
        return p.buffer_mM_per_pH * (p.buffer_hi_mM_per_pH / p.buffer_mM_per_pH) ** u

    def protons_bound_change(self, pH_from, pH_to):
        """Change of total luminal protons (mM) between two pH values: -integral of beta dpH."""
        p = self.p
        if p.buffer_hi_mM_per_pH <= 0:
            return -p.buffer_mM_per_pH * (pH_to - pH_from)
        lo, hi, b0 = p.buffer_pH_lo, p.buffer_pH_hi, p.buffer_mM_per_pH
        L, r = hi - lo, p.buffer_hi_mM_per_pH / p.buffer_mM_per_pH

        def F(x):                      # integral of beta from lo to x
            if x <= lo:
                return b0 * (x - lo)
            if x <= hi:
                return b0 * L / math.log(r) * (r ** ((x - lo) / L) - 1.)
            return b0 * L / math.log(r) * (r - 1.) + b0 * r * (x - hi)
        return -(F(pH_to) - F(pH_from))

    def pH_from_protons(self, q):
        """Inverse of protons_bound_change(7.0, pH) = q (mM): luminal pH for proton content q counted from pH 7."""
        p = self.p
        if p.buffer_hi_mM_per_pH <= 0:
            return 7.0 - q / p.buffer_mM_per_pH
        lo, hi, b0 = p.buffer_pH_lo, p.buffer_pH_hi, p.buffer_mM_per_pH
        L, r = hi - lo, p.buffer_hi_mM_per_pH / p.buffer_mM_per_pH
        F_hi = b0 * L / math.log(r) * (r - 1.)
        Fv = -self.protons_bound_change(lo, 7.0) - q                # F(pH) = F(7) - q, F(lo) = 0
        if Fv <= 0:
            return lo + Fv / b0
        if Fv <= F_hi:
            return lo + L * math.log(1. + Fv * math.log(r) / (b0 * L)) / math.log(r)
        return hi + (Fv - F_hi) / (b0 * r)

    def assembly_target(self, pH_L):
        p = self.p
        if p.assembly_ref >= 1.:
            return 1.
        sig = lambda x: 1. / (1. + math.exp(-(min(max(x, 0.), 14.) - p.assembly_pH_mid) / p.assembly_pH_width))
        r = p.assembly_ref / (1. - p.assembly_ref) * math.exp(math.log(p.assembly_gain_max) * (sig(pH_L) - sig(p.pH_ref)))
        return r / (1. + r)

    def carrier_h(self, pH_L):
        return 1. / (1. + 10. ** (pH_L - self.p.carrier_pK))

    def carrier_drive(self, pH_L, K_L):
        """h(H_L) - h(H_eq), H_eq = H_C * K_L / K_C (bulk), h(H) = H / (H + K_half); zero at exchange equilibrium."""
        p = self.p
        H_eq = 10. ** (-p.pH_C) * max(K_L, 0.) / p.K_C_mM
        K_half = 10. ** (-p.carrier_pK)
        return self.carrier_h(pH_L) - H_eq / (H_eq + K_half)

    def export_h(self, pH_L):
        return 1. / (1. + 10. ** (pH_L - self.p.export_pK))

    def export_multiplier(self, pH_L):
        f = self.p.export_H_coupled_fraction
        return (1. - f) + f * self.export_h(pH_L) / self.h_ref

    def hydrolysis_multiplier(self, pH_L):
        return self.hydrolysis_a(pH_L) / self.a_ref

    def coupled_AA_H(self, h_ratio, export_uM_s):
        """H+/s per lysosome leaving with the proton-coupled part of the export."""
        p = self.p
        coupled_uM_s = export_uM_s * p.export_H_coupled_fraction * h_ratio / ((1. - p.export_H_coupled_fraction)
                                                                              + p.export_H_coupled_fraction * h_ratio) \
            if export_uM_s > 0 else 0.
        return p.H_per_coupled_AA * coupled_uM_s / self.uM_soma_per_ion / p.lysosomes_per_soma

    # ---- state ----
    def reference_state(self):
        p = self.p
        input_uM_s = p.input_ref_uM_s
        L = input_uM_s * self.hydrolysis_s
        A = self.recoverable * input_uM_s * self.export_s
        y = np.zeros(len(self.STATE))
        y[:7] = [p.pH_ref, self.Cl_ref, self.K_ref, self.Na_ref, self.psi_ref, L, A]
        y[20] = p.assembly_ref
        self.input_ref = input_uM_s
        return y

    def fluxes(self, y, host):
        """host: dict ATP_uM, ADP_uM, input_uM_s, pump_support (0..1), leak_scale, capacity (host z72)."""
        p = self.p
        pH_L, Cl, K, Na, psi, L, A = y[:7]
        pH_L = min(max(pH_L, 0.), 14.)   # [claude] L3: keeps trial solver steps finite; physical states stay within 3.5-8
        s = self.surface_conc(pH_L, max(Cl, 1e-12), max(K, 0.), max(Na, 0.))
        U = psi / p.RTF_mV
        dmu = (p.clc_n + 1.) * psi + p.RTF_mV * (math.log(s['H_L'] / s['H_C']) + p.clc_n * math.log(s['Cl_C'] / s['Cl_L']))
        clc = self.N_ClC * clc_turnover(dmu) * self.per_ion
        ghk_H = ghk_cation_efflux(U, s['H_L'], s['H_C'])
        carrier = (host.get('leak_scale', 1.) * self.J_carrier_ref * self.per_ion * self.carrier_drive(pH_L, K)
                   / self.carrier_drive_ref) if p.leak_law == 'carrier_HK' else 0.
        # protonophore (CCCP/FCCP-like) adds an H+ conductance in cm/s
        leak = host.get('leak_scale', 1.) * self.P_H * self.per_s * ghk_H + carrier             + host.get('protonophore_cm_s', 0.) * self.per_s * ghk_H
        k_out = p.P_K_cm_s * self.per_s * ghk_cation_efflux(U, s['K_L'], s['K_C'])
        na_out = p.P_Na_cm_s * self.per_s * ghk_cation_efflux(U, s['Na_L'], s['Na_C'])
        cl_in = p.P_Cl_cm_s * self.per_s * ghk_anion_influx(U, s['Cl_L'], s['Cl_C'])
        # overrides isolate the thermodynamic (dG) and kinetic (saturation) routes in scenario analysis
        dG = host['dG_kT'] if 'dG_kT' in host else self.dG_kT(host['ATP_uM'], host['ADP_uM'])
        sat = host['sat_rel'] if 'sat_rel' in host else self.saturation(host['ATP_uM'], host['ADP_uM']) / self.sat_ref
        unit = pump_unit_rate(pH_L, psi, dG, self.counter)
        a = min(max(y[20], 0.), 1.)
        pump_ions = host.get('pump_support', 1.) * self.N_total * a * unit * sat   # H+/s per lysosome
        pump = pump_ions * self.per_ion
        hyd_mult = self.hydrolysis_multiplier(pH_L)
        exp_mult = self.export_multiplier(pH_L)
        hyd = max(L, 0.) / self.hydrolysis_s * host.get('capacity', 1.) * hyd_mult
        ex = max(A, 0.) / self.export_s * exp_mult
        h_ratio = self.export_h(pH_L) / self.h_ref
        aa_h = self.coupled_AA_H(h_ratio, ex) * self.per_ion
        ATP_uM_s = p.lysosomes_per_soma * pump_ions / p.H_per_ATP * self.uM_soma_per_ion
        return dict(clc=clc, leak=leak, carrier=carrier, k_out=k_out, na_out=na_out, cl_in=cl_in, pump=pump, aa_h=aa_h, hyd=hyd, ex=ex,
                    ATP_uM_s=ATP_uM_s, hyd_mult=hyd_mult, exp_mult=exp_mult, dG_kT=dG, sat_rel=sat, unit=unit,
                    psi_total=psi + p.psi_out_mV - p.psi_in_mV)

    def rhs(self, t, y, host_at):
        host = host_at(t)
        f = self.fluxes(y, host)
        p = self.p
        dH = f['pump'] - f['clc'] - f['leak'] - f['aa_h']
        dCl = p.clc_n * f['clc'] + f['cl_in']
        dK, dNa = -f['k_out'] + f['carrier'], -f['na_out']
        inp = host.get('input_uM_s', self.input_ref)
        d = np.zeros(len(self.STATE))
        pH_used = y[0]
        d[0] = -dH / self.beta(pH_used)
        d[1], d[2], d[3] = dCl, dK, dNa
        d[4] = self.mV_per_mM * (dH + dK + dNa - dCl)
        d[5] = inp - f['hyd']
        d[6] = self.recoverable * f['hyd'] - f['ex']
        d[7:12] = [f['pump'], f['leak'], f['clc'], f['aa_h'], f['ATP_uM_s']]
        d[12:17] = [inp, f['hyd'], f['ex'], f['ex'], (1. - self.recoverable) * f['hyd']]
        d[17:20] = [f['k_out'], f['na_out'], f['carrier']]
        if p.assembly_ref < 1.:
            d[20] = (self.assembly_target(pH_used) - y[20]) / p.assembly_tau_s
        else:
            d[20] = (1. - y[20]) / p.assembly_tau_s     # stays at 1; avoids an empty Jacobian column (L4a fix)
        return d

    def summary(self):
        p = self.p
        return dict(V_L=self.V_L, S_um2=self.S_cm2 * 1e8, Cl_ref_mM=self.Cl_ref, psi_ref_mV=self.psi_ref,
                    dG_ref_kT=self.dG_ref, saturation_ref=self.sat_ref, P_H_cm_s=self.P_H, N_V=self.N_V,
                    N_ClC=self.N_ClC, J_unit_ref=self.J_unit_ref, leak_law=p.leak_law, K_ref_mM=self.K_ref,
                    J_carrier_ref_H_per_s=self.J_carrier_ref, outflow_ref_H_per_s=self.out_ref,
                    assembly_ref=p.assembly_ref, N_total=self.N_total,
                    assembly_target_at_pH7=self.assembly_target(7.0) if p.assembly_ref < 1. else 1.,
                    AA_H_ref_H_per_s=self.AA_H_ref,
                    ATP_per_s_per_lysosome=self.out_ref / p.H_per_ATP,
                    ATP_uM_s_soma=p.lysosomes_per_soma * self.out_ref / p.H_per_ATP * self.uM_soma_per_ion)


def balances(core, y, y0):
    """Maximal absolute violations of the module's conservation laws along a trajectory."""
    p = core.p
    d = y - y0
    # [claude] 2026-11-25: with a pH-dependent buffer the proton content is a nonlinear function of pH, so this balance
    # holds only to solver tolerance (a proton-content state was tried and reverted: it made rest runs fail in Radau)
    dH_total = np.array([core.protons_bound_change(y0[0], v) for v in y[:, 0]])
    out = dict(
        protons_mM=float(np.max(abs(dH_total - (d[:, 7] - d[:, 8] - d[:, 9] - d[:, 10])))),
        chloride_mM=float(np.max(abs(d[:, 1] - p.clc_n * d[:, 9] - 0.)) if p.P_Cl_cm_s == 0 else np.nan),
        charge_mV=float(np.max(abs(d[:, 4] - core.mV_per_mM * (dH_total + d[:, 2] + d[:, 3] - d[:, 1])))),
        ATP_vs_pump_uM=float(np.max(abs(d[:, 11] - p.lysosomes_per_soma * d[:, 7] / core.per_ion / p.H_per_ATP
                                        * core.uM_soma_per_ion))),
        peptides_uM=float(np.max(abs(d[:, 5] - (d[:, 12] - d[:, 13])))),
        free_AA_uM=float(np.max(abs(d[:, 6] - (core.recoverable * d[:, 13] - d[:, 14])))),
        residues_uM=float(np.max(abs(d[:, 5] + d[:, 6] + d[:, 15] + d[:, 16] - d[:, 12]))),
        potassium_mM=float(np.max(abs(d[:, 2] - (d[:, 19] - d[:, 17])))),
        sodium_mM=float(np.max(abs(d[:, 3] + d[:, 18]))),
        min_state=float(np.min(y[:, [1, 2, 3, 5, 6]])))
    return out
