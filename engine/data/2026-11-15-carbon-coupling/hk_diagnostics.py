"""[codex] 2026-11-21: read-only HK chemistry diagnostics, not a rate law.

The two fixed-free-Mg scenarios below are comparators at 38 C / pH 7 /
I=0.25 M. They do NOT set the neuron's Mg, temperature, CK/AK constants or
fluxes. Taylor1991's tissue MRS estimate is not a human motor-neuron range.
Golding1995 supplies the binding polynomials; Lawson1979's abstract supplies
Kobs(G6P hydrolysis)=110 M at the same stated conditions.
"""
from pathlib import Path
import numpy as np
from model_contracts import load_module

D = Path(__file__).resolve().parents[1]
G = load_module(D/'2026-11-05-Golding-Q3-recovery/source_chemistry.py',
                '_hk21_source_chemistry_codex')

# Comparisons only. Neither point is an adopted healthy-MN parameter.
MG_COMPARATORS_MM = (0.35, 1.0)


def chemical_comparator(free_Mg_mM, *, pH=7., temperature_C=38., ionic_strength_M=.25):
    """Reject extrapolation of the G6P hydrolysis anchor to other conditions."""
    if pH != 7. or temperature_C != 38. or ionic_strength_M != .25:
        raise ValueError('HK comparator anchored only at pH7 / 38C / I0.25M')
    c = G.golding_equilibrium(pH, free_Mg_mM, temperature_C, ionic_strength_M)
    f = c['species']['ATP']['fractions']
    return dict(free_Mg_mM=float(free_Mg_mM), pH=pH, temperature_C=temperature_C,
                ionic_strength_M=ionic_strength_M,
                MgATP2_fraction=f['Mg_bound'],
                nonMg_ATP_fraction=f['unprotonated']+f['protonated'],
                MgHATP_fraction=f['Mg_protonated'],
                CK_Kobs=c['CK_Kobs'], AK_Kobs=c['AK_Kobs'],
                ATP_hydrolysis_Kobs_M=c['ATP_hydrolysis_Kobs_M'],
                HK_Kapp=c['ATP_hydrolysis_Kobs_M']/110.,
                adopted_model_parameters=False, human_MN_calibrated=False)


def observe_hk(glucose_uM, ATP_uM, ADP_uM, G6P_uM, reference_ATP_uM, *, enabled):
    """Arrays have columns soma/process/terminal; no state is changed.

    Q/K is diagnostic only, at comparator chemistry, not a kinetic prediction.
    At zero substrates Q is undefined: NaN plus an explicit validity mask.
    The signed reaction drive is retained separately, including at boundaries.
    """
    g, a, d, q = (np.asarray(x, dtype=float) for x in
                   (glucose_uM, ATP_uM, ADP_uM, G6P_uM))
    if a.ndim != 2 or a.shape[1] != 3 or any(x.shape != a.shape for x in (g,d,q)):
        raise ValueError('Expected matching time-by-3 concentration arrays')
    ref = np.asarray(reference_ATP_uM, dtype=float)
    if ref.shape != (3,) or not np.isfinite(ref).all() or np.any(ref <= 0.):
        raise ValueError('Three positive finite reference ATP pools required')
    physical = np.isfinite(g)&np.isfinite(a)&np.isfinite(d)&np.isfinite(q)
    physical &= (g>=0.)&(a>=0.)&(d>=0.)&(q>=0.)
    valid = physical & (g>0.) & (a>0.)
    quotient = np.full_like(a, np.nan)
    np.divide(q*d, g*a, out=quotient, where=valid)
    peak_a = 554.*3.**(-.25)
    peak_term = peak_a/(1.+(peak_a/554.)**4)
    ref_term = ref/(1.+(ref/554.)**4)
    term = a/(1.+(a/554.)**4)
    scenarios = {}
    for mg in MG_COMPARATORS_MM:
        c = chemical_comparator(mg)
        drive = g*a-q*d/c['HK_Kapp']
        scenarios[str(mg)] = dict(**c, Q_over_Kapp=quotient/c['HK_Kapp'],
            reaction_drive_uM2=np.where(physical,drive,np.nan),
            forward_unfavourable=physical&(drive<0.),
            MgATP2_uM=a*c['MgATP2_fraction'], nonMg_ATP_uM=a*c['nonMg_ATP_fraction'])
    return dict(sides=['soma','process','terminal'], carbon_enabled=bool(enabled),
        Q=quotient, Q_valid=valid, physical_pools=physical,
        donor_ATP_factor=np.where(physical,term/ref_term,np.nan),
        ATP_only_max_over_reference=peak_term/ref_term,
        chemistry_scenarios=scenarios,
        scope='Read-only conditional comparison at 38C/pH7/I0.25M, not model Mg or temperature. '
              'Total freely diffusible ATP/ADP species; no kinetic/CK/AK changes. '
              'HK ATP factor inherited from lumped HK-PFK (Jolivet2015 Table2 A.30); '
              'no human-MN calibration. Q/K is not a reverse-rate measurement.')
