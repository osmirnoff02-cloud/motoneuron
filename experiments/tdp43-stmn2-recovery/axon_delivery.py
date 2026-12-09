# -*- coding: utf-8 -*-
"""[claude] 2026-12-07. Plan item N10.2.3 (TDP-43 -> STMN2); context N13.2.1, N07.1.2.

Bench calculation of a link "axonal transport -> STMN2 in the axon".
Separate calculation: NOT the full neuron, NOT part of release 0.9.0, no human calibration.

Existing assembled model (release 0.9.0; read from the code, nothing changed there):
    M : STMN2 mRNA, column 10. Steady state = normalized Hill of functional nuclear TDP
        (capped by 1/basal productive fraction), decay time mrna_tau.
    B' = ln2/HLb*(translation_factor - B)       column 11, HLb = 7200 s (nucleus layer)
    A' = (gain*M - A)/tauA                      column 12, tauA = 218954 s; follows RNA, not B
    R' = (Hill(A) - R)/tauR                     column 13
Column 12 is read only by column 13; nothing else reads columns 12 and 13, so a new axonal
readout is one-way and can be computed on top of saved histories of M and B.

Candidate link (this file), every pool normalized to its rest value (all = 1 at gate g = 1):
    T1' = (n*k + d)*B        - (n*k*g + d)*T1
    Ti' = (n*k + d)*g*T(i-1) - (n*k*g + d)*Ti       i = 2..n
    a'  = ka*(g*Tn - a)
    Rn' = (Hill(a) - Rn)/tauR
k = 1/mean transit time, d = loss in transit (0 or ka), ka = ln2/axonal half-life,
g = transport gate (1 at rest, 0 = no movement).
It follows from mass pools S (body), T (in transit), A (axon):
    S' = J*f - (ks + kl)*S;   T' = kl*S - (k*g + d)*T;   A' = k*g*T - ka*A.
Loading from the body is not gated, so the body equation keeps its present form.

Bench simplifications (stated in the report):
    M' = (target - M)/mrna_tau    (nuclear processing 300 s and export 900 s are neglected);
    translation_factor = f*M      (ribosome and energy effects are absent; f = 0 emulates cycloheximide).

The script reads the saved 24 h histories and writes new time-stamped files only (mode 'x').
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

H = 3600.0
LN2 = float(np.log(2.0))

MODEL = dict(
    tdp_half_relative=26.77335687841716, tdp_hill=0.5, mrna_tau_s=79341.9489183482,
    body_half_life_s=7200.0,
    axonal_availability_tau_s=218954.46450770405, axonal_gain=1.0,
    regrowth_response_tau_s=92947.71958100927, regrowth_half_relative=0.5197160300934441,
    regrowth_hill=4.0, basal_productive_fraction=0.99)

# Scenario numbers of the candidate link. None of them is a human measurement.
LINK_SETS = {
    'base':      dict(hl_axon_h=1.5, transit_h=4.0, n=1, loss=False),
    'base_loss': dict(hl_axon_h=1.5, transit_h=4.0, n=1, loss=True),
    'fast':      dict(hl_axon_h=1.5, transit_h=0.3, n=1, loss=False),
    'fast_loss': dict(hl_axon_h=1.5, transit_h=0.3, n=1, loss=True),
    'slow':      dict(hl_axon_h=1.5, transit_h=24.0, n=1, loss=False),
    'slow_loss': dict(hl_axon_h=1.5, transit_h=24.0, n=1, loss=True),
    'long':      dict(hl_axon_h=1.5, transit_h=96.0, n=1, loss=False),
    'long_loss': dict(hl_axon_h=1.5, transit_h=96.0, n=1, loss=True),
    'hl0p8':     dict(hl_axon_h=0.8, transit_h=4.0, n=1, loss=False),
    'hl3':       dict(hl_axon_h=3.0, transit_h=4.0, n=1, loss=False),
    'n4':        dict(hl_axon_h=1.5, transit_h=4.0, n=4, loss=False),
    'n4_loss':   dict(hl_axon_h=1.5, transit_h=4.0, n=4, loss=True),
}
TDP_LEVELS = (0.8, 0.5, 0.25, 0.1)
GATES = (0.5, 0.25, 0.0)
REPORT_H = (6.0, 24.0, 72.0, 168.0, 336.0)

# Published observations used only as a form check (mouse sensory axons in culture).
MOUSE = dict(
    Shin2012=dict(doi='10.1073/pnas.1216204109', system='mouse DRG axons in culture',
                  chx_left_3h=0.12, chx_left_3h_sd=0.04, axotomy_left_3h=0.15, axotomy_left_3h_sd=0.02,
                  half_life_h=dict(cycloheximide=1.5, axotomy=0.8, JNK_inhibitor=2.5),
                  read='abstract and selected sentences of the PMC page; figure legends not read in full'),
    Danos2025=dict(doi='10.1091/mbc.E25-01-0005', system='mouse sensory axons in culture',
                   chx_left_1p5h=0.80, chx_left_3h=0.40, axotomy_left_1h=0.60, axotomy_left_2h=0.30,
                   read='abstract and selected sentences of the PMC page; figure legends not read in full'))


def hill(z, k, h):
    z = np.maximum(z, 0.0)
    zh, kh = z ** h, k ** h
    return zh * (1.0 + kh) / (zh + kh)


def mrna_target(functional_tdp):
    return float(min(1.0 / MODEL['basal_productive_fraction'],
                     hill(functional_tdp, MODEL['tdp_half_relative'], MODEL['tdp_hill'])))


def link_rates(hl_axon_h, transit_h, n, loss):
    ka = LN2 / (hl_axon_h * H)
    k = 1.0 / (transit_h * H)
    d = ka if loss else 0.0
    return ka, k, d


def gate_steady(g, hl_axon_h, transit_h, n, loss):
    """Rest-normalized axonal level at a constant gate and B = 1."""
    ka, k, d = link_rates(hl_axon_h, transit_h, n, loss)
    if g == 0.0:
        return 0.0
    return float((g * (n * k + d) / (n * k * g + d)) ** n)


def link_rhs(B, T, a, g, ka, k, d, n):
    dT = np.empty(n)
    dT[0] = (n * k + d) * B - (n * k * g + d) * T[0]
    for i in range(1, n):
        dT[i] = (n * k + d) * g * T[i - 1] - (n * k * g + d) * T[i]
    return dT, ka * (g * T[n - 1] - a)


def run_chain(t_h, *, target=1.0, f=1.0, gate=1.0, hl_body_h=None, hl_axon_h, transit_h, n, loss, y0=None):
    """Full bench chain from rest with constant inputs after t = 0. Returns a dict of series on t_h."""
    hlb = MODEL['body_half_life_s'] if hl_body_h is None else hl_body_h * H
    ka, k, d = link_rates(hl_axon_h, transit_h, n, loss)
    tauM, tauA, tauR = MODEL['mrna_tau_s'], MODEL['axonal_availability_tau_s'], MODEL['regrowth_response_tau_s']
    kh, hh = MODEL['regrowth_half_relative'], MODEL['regrowth_hill']

    def rhs(_, y):
        M, B = y[0], y[1]
        T = y[2:2 + n]
        a, Ao, Rn, Ro = y[2 + n:6 + n]
        out = np.empty_like(y)
        out[0] = (target - M) / tauM
        out[1] = LN2 / hlb * (f * M - B)
        dT, da = link_rhs(B, T, a, gate, ka, k, d, n)
        out[2:2 + n] = dT
        out[2 + n] = da
        out[3 + n] = (MODEL['axonal_gain'] * M - Ao) / tauA
        out[4 + n] = (hill(a, kh, hh) - Rn) / tauR
        out[5 + n] = (hill(Ao, kh, hh) - Ro) / tauR
        return out

    y = np.ones(6 + n) if y0 is None else np.asarray(y0, float)
    t = np.asarray(t_h, float) * H
    sol = solve_ivp(rhs, (t[0], t[-1]), y, t_eval=t, method='LSODA', rtol=1e-10, atol=1e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    z = sol.y
    assert np.isfinite(z).all() and z.min() > -1e-9
    return dict(t_h=np.asarray(t_h, float), M=z[0], B=z[1], transit_last=z[1 + n], a_new=z[2 + n],
                A_old=z[3 + n], R_new=z[4 + n], R_old=z[5 + n], rest_residual=float(np.abs(rhs(0.0, np.ones(6 + n))).max())
                if (target == 1.0 and f == 1.0 and gate == 1.0) else None)


def run_on_series(t_s, M, B, *, gate=1.0, hl_axon_h, transit_h, n, loss):
    """Old and new axonal readouts driven by saved full-neuron series of M (col 10) and B (col 11)."""
    keep = np.r_[np.diff(t_s) > 0, True]
    t_s, M, B = t_s[keep], M[keep], B[keep]
    ka, k, d = link_rates(hl_axon_h, transit_h, n, loss)
    tauA = MODEL['axonal_availability_tau_s']

    def rhs(t, y):
        m = np.interp(t, t_s, M)
        b = np.interp(t, t_s, B)
        dT, da = link_rhs(b, y[:n], y[n], gate, ka, k, d, n)
        return np.r_[dT, da, (MODEL['axonal_gain'] * m - y[n + 1]) / tauA]

    sol = solve_ivp(rhs, (t_s[0], t_s[-1]), np.ones(n + 2), t_eval=t_s, method='LSODA',
                    rtol=1e-10, atol=1e-13, max_step=30.0)
    if not sol.success:
        raise RuntimeError(sol.message)
    return t_s, sol.y[n], sol.y[n + 1], keep


def at(series, t_h, hours):
    return [float(np.interp(h, t_h, series)) for h in hours]


def half_deficit_time(t_h, x, x_final):
    """First time when the deficit 1 - x reaches half of the final deficit 1 - x_final."""
    full = 1.0 - x_final
    if full <= 1e-9:
        return None
    dev = 1.0 - x
    idx = np.flatnonzero(dev >= 0.5 * full)
    if len(idx) == 0:
        return None
    i = idx[0]
    if i == 0:
        return float(t_h[0])
    w = (0.5 * full - dev[i - 1]) / (dev[i] - dev[i - 1])
    return float(t_h[i - 1] + w * (t_h[i] - t_h[i - 1]))


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for part in iter(lambda: fh.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--histories', required=True)
    ap.add_argument('--config', default=None)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out)
    assert out.is_dir(), out
    stamp = time.strftime('%Y%m%dT%H%M%S')
    res = dict(author='[claude]', created_local=time.strftime('%Y-%m-%d %H:%M:%S'), plan_ids=['N10.2.3'],
               status='bench calculation; not the full neuron; scenario numbers; no human calibration',
               model_numbers=MODEL, link_sets=LINK_SETS, script_sha256=sha(__file__),
               histories=dict(path=str(a.histories), sha256=sha(a.histories)))

    # 0. Model numbers against the configuration, when it is given.
    if a.config:
        c = json.loads(Path(a.config).read_text(encoding='utf-8'))
        sp, nu = c['stmn2_parameters'], c['nucleus']
        cmp_ = dict(tdp_half_relative=sp['tdp_half_relative'], tdp_hill=sp['tdp_hill'], mrna_tau_s=sp['mrna_tau_s'],
                    axonal_availability_tau_s=sp['axonal_availability_tau_s'], axonal_gain=sp['axonal_gain'],
                    regrowth_response_tau_s=sp['regrowth_response_tau_s'],
                    regrowth_half_relative=sp['regrowth_half_relative'], regrowth_hill=sp['regrowth_hill'],
                    body_half_life_s=nu['STMN2_protein_half_life_s'],
                    basal_productive_fraction=nu['basal_STMN2_productive_fraction'])
        bad = {k: (MODEL[k], v) for k, v in cmp_.items() if MODEL[k] != v}
        assert not bad, bad
        res['config'] = dict(path=str(a.config), sha256=sha(a.config), numbers_equal=True,
                             chain_body_half_life_s_not_used_by_assembly=sp['somatodendritic_protein_half_life_s'])

    # 1. Rest: every derivative is zero at the rest point for every link set.
    rest = {}
    for name, ls in LINK_SETS.items():
        r = run_chain([0.0, 336.0], **ls)
        rest[name] = dict(rhs_max=r['rest_residual'],
                          drift_336h=float(max(abs(r[k][-1] - 1.0) for k in ('M', 'B', 'a_new', 'A_old', 'R_new', 'R_old'))))
    res['rest_check'] = rest
    # Share of the loaded protein that reaches the axon at rest (1 when nothing is lost in transit).
    res['arrival_share_at_rest'] = {name: float((ls['n'] * link_rates(**ls)[1] / (ls['n'] * link_rates(**ls)[1] + link_rates(**ls)[2])) ** ls['n'])
                                    for name, ls in LINK_SETS.items()}
    assert max(v['rhs_max'] for v in rest.values()) == 0.0
    assert max(v['drift_336h'] for v in rest.values()) < 1e-9

    # 2. Saved 24 h histories of the full neuron: reproduce column 12 from column 10, then the new readout.
    z = np.load(a.histories)
    branches = sorted({k.split('__')[0] for k in z.files})
    hist = {}
    for b in branches:
        t, M, B, A = (np.asarray(z[f'{b}__{k}'], float) for k in ('t', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon'))
        row = dict(points=int(len(t)), end_h=float(t[-1] / H), saved_end=dict(M=float(M[-1]), B=float(B[-1]), A=float(A[-1])))
        for name in ('base', 'fast', 'base_loss'):
            ts, a_new, A_re, keep = run_on_series(t, M, B, **LINK_SETS[name])
            if name == 'base':
                row['column12_max_abs_error'] = float(np.abs(A_re - A[keep]).max())
                row['column12_recomputed_end'] = float(A_re[-1])
            row[f'a_new_end_{name}'] = float(a_new[-1])
        # translation factor implied by the body equation (finite differences on the 600 s grid)
        g600 = np.arange(0.0, t[-1] + 1.0, 600.0)
        keep = np.r_[np.diff(t) > 0, True]
        Bg, Mg = np.interp(g600, t[keep], B[keep]), np.interp(g600, t[keep], M[keep])
        fac = Bg[1:-1] + (Bg[2:] - Bg[:-2]) / 1200.0 * MODEL['body_half_life_s'] / LN2
        row['implied_translation_factor_end'] = float(fac[-1])
        row['implied_translation_factor_over_M_end'] = float(fac[-1] / Mg[-2])
        hist[b] = row
    res['saved_histories'] = hist
    res['column12_reproduced'] = bool(max(v['column12_max_abs_error'] for v in hist.values()) < 1e-6)

    # 3. TDP loss at a normal gate, 336 h.
    grid = np.round(np.arange(0.0, 336.0 + 1e-9, 0.05), 6)
    courses = []
    loss_tab = {}
    for level in TDP_LEVELS:
        target = mrna_target(level)
        per = dict(mrna_target=target, regrowth_final=float(hill(target, MODEL['regrowth_half_relative'], MODEL['regrowth_hill'])))
        for name, ls in LINK_SETS.items():
            r = run_chain(grid, target=target, **ls)
            fin = target * gate_steady(1.0, **ls)
            row = dict(a_new=at(r['a_new'], grid, REPORT_H), R_new=at(r['R_new'], grid, REPORT_H),
                       a_new_half_deficit_h=half_deficit_time(grid, r['a_new'], fin),
                       R_new_half_deficit_h=half_deficit_time(grid, r['R_new'], per['regrowth_final']))
            per[name] = row
            if name == 'base':
                per['old'] = dict(M=at(r['M'], grid, REPORT_H), B=at(r['B'], grid, REPORT_H),
                                  A_old=at(r['A_old'], grid, REPORT_H), R_old=at(r['R_old'], grid, REPORT_H),
                                  M_half_deficit_h=half_deficit_time(grid, r['M'], target),
                                  B_half_deficit_h=half_deficit_time(grid, r['B'], target),
                                  A_old_half_deficit_h=half_deficit_time(grid, r['A_old'], target),
                                  R_old_half_deficit_h=half_deficit_time(grid, r['R_old'], per['regrowth_final']))
                step = 20  # 1 h
                for i in range(0, len(grid), step):
                    courses.append((f'tdp{level}', 'base', grid[i], r['M'][i], r['B'][i], r['A_old'][i], r['a_new'][i],
                                    r['R_old'][i], r['R_new'][i]))
        loss_tab[str(level)] = per
    res['tdp_loss'] = dict(report_hours=REPORT_H, levels=loss_tab)

    # 4. Transport gate at normal TDP, 336 h. The old readout does not react by construction.
    gate_tab = {}
    for g in GATES:
        per = {}
        for name, ls in LINK_SETS.items():
            r = run_chain(grid, gate=g, **ls)
            fin = gate_steady(g, **ls)
            i = int(np.argmin(r['a_new']))
            per[name] = dict(a_new=at(r['a_new'], grid, REPORT_H), R_new=at(r['R_new'], grid, REPORT_H),
                             a_new_steady=fin, R_new_steady=float(hill(fin, MODEL['regrowth_half_relative'], MODEL['regrowth_hill'])),
                             a_new_min=float(r['a_new'][i]), a_new_min_h=float(grid[i]),
                             a_new_3h=float(np.interp(3.0, grid, r['a_new'])),
                             A_old_max_change=float(np.abs(r['A_old'] - 1.0).max()))
            if name in ('base', 'base_loss'):
                for j in range(0, len(grid), 20):
                    courses.append((f'gate{g}', name, grid[j], r['M'][j], r['B'][j], r['A_old'][j], r['a_new'][j],
                                    r['R_old'][j], r['R_new'][j]))
        gate_tab[str(g)] = per
    res['transport_gate'] = dict(report_hours=REPORT_H, gates=gate_tab)

    # 5. Both together: functional TDP 0.5 and gate 0.5.
    both = {}
    target = mrna_target(0.5)
    for name in ('base', 'base_loss', 'slow', 'slow_loss'):
        ls = LINK_SETS[name]
        r = run_chain(grid, target=target, gate=0.5, **ls)
        both[name] = dict(a_new=at(r['a_new'], grid, REPORT_H), R_new=at(r['R_new'], grid, REPORT_H),
                          A_old=at(r['A_old'], grid, REPORT_H), R_old=at(r['R_old'], grid, REPORT_H),
                          a_new_steady=target * gate_steady(0.5, **ls))
    res['tdp0p5_gate0p5'] = both

    # 6. Form check against mouse sensory axons: synthesis stop (f = 0) and axotomy (g = 0).
    fine = np.round(np.arange(0.0, 6.0 + 1e-9, 0.01), 6)
    chx = []
    for hl_body in (0.5, 1.0, 2.0):
        for transit in (0.1, 0.3, 1.0, 4.0):
            for hl_axon in (0.8, 1.5):
                for loss in (False, True):
                    r = run_chain(fine, f=0.0, hl_body_h=hl_body, hl_axon_h=hl_axon, transit_h=transit, n=1, loss=loss)
                    chx.append(dict(hl_body_h=hl_body, transit_h=transit, hl_axon_h=hl_axon, loss_in_transit=loss,
                                    left_1p5h=float(np.interp(1.5, fine, r['a_new'])),
                                    left_3h=float(np.interp(3.0, fine, r['a_new']))))
    axo = {str(hl): dict(left_1h=float(0.5 ** (1.0 / hl)), left_2h=float(0.5 ** (2.0 / hl)), left_3h=float(0.5 ** (3.0 / hl)))
           for hl in (0.8, 1.15, 1.5, 3.0)}
    res['mouse_form_check'] = dict(observations=MOUSE, cycloheximide=chx, axotomy_by_axonal_half_life_h=axo,
                                   old_readout_cannot_represent=('column 12 follows mRNA with 60.8 h; it has no input for a '
                                                                 'synthesis stop or a transport stop'),
                                   old_readout_left_3h_if_mRNA_lost_at_once=float(np.exp(-3 * H / MODEL['axonal_availability_tau_s'])))

    jf = out / f'bench_{stamp}_claude.json'
    with open(jf, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    cf = out / f'courses_{stamp}_claude.csv'
    with open(cf, 'x', encoding='utf-8', newline='') as fh:
        fh.write('scenario,link_set,t_h,M,B,A_old,a_new,R_old,R_new\n')
        for row in courses:
            fh.write(f'{row[0]},{row[1]},{row[2]:.2f},' + ','.join(f'{v:.6f}' for v in row[3:]) + '\n')
    print(json.dumps(dict(json=str(jf), csv=str(cf), column12_reproduced=res['column12_reproduced'],
                          column12_errors={b: v['column12_max_abs_error'] for b, v in hist.items()}), indent=1))


if __name__ == '__main__':
    sys.exit(main())
