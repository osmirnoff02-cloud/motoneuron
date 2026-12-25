"""[claude] 2026-12-02. N03.2.2, шаг A5: миелиновый аксон взрослого мотонейрона (модель MRG) и немиелинизированный аксон G6.

Правила шага записаны в плане пункта до расчёта (research/plan-AIS-myelin-N0322.md, «Правила шага A5»); числа --
в assumptions.json (ключ a5_myelin_grid) и в реестре диапазонов (блок ais-n0322-myelin-grid-20261202).

Модель MRG (McIntyre, Richardson, Grill 2002, DOI 10.1152/jn.00353.2001): геометрия и построение повторяют файл авторов
MRGaxon.hoc (ModelDB 3810), уравнения узла -- собственная запись AXNODE.mod (механизм mrgnode.mod). Двойной кабель:
слой 0 механизма extracellular -- периаксональное пространство и миелин; узел заземлён (xg = 1e10). Код авторов в проект
не копируется. Немиелинизированный аксон G6 -- механизм ipscmulti профилей (как в N03.2.1).

Единицы: длины в мкм, время в мс, ток стимула в нА, плотности тока mA/cm2, заряд в пКл (нА*мс).

[claude] 2026-12-11, правки после независимой проверки (прежняя версия -- SHA-256 4c8897abb667...; расчёт волокна MRG
на допустимых входах не изменился):
  * проверка входов принимает числа numpy, отклоняет bool, нечисловые значения и неполный словарь множителей;
  * Q10 механизма считаются только в INITIAL и не входят в SaveState: после чужого finitialize при другой температуре
    восстановленное состояние получало чужие Q10. Теперь они сверяются и исправляются после restore (серии не затронуты:
    в каждом процессе было одно волокно);
  * py_rates отклоняет напряжение вне -200..+200 мВ, NaN и inf (раньше OverflowError, ZeroDivisionError или NaN молча);
  * блок U (немиелинизированный аксон): окно 150 мс вместо 30 (ключ a5_u_fix), проверка хвоста, фактическая длина и
    фактическое расстояние вместо номинальных; старые величины выводятся рядом;
  * r2 дополнительно отдаёт экстремум цикла восстановления и границы RRP; правило окна 5-15 мс не менялось.
Не всё вынесено в JSON: проводимости межузловой аксолеммы 0,001 и 0,0001 См/см2, множитель ёмкости 2 и константы кинетики
взяты из файлов авторов и записаны в коде; окна сверх- и подвозбудимости (5-15 и 20-100 мс), границы поиска R1
(0,1 / 5 / 80 мс), запас 5 мс после тестового стимула и предстимульный период блока U (200 мс) -- тоже в коде.
"""
from __future__ import annotations

import json
import math
import numbers
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
_ALL = json.loads((HERE / "assumptions.json").read_text(encoding="utf-8"))
GRID = _ALL["a5_myelin_grid"]
UFIX = _ALL["a5_u_fix"]                                   # исправление блока U от 2026-12-11
_GUARD = _ALL["a2_numeric_guards"]["myelin"]       # численные ограждения, не биологические диапазоны
MULT_KEYS = ("na", "ks", "leak", "bb", "equal")
MULT_BOUNDS = tuple(float(x) for x in _GUARD["scenario_multiplier_bounds"])
RATES_V_RANGE = tuple(float(x) for x in _GUARD["py_rates_voltage_range_mV"])
MRG_DLL = Path(__file__).with_name('nrnmech.dll')
FARADAY = 96485.33212          # Кл/моль
E_CHARGE = 1.602176634e-19     # Кл
NA_PER_ATP = float(GRID["na_per_atp"])

TABLE = GRID["mrg_table"]
GLOB = GRID["mrg_globals"]
NODE = GRID["node_channels"]
PROT = GRID["protocol"]
UNMY = GRID["unmyelinated_G6"]
DIAMETERS = tuple(float(x) for x in TABLE["fiber_d_um"])
_HS = GRID["howells_scenarios"]
SCENARIOS = {
    "normal": dict(na=1.0, ks=1.0, leak=1.0, bb=1.0, equal=1.0),
    "moderate": dict(_HS["moderate"], equal=1.0),
    "severe": dict(_HS["severe"], equal=1.0),
    "equal_moderate": dict(na=1.0, ks=1.0, leak=1.0, bb=1.0, equal=_HS["equal_moderate"]["all_node_channels"]),
    "equal_severe": dict(na=1.0, ks=1.0, leak=1.0, bb=1.0, equal=_HS["equal_severe"]["all_node_channels"]),
}
V_INIT = float(GLOB["v_init_mV"])
N_NODES = int(GLOB["axon_nodes"])

_H = None


def nrn():
    """Загрузка NEURON и механизма mrgnode (один раз на процесс)."""
    global _H
    if _H is None:
        from neuron import h
        h.load_file("stdrun.hoc")
        if not hasattr(h, "mrgnode"):
            h.nrn_load_dll(str(MRG_DLL))
        _H = h
    return _H


# ---------------------------------------------------------------- проверка входов и геометрия
def _real(x):
    return isinstance(x, numbers.Real) and not isinstance(x, (bool, np.bool_))


def _table_index(D):
    idx = [k for k, x in enumerate(DIAMETERS) if abs(D - x) < 1e-9] if _real(D) else []
    if not idx:
        raise ValueError(f"диаметр волокна {D} мкм вне таблицы MRG {DIAMETERS}")
    return idx[0]


def check_inputs(D, celsius, scenario, nseg, mult=None):
    """Проверка входов волокна; возвращает словарь множителей (ключи MULT_KEYS). Все отказы -- ValueError.
    Словарь содержит не только каналы узла: bb -- параузловой путь, leak действует и на межузловую аксолемму.
    При заданном mult метка scenario остаётся прежней и на расчёт не влияет."""
    _table_index(D)
    if not (_real(celsius) and 30.0 <= celsius <= 40.0):
        raise ValueError(f"температура {celsius}: нужно число от 30 до 40 C")
    if not (isinstance(scenario, str) and scenario in SCENARIOS):
        raise ValueError(f"неизвестный сценарий {scenario}")
    if not (isinstance(nseg, numbers.Integral) and not isinstance(nseg, (bool, np.bool_)) and nseg >= 1 and nseg % 2 == 1):
        raise ValueError(f"nseg {nseg}: нужно нечётное целое >= 1")
    if mult is None:
        m = dict(SCENARIOS[scenario])
    else:
        if not isinstance(mult, dict) or set(mult) != set(MULT_KEYS):
            raise ValueError(f"mult: нужен словарь ровно с ключами {MULT_KEYS}")
        m = dict(mult)
    for k, v in m.items():
        if not (_real(v) and math.isfinite(v) and MULT_BOUNDS[0] <= v <= MULT_BOUNDS[1]):
            raise ValueError(f"множитель {k} = {v}: нужно конечное число в пределах {MULT_BOUNDS}")
    return m


def geometry(D):
    """Геометрия волокна по таблице MRG. Rpn0, Rpn1, Rpn2, Rpx -- продольное сопротивление периаксонального
    пространства, МОм/см (единицы xraxial NEURON)."""
    i = _table_index(D)
    g = {k: float(TABLE[k][i]) for k in ("g", "axon_d_um", "node_d_um", "para_d1_um", "para_d2_um", "deltax_um",
                                         "paralength2_um", "lamellae")}
    rhoa = GLOB["rhoa_ohm_um"]

    def rp(d, space):
        return (rhoa * 0.01) / (math.pi * (((d / 2) + space) ** 2 - (d / 2) ** 2))

    g.update(fiber_d_um=float(D), node_length_um=GLOB["node_length_um"], paralength1_um=GLOB["paralength1_um"],
             Rpn0=rp(g["node_d_um"], GLOB["space_p1_um"]), Rpn1=rp(g["para_d1_um"], GLOB["space_p1_um"]),
             Rpn2=rp(g["para_d2_um"], GLOB["space_p2_um"]), Rpx=rp(g["axon_d_um"], GLOB["space_i_um"]))
    g["interlength_um"] = (g["deltax_um"] - g["node_length_um"] - 2 * g["paralength1_um"] - 2 * g["paralength2_um"]) / 6
    return g


# ---------------------------------------------------------------- волокно MRG
class Fiber:
    """21 узел, по 2 MYSA, 2 FLUT, 6 STIN на промежуток -- как в MRGaxon.hoc."""

    def __init__(self, D, celsius=37.0, scenario="normal", nseg=1, mult=None):
        h = nrn()
        self.mult = check_inputs(D, celsius, scenario, nseg, mult)
        self.D, self.celsius, self.scenario, self.nseg = float(D), float(celsius), scenario, nseg
        self.g = g = geometry(D)
        m = self.mult
        rhoa = GLOB["rhoa_ohm_um"]
        mycm, mygm, nl = GLOB["mycm_uF_cm2_per_lamella"], GLOB["mygm_S_cm2_per_lamella"], g["lamellae"]
        fd = g["fiber_d_um"]
        self.node = [h.Section(name=f"node_{i}") for i in range(N_NODES)]
        self.mysa = [h.Section(name=f"mysa_{i}") for i in range(2 * (N_NODES - 1))]
        self.flut = [h.Section(name=f"flut_{i}") for i in range(2 * (N_NODES - 1))]
        self.stin = [h.Section(name=f"stin_{i}") for i in range(6 * (N_NODES - 1))]
        for s in self.node:
            s.nseg, s.diam, s.L, s.Ra, s.cm = nseg, g["node_d_um"], g["node_length_um"], rhoa / 10000, GLOB["node_cm_uF_cm2"]
            s.insert("mrgnode")
            s.insert("extracellular")
            for seg in s:
                k = seg.mrgnode
                k.gnabar = NODE["gnabar_S_cm2"] * m["na"] * m["equal"]
                k.gnapbar = NODE["gnapbar_S_cm2"] * m["na"] * m["equal"]
                k.gkbar = NODE["gkbar_S_cm2"] * m["ks"] * m["equal"]
                k.gl = NODE["gl_S_cm2"] * m["leak"] * m["equal"]
                k.ena, k.ek, k.el = NODE["ena_mV"], NODE["ek_mV"], NODE["el_mV"]
                seg.xraxial[0], seg.xg[0], seg.xc[0] = g["Rpn0"], 1e10, 0.0

        def passive(s, L, d_inner, gfac, xr):
            s.nseg, s.diam, s.L = nseg, fd, L
            s.Ra = rhoa * (1 / (d_inner / fd) ** 2) / 10000
            s.cm = 2 * d_inner / fd
            s.insert("pas")
            s.insert("extracellular")
            for seg in s:
                seg.pas.g = gfac * d_inner / fd * m["leak"]
                seg.pas.e = GLOB["pas_e_mV"]
                seg.xraxial[0], seg.xg[0], seg.xc[0] = xr, mygm / (nl * 2), mycm / (nl * 2)

        for s in self.mysa:
            passive(s, g["paralength1_um"], g["para_d1_um"], 0.001, g["Rpn1"] / m["bb"])
        for s in self.flut:
            passive(s, g["paralength2_um"], g["para_d2_um"], 0.0001, g["Rpn2"] / m["bb"])
        for s in self.stin:
            passive(s, g["interlength_um"], g["axon_d_um"], 0.0001, g["Rpx"])
        for i in range(N_NODES - 1):
            chain = ([self.node[i], self.mysa[2 * i], self.flut[2 * i]] + self.stin[6 * i:6 * i + 6]
                     + [self.flut[2 * i + 1], self.mysa[2 * i + 1], self.node[i + 1]])
            for a, b in zip(chain[:-1], chain[1:]):
                b.connect(a(1), 0)
        self.sections = self.node + self.mysa + self.flut + self.stin
        self.node_area_um2 = [sum(seg.area() for seg in s) for s in self.node]
        # Два постоянных электрода в узле 1: число точечных процессов не меняется между сохранением и восстановлением
        # состояния (SaveState), поэтому новые IClamp в прогонах не создаются.
        self.stims = [h.IClamp(self.node[PROT["stim_node"]](0.5)) for _ in range(2)]
        self._set_pulses([])
        self.ss, self.ss_dt = None, None
        self.q10_repairs = 0

    def _sync_q10(self):
        """Q10 механизма считаются в INITIAL и не входят в SaveState. Если после prepare() в процессе был finitialize при
        другой температуре (другое волокно, чужой код), восстановленное состояние получило бы чужие Q10. Сверка с
        температурой волокна и исправление расходящихся значений; при совпадении ничего не меняется."""
        c = self.celsius
        exp = (2.2 ** ((c - 20) / 10), 2.9 ** ((c - 20) / 10), 3.0 ** ((c - 36) / 10))
        fixed = 0
        for s in self.node:
            for seg in s:
                k = seg.mrgnode
                if any(abs(a - b) > 1e-12 * b for a, b in zip((k.q10_1, k.q10_2, k.q10_3), exp)):
                    k.q10_1, k.q10_2, k.q10_3 = exp
                    fixed += 1
        self.q10_repairs += fixed
        return fixed

    def _set_pulses(self, pulses):
        if len(pulses) > len(self.stims):
            raise ValueError("не больше двух импульсов")
        for st in self.stims:
            st.delay, st.dur, st.amp = 1e9, 0.0, 0.0
        for st, (t0, dur, amp) in zip(self.stims, pulses):
            st.delay, st.dur, st.amp = t0, dur, amp

    def prepare(self, dt=0.005):
        """Предстимульный период один раз: finitialize(-80), фиксированный шаг до PROT['pre_ms'], SaveState."""
        h = nrn()
        h.celsius = self.celsius
        cv = h.CVode()
        cv.active(0)
        cv.use_fast_imem(0)
        h.dt = dt
        self._set_pulses([])
        # Векторы записи для прогонов с восстановленным состоянием создаются ДО finitialize: записи, созданные после,
        # после restore() + frecord_init() не пишутся (проверено 2026-12-02).
        self._fast_t = h.Vector().record(h._ref_t)
        self._fast_v = {15: h.Vector().record(self.node[15](0.5)._ref_v)}
        h.finitialize(V_INIT)
        while h.t < PROT["pre_ms"] - 1e-9:
            h.fadvance()
        self.ss = h.SaveState()
        self.ss.save()
        self.ss_dt = dt
        self.ss_t = float(h.t)

    def describe(self):
        g = self.g
        span = g["node_length_um"] + 2 * g["paralength1_um"] + 2 * g["paralength2_um"] + 6 * g["interlength_um"]
        return dict(D=self.D, celsius=self.celsius, scenario=self.scenario, mult=self.mult, nseg=self.nseg,
                    deltax_um=g["deltax_um"], span_um=span, interlength_um=g["interlength_um"],
                    node_area_um2=self.node_area_um2[0], n_sections=len(self.sections),
                    n_segments=sum(s.nseg for s in self.sections))

    def x_node_um(self, i):
        return i * self.g["deltax_um"]

    # ------------------------------------------------------------ один прогон
    def simulate(self, pulses, tstop, dt=0.005, cvode=False, atol=1e-8, full=False, rec_nodes=(15,), from_pre=False):
        """pulses: [(начало мс, длительность мс, амплитуда нА)] в узле 1. full=True -- все узлы, токи Na, i_membrane.
        from_pre=True: начать с сохранённого состояния конца предстимульного периода (только фиксированный шаг,
        тот же dt, без full); импульсы не раньше конца предстимульного периода."""
        h = nrn()
        h.celsius = self.celsius
        if from_pre:
            if cvode or full or self.ss is None or self.ss_dt != dt:
                raise ValueError("from_pre: нужен prepare(dt) с тем же шагом, без CVode и без full")
            if any(t0 < self.ss_t - 1e-9 for t0, _, _ in pulses):
                raise ValueError("импульс раньше конца предстимульного периода")
        cv = h.CVode()
        cv.active(1 if cvode else 0)
        if cvode:
            cv.atol(atol)
        cv.use_fast_imem(1 if full else 0)
        h.dt = dt
        self._set_pulses(pulses)
        stims = self.stims[:len(pulses)]
        if from_pre:
            if set(rec_nodes) - set(self._fast_v):
                raise ValueError("from_pre записывает только узел 15")
            self.ss.restore()
            self._sync_q10()
            h.frecord_init()
            while h.t < tstop - 1e-9:
                h.fadvance()
            out = dict(t=np.array(self._fast_t), v={i: np.array(self._fast_v[i]) for i in rec_nodes})
            cv.use_fast_imem(0)
            return out
        tv = h.Vector().record(h._ref_t)
        nodes = range(N_NODES) if full else rec_nodes
        vv = {i: h.Vector().record(self.node[i](0.5)._ref_v) for i in nodes}
        na = {}
        im, istim = [], []
        if full:
            lo, hi = PROT["na_nodes"]
            for i in range(lo, hi + 1):
                for j, seg in enumerate(self.node[i]):
                    na[(i, j)] = (h.Vector().record(seg._ref_ina_mrgnode), h.Vector().record(seg._ref_inap_mrgnode), seg.area())
            for s in self.sections:
                for seg in s:
                    im.append(h.Vector().record(seg._ref_i_membrane_))
            istim = [h.Vector().record(st._ref_i) for st in stims]
        if cvode:
            h.finitialize(V_INIT)
            h.continuerun(tstop)
        else:
            h.finitialize(V_INIT)
            while h.t < tstop - 1e-9:
                h.fadvance()
        out = dict(t=np.array(tv), v={i: np.array(x) for i, x in vv.items()})
        if full:
            out["na"] = {k: (np.array(a) + np.array(b)) * ar * 1e-2 for k, (a, b, ar) in na.items()}   # нА
            out["imem_sum"] = np.sum([np.array(x) for x in im], axis=0)                                # нА
            out["istim"] = np.sum([np.array(x) for x in istim], axis=0) if istim else np.zeros_like(out["t"])
        cv.use_fast_imem(0)
        cv.active(0)
        return out


# ---------------------------------------------------------------- события и пороги
def crossings(t, v, level=0.0):
    idx = np.nonzero((v[:-1] < level) & (v[1:] >= level))[0]
    return [float(t[i] + (level - v[i]) * (t[i + 1] - t[i]) / (v[i + 1] - v[i])) for i in idx]


def bisect_threshold(ok, start, rel_tol, cap):
    """Наименьшая амплитуда, при которой ok(amp) истинно; None, если нет до cap. Верно при монотонном ответе: поиск
    идёт вверх от start удвоением, окно ответа ниже start он не видит (случай интервала 2,0 мс в B3d)."""
    hi = start
    while not ok(hi):
        hi *= 2.0
        if hi > cap:
            return None
    lo = 0.0
    while (hi - lo) > rel_tol * hi:
        mid = 0.5 * (lo + hi)
        if ok(mid):
            hi = mid
        else:
            lo = mid
    return hi


def threshold(fib, dur, dt=0.005, cvode=False, rel_tol=None, conditioning=None, test_at=None, cap=1e3, start=0.5,
              atol=1e-8):
    pre = PROT["pre_ms"]
    t_test = pre if test_at is None else test_at
    tstop = t_test + dur + 5.0
    rel_tol = PROT["threshold_rel_tol"] if rel_tol is None else rel_tol

    fast = not cvode
    if fast and (fib.ss is None or fib.ss_dt != dt):
        fib.prepare(dt)

    def ok(amp):
        pulses = ([conditioning] if conditioning else []) + [(t_test, dur, amp)]
        r = fib.simulate(pulses, tstop, dt=dt, cvode=cvode, atol=atol, from_pre=fast)
        return any(x > t_test for x in crossings(r["t"], r["v"][15]))
    return bisect_threshold(ok, start, rel_tol, cap)


# ---------------------------------------------------------------- протокол I
def protocol_I(fib, dt=0.005, cvode=False, atol=1e-8):
    pre = PROT["pre_ms"]
    thr = threshold(fib, PROT["stim_ms"], dt=dt, cvode=cvode, atol=atol)
    if thr is None:
        return dict(conducted=False, threshold_nA=None)
    amp = PROT["stim_factor"] * thr
    r = fib.simulate([(pre, PROT["stim_ms"], amp)], pre + PROT["na_window_ms"], dt=dt, cvode=cvode, atol=atol, full=True)
    t = r["t"]
    a, b = PROT["velocity_nodes"]
    # времена берутся в тех же узлах, что и расстояние (раньше узлы 5 и 15 были записаны числами; при [5, 15] то же)
    c5 = [x for x in crossings(t, r["v"][a]) if x > pre]
    c15 = [x for x in crossings(t, r["v"][b]) if x > pre]
    cv_m_s = (fib.x_node_um(b) - fib.x_node_um(a)) / (c15[0] - c5[0]) / 1000.0 if (c5 and c15) else None
    v10 = r["v"][10]
    pre_mask = t < pre
    rest10 = float(v10[pre_mask][-1])
    peak = float(v10.max())
    amp_mV = peak - rest10
    half = rest10 + amp_mV / 2
    up = crossings(t, v10, half)
    dn = crossings(t, -v10, -half)
    hw = (dn[0] - up[0]) if (up and dn and dn[0] > up[0]) else None
    dvdt = float(np.max(np.diff(v10) / np.diff(t)))
    i5 = np.searchsorted(t, pre - 5.0)
    drift = float((v10[pre_mask][-1] - v10[i5]) / 5.0)
    win = (t >= pre) & (t <= pre + PROT["na_window_ms"])
    base_mask = (t >= pre - 1.0) & (t < pre)
    q_tot = 0.0
    q_rest_rate = 0.0
    for (_, _), ina in r["na"].items():
        q_tot += -float(np.trapezoid(ina[win], t[win]))                  # пКл, вход положителен
        q_rest_rate += -float(np.mean(ina[base_mask]))                    # нА в покое
    q_spike = q_tot - q_rest_rate * PROT["na_window_ms"]
    lo, hi = PROT["na_nodes"]
    n_nodes = hi - lo + 1
    seg_mm = n_nodes * fib.g["deltax_um"] / 1000.0
    na_ions_mm = q_spike * 1e-12 / E_CHARGE / seg_mm
    na_rest_ions_mm_s = q_rest_rate * 1e-9 / E_CHARGE / seg_mm
    c_node_pF = fib.node_area_um2[0] * GLOB["node_cm_uF_cm2"] * 1e-2
    q_cap_node = c_node_pF * amp_mV * 1e-3                                # пКл
    resid = r["imem_sum"] - r["istim"]
    bal = float(np.max(np.abs(resid)) / max(np.max(np.abs(r["istim"])), 1e-30))
    bal_alt = float(np.max(np.abs(r["imem_sum"])) / max(np.max(np.abs(r["istim"])), 1e-30))
    return dict(conducted=bool(c15), threshold_nA=thr, stim_nA=amp, velocity_m_s=cv_m_s,
                t5_ms=c5[0] if c5 else None, t15_ms=c15[0] if c15 else None,
                rest_node10_mV=rest10, drift_node10_mV_ms=drift, peak_node10_mV=peak, amp_node10_mV=amp_mV,
                halfwidth_node10_ms=hw, dvdt_max_node10_mV_ms=dvdt,
                na_charge_spike_pC=q_spike, na_charge_spike_per_node_pC=q_spike / n_nodes,
                na_ions_per_spike_per_mm=na_ions_mm, atp_per_spike_per_mm=na_ions_mm / NA_PER_ATP,
                na_rest_ions_per_s_per_mm=na_rest_ions_mm_s, atp_rest_per_s_per_mm=na_rest_ions_mm_s / NA_PER_ATP,
                na_over_cap_node=(q_spike / n_nodes) / q_cap_node if q_cap_node > 0 else None,
                charge_balance_rel=bal, imem_sum_over_stim=bal_alt, segment_mm=seg_mm, n_steps=int(len(t)))


# ---------------------------------------------------------------- протокол R
def r1(fib, thr01, dt=0.005, cvode=False):
    pre = PROT["pre_ms"]
    amp = PROT["stim_factor"] * thr01
    dur = PROT["stim_ms"]

    fast = not cvode
    if fast and (fib.ss is None or fib.ss_dt != dt):
        fib.prepare(dt)

    def ok(delta):
        r = fib.simulate([(pre, dur, amp), (pre + delta, dur, amp)], pre + delta + 5.0, dt=dt, cvode=cvode, from_pre=fast)
        return len([x for x in crossings(r["t"], r["v"][15]) if x > pre]) >= 2
    lo, hi = 0.1, 5.0
    while not ok(hi):
        hi *= 2
        if hi > 80:
            return dict(r1_ms=None, lo=lo, hi=hi)
    if ok(lo):
        return dict(r1_ms=lo, lo=None, hi=lo, note="второй импульс проходит уже при 0,1 мс")
    while hi - lo > PROT["r1_tol_ms"]:
        mid = 0.5 * (lo + hi)
        if ok(mid):
            hi = mid
        else:
            lo = mid
    return dict(r1_ms=hi, lo=lo, hi=hi)


def r2(fib, thr01, dt=0.005):
    pre = PROT["pre_ms"]
    test_ms = PROT["r2_test_ms"]
    thr_test0 = threshold(fib, test_ms, dt=dt, rel_tol=PROT["r2_rel_tol"])
    cond = (pre, PROT["stim_ms"], PROT["stim_factor"] * thr01)
    pts = []
    for d in PROT["r2_intervals_ms"]:
        thr = threshold(fib, test_ms, dt=dt, rel_tol=PROT["r2_rel_tol"], conditioning=cond, test_at=pre + d,
                        cap=50 * thr_test0, start=thr_test0)
        pts.append(dict(interval_ms=float(d), threshold_nA=thr,
                        change_pct=None if thr is None else (thr / thr_test0 - 1.0) * 100.0))
    rrp = None
    for p, q in zip(pts[:-1], pts[1:]):
        a, b = p["change_pct"], q["change_pct"]
        if a is None or b is None:
            continue
        if a > 0 >= b:
            rrp = p["interval_ms"] + (q["interval_ms"] - p["interval_ms"]) * a / (a - b)
            break
    sup = [p["change_pct"] for p in pts if 5.0 <= p["interval_ms"] <= 15.0 and p["change_pct"] is not None]
    sub = [p["change_pct"] for p in pts if 20.0 <= p["interval_ms"] <= 100.0 and p["change_pct"] is not None]
    # [claude] 2026-12-11, дополнительные величины (прежние ключи и правило окна 5-15 мс не менялись):
    # экстремум по всем точкам с ответом -- при 37 C минимум цикла лежит раньше 5 мс, и окно его не видит;
    # границы RRP -- когда переход лежит между точкой без ответа и точкой с отрицательным изменением, rrp_ms = None.
    resp = [p for p in pts if p["change_pct"] is not None]
    ext = min(resp, key=lambda p: p["change_pct"]) if resp else None
    first = resp[0] if resp else None
    i_first = pts.index(first) if first is not None else None
    if rrp is not None:
        bounds = None
    elif first is not None and first["change_pct"] <= 0:
        bounds = [pts[i_first - 1]["interval_ms"] if i_first > 0 else None, first["interval_ms"]]
    else:
        bounds = None
    return dict(threshold_test0_nA=thr_test0, points=pts, rrp_ms=rrp,
                superexcitability_pct=min(sup) if sup else None, subexcitability_pct=max(sub) if sub else None,
                superexcitability_extremum_pct=ext["change_pct"] if ext else None,
                superexcitability_extremum_interval_ms=ext["interval_ms"] if ext else None,
                rrp_bounds_ms=bounds, control_threshold_at_ms=pre)


# ---------------------------------------------------------------- Python-копия скоростей (проверка Q1)
def py_rates(v, celsius):
    """Установившиеся значения ворот (безразмерные) и постоянные времени (мс) узла MRG при напряжении v (мВ).
    Вне RATES_V_RANGE, при NaN и inf -- ValueError (формулы там переполняются или дают деление на ноль)."""
    if not (_real(v) and _real(celsius) and math.isfinite(v) and math.isfinite(celsius)
            and RATES_V_RANGE[0] <= v <= RATES_V_RANGE[1]):
        raise ValueError(f"py_rates: напряжение {v} мВ вне {RATES_V_RANGE} или температура {celsius} не число")
    q1, q2, q3 = 2.2 ** ((celsius - 20) / 10), 2.9 ** ((celsius - 20) / 10), 3.0 ** ((celsius - 36) / 10)

    def ex(x):
        return 0.0 if x < -100 else math.exp(x)

    def up(x, A, B, C):
        return A * C if abs((x + B) / C) < 1e-6 else A * (x + B) / (1 - ex(-(x + B) / C))

    def down(x, A, B, C):
        return A * C if abs((x + B) / C) < 1e-6 else A * (-(x + B)) / (1 - ex((x + B) / C))
    out = {}
    a, b = q1 * up(v, 0.01, 27, 10.2), q1 * down(v, 0.00025, 34, 10)
    out["mp_inf"], out["tau_mp"] = a / (a + b), 1 / (a + b)
    a, b = q1 * up(v, 1.86, 21.4, 10.3), q1 * down(v, 0.086, 25.7, 9.16)
    out["m_inf"], out["tau_m"] = a / (a + b), 1 / (a + b)
    a, b = q2 * down(v, 0.062, 114.0, 11.0), q2 * 2.3 / (1 + ex(-(v + 31.8) / 13.4))
    out["h_inf"], out["tau_h"] = a / (a + b), 1 / (a + b)
    v2 = v + 80.0
    a, b = q3 * 0.3 / (ex((v2 - 27) / -5) + 1), q3 * 0.03 / (ex((v2 + 10) / -1) + 1)
    out["s_inf"], out["tau_s"] = a / (a + b), 1 / (a + b)
    return out


# ---------------------------------------------------------------- немиелинизированный аксон G6 (блок U)
def unmyelinated(profile_name, dt=0.005, dx_um=10.0, window_ms=None):
    """Немиелинизированный аксон G6. [claude] 2026-12-11: окно по умолчанию -- UFIX["window_ms"] (150 мс) вместо 30 мс:
    при 30 мс импульс профилей Selvaraj (0,065-0,066 м/с) не успевал дойти до точки 2000 мкм, «порог» был амплитудой,
    заставляющей успеть, а интеграл Na обрывался. Величины на мм делятся на фактическую длину записанных сегментов,
    скорость -- на фактическое расстояние между центрами сегментов; значения прежнего соглашения (номинальные 1 мм и
    1000 мкм) выводятся с суффиксом _nominal. window_ms = 30 воспроизводит прежний расчёт в ключах _nominal.
    Вторая правка 2026-12-12: центры сегментов записи считаются по номеру сегмента (в первой правке расстояние осталось
    номинальным); добавлены максимум накопления Na сверх покоя и его срок, темп Na в хвосте окна относительно покоя и
    отклонение потенциала в конце окна."""
    # [codex] 2026-12-12, часть 2/3. Проверка до загрузки NEURON.
    for label, value in (("dt", dt), ("dx_um", dx_um)):
        if not (_real(value) and math.isfinite(value) and value > 0):
            raise ValueError(f"{label} must be positive and finite")
    win = UFIX["window_ms"] if window_ms is None else window_ms
    tail = float(UFIX["tail_ms"])
    if not (_real(win) and math.isfinite(win) and win > tail):
        raise ValueError(f"window_ms must be finite and greater than {tail} ms")
    L, d = UNMY["length_um"], UNMY["diameter_um"]
    x1, x2 = UNMY["segment_um"]
    if not 0 < x1 < x2 < L:
        raise ValueError("Block U electrodes must be inside the axon")
    ratio = L / dx_um
    if not math.isfinite(ratio):
        raise ValueError("Non-finite segment count")
    n = int(round(ratio))
    nseg = n if n % 2 else n + 1
    p1, p2 = x1 / L, x2 / L
    first, last = (min(int(p * nseg), nseg - 1) for p in (p1, p2))

    def centre_um(index):
        return (index + 0.5) / nseg * L

    xa_um, xb_um = centre_um(first), centre_um(last)
    if first == last or not any(x1 <= centre_um(i) <= x2 for i in (first, first + 1)):
        raise ValueError("Grid must resolve both electrodes and sample the Na integration interval")

    h = nrn()
    v1 = PROJECT / "data/2026-11-27-branched-morphology-N0321"
    if str(v1) not in sys.path:
        sys.path.insert(0, str(v1))
    import active_tree as at
    prof = at.profile(profile_name)
    sec = h.Section(name="axon_unmyelinated")
    sec.L, sec.diam, sec.Ra = L, d, UNMY["Ra_ohm_cm"]
    sec.nseg = nseg
    at.insert_channels(sec, prof)
    pre = 200.0
    lev = at.crossing_level(prof)
    x0 = 0.5 / nseg

    def run(amp, full=False, tstop=None):
        cv = h.CVode()
        cv.active(0)
        h.dt = dt
        st = h.IClamp(sec(x0))
        st.delay, st.dur, st.amp = pre, UNMY["stim_ms"], amp
        tv = h.Vector().record(h._ref_t)
        va = h.Vector().record(sec(p1)._ref_v)
        vb = h.Vector().record(sec(p2)._ref_v)
        na = []
        if full:
            for seg in sec:
                if x1 <= seg.x * L <= x2:
                    na.append((h.Vector().record(seg.ipscmulti._ref_ina0), seg.area()))
        h.finitialize(prof["init_mV"])
        while h.t < (tstop or pre + win) - 1e-9:
            h.fadvance()
        r = dict(t=np.array(tv), va=np.array(va), vb=np.array(vb),
                 na=[np.array(x) * ar * 1e-2 for x, ar in na], seg_um=sum(1 for _ in na) * L / sec.nseg)
        return r

    def ok(amp):
        r = run(amp)
        return any(x > pre for x in crossings(r["t"], r["vb"], lev))
    thr = bisect_threshold(ok, 0.005, PROT["threshold_rel_tol"], 50.0)
    if thr is None:
        return dict(profile=profile_name, conducted=False, threshold_nA=None)
    amp = UNMY["stim_factor"] * thr
    r = run(amp, full=True)
    t = r["t"]
    ca = [x for x in crossings(t, r["va"], lev) if x > pre]
    cb = [x for x in crossings(t, r["vb"], lev) if x > pre]
    forward = bool(ca and cb and cb[0] > ca[0])
    cv_m_s = (x2 - x1) / (cb[0] - ca[0]) / 1000.0 if forward else None
    w = (t >= pre) & (t <= pre + win)
    wt = (t >= pre + win - tail) & (t <= pre + win)
    base = (t >= pre - 1.0) & (t < pre)
    if not np.any(base) or np.count_nonzero(wt) < 2:
        raise ValueError("Time grid must sample baseline and tail for Na integration")
    q, rate, q_tail = 0.0, 0.0, 0.0
    for ina in r["na"]:
        q += -float(np.trapezoid(ina[w], t[w]))
        q_tail += -float(np.trapezoid(ina[wt], t[wt]))
        rate += -float(np.mean(ina[base]))
    q_spike = q - rate * win
    tail_fraction = (q_tail - rate * tail) / q_spike if q_spike > 0 else None
    seg_mm_nominal = (x2 - x1) / 1000.0
    seg_mm = r["seg_um"] / 1000.0
    by_window = {}                                      # диагностика без критерия: накопление Na сверх покоя к сроку
    for wm in UFIX["diagnostic_windows_ms"]:
        if wm <= win + 1e-9:
            ww = (t >= pre) & (t <= pre + wm)
            qq = sum(-float(np.trapezoid(ina[ww], t[ww])) for ina in r["na"]) - rate * wm
            by_window[f"{wm:g}"] = qq * 1e-12 / E_CHARGE / seg_mm
    ions_nominal = q_spike * 1e-12 / E_CHARGE / seg_mm_nominal
    ions = q_spike * 1e-12 / E_CHARGE / seg_mm
    cv_true = (xb_um - xa_um) / (cb[0] - ca[0]) / 1000.0 if forward else None
    # Диагностика без критерия (записана 2026-12-12 после первого исправленного расчёта, до второго): после импульса вход
    # Na держится ниже покоя, и накопленная сверх покоя величина убывает с окном. Максимум накопления -- диагностический пик интеграла
    # входа Na сверх покоя. Основное окно задано в UFIX.
    tot = np.zeros_like(t)
    for ina in r["na"]:
        tot += -ina
    ws = t >= pre
    ts, ys = t[ws], tot[ws] - rate
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (ys[1:] + ys[:-1]) * np.diff(ts))))
    kmax = int(np.argmax(cum))
    na_peak = float(cum[kmax]) * 1e-12 / E_CHARGE / seg_mm
    v_rest_b = float(r["vb"][t < pre][-1])
    return dict(profile=profile_name, conducted=bool(cb), threshold_nA=thr, stim_nA=amp, velocity_m_s=cv_true,
                velocity_nominal_m_s=cv_m_s, velocity_status="forward" if forward else "no_positive_transit_time",
                rest_mV=float(r["va"][t < pre][-1]), peak_mV=float(r["vb"].max()),
                crossing_level_mV=lev, na_ions_per_spike_per_mm=ions, atp_per_spike_per_mm=ions / NA_PER_ATP,
                na_rest_ions_per_s_per_mm=rate * 1e-9 / E_CHARGE / seg_mm,
                na_ions_per_spike_per_mm_nominal=ions_nominal, atp_per_spike_per_mm_nominal=ions_nominal / NA_PER_ATP,
                na_rest_ions_per_s_per_mm_nominal=rate * 1e-9 / E_CHARGE / seg_mm_nominal,
                nseg=sec.nseg, n_na_segments=len(r["na"]), segment_um=r["seg_um"], record_x_um=[xa_um, xb_um],
                window_ms=win, tail_ms=tail, na_tail_fraction=tail_fraction, na_ions_per_mm_by_window_ms=by_window,
                na_peak_ions_per_mm=na_peak, atp_peak_per_mm=na_peak / NA_PER_ATP, na_peak_time_ms=float(ts[kmax] - pre),
                na_tail_rate_rel=float(np.mean(tot[wt]) / rate) if rate > 0 else None,
                v_tail_minus_rest_mV=float(r["vb"][-1] - v_rest_b),
                window_ok=bool(tail_fraction is not None and abs(tail_fraction) <= float(UFIX["tail_fraction_max"])),
                t_a_ms=(ca[0] - pre) if ca else None, t_b_ms=(cb[0] - pre) if cb else None)
