"""[claude] 2026-11-30. N03.2.2, шаг A2: начальный сегмент аксона (AIS) поверх дерева отсеков N03.2.1.

Правила записаны здесь до расчётов.

Геометрия. От поверхности сомы вдоль -z идут три участка подряд:
  prox -- проксимальный участок длиной start_um и диаметром d_ais (Na и адаптационный K как у сомы; для Kv7 вес prox
          задаёт размещение: при soma10 он 1, при soma_only -- 0);
  ais  -- AIS длиной ais_um и диаметром d_ais;
  axon -- дистальный немиелинизированный аксон длиной L_axon и диаметром d_axon (как в G6 N03.2.1).
prox и ais разбиты на подсекции не длиннее dx_max, чтобы сетка в AIS не зависела от правила d_lambda. По умолчанию dx_max = 0,25 мкм:
при первой записи было 2 мкм; значение изменено 2026-11-30 после лестницы сгущения (run_a2_ladder.py), где шаг 2 мкм давал
сдвиг времён событий до 0,28 мс в длинной серии, а сходимость была второго порядка.
Цилиндры без конусов; миелина, параузлов и узлов нет (шаг A5).

Распределение каналов (механизм ipscmulti, новых токов нет).
  Na: плотность области = g_профиля * r_области * A_клетки / sum(r_i * A_i); r = 1 для сомы, дендритов и prox,
      r = na_ratio для AIS, r = axon_ratio для дистального аксона. Полное число каналов клетки сохраняется точно.
      Это то же правило, что sodium_norm в electrical_spatial.py полного нейрона.
  Сдвиг активации Na в AIS: vm_AIS = vm + shift(x); shift_profile "uniform" -- shift по всему AIS, "graded" -- shift * x,
      x от 0 в начале AIS до 1 в конце. shift_h "both" -- тот же сдвиг у полуинактивации vh, "act_only" -- vh без сдвига.
  Адаптационный K (ga): ka_fraction None -- равномерная плотность (контроль); число f -- доля f полного бюджета ga размещена
      в AIS, остальное равномерно по остальной мембране. ka_loss -- доля удалённого ga в AIS (бюджет намеренно не сохраняется).
  Однородный контроль той же геометрии: na_ratio = axon_ratio = 1, shift = 0, ka_fraction = None, ka_loss = 0.

M-ток Kv7 (добавлено 2026-12-01, шаг A4; правила записаны в плане пункта до расчёта). Механизм kv7ais.mod, по умолчанию
выключен (kv7_mode None), и тогда расчёт в точности прежний. Ворота как у модели KCNQ проекта: minf = 1/(1+exp(-(V-V½)/k)),
одна постоянная времени tau. Плотность d0 = kv7_g_nS / площадь профиля; веса по областям KV7_PLACEMENTS при сохранении
бюджета d0 * (полная площадь). Ток s * g * m * (V - E_K): режим "add" -- s = 1 - kv7_loss (явный Kv7 добавлен к профилю),
"diff" -- s = -kv7_loss (профиль уже содержит неявный KCNQ, добавляется только потеря).

Наблюдаемые. События -- пересечения уровня профиля снизу вверх по исходным точкам решателя (как в N03.2.1): сома, начало,
середина и конец AIS, 10 %, 50 % и конец дистального аксона. Место запуска импульса -- точка с самым ранним пересечением.

Решатели. NEURON (CVODE, atol 1e-6, rtol 0) и независимый решатель SciPy BDF с теми же уравнениями и плотностями по узлам.

[claude] 2026-12-11, правки после независимой проверки (арифметика допустимых входов не менялась, прежняя версия --
SHA-256 452e37c07348...): проверка входов принимает числа numpy и отклоняет переполнение; численные ограждения GUARDS;
функции множителей проверяют площади и отношения (их вызывает axon_readout.py напрямую); uniform_control приводит
размещение Kv7 к равномерному; simulate_neuron удаляет секции и при ошибке; summarize отдаёт вторую по времени точку и
отставание. Точки записи ais_start и ais_end -- центры крайних подсекций AIS (0,125 мкм от краёв при dx_max 0,25 мкм),
axon_end -- центр последнего сегмента аксона. При импорте модуль ставит три папки N03.2.1 в начало sys.path процесса.
"""
from __future__ import annotations

import copy
import math
import numbers
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "2026-11-27-branched-morphology-N0321"
V2 = HERE.parent / "2026-11-28-branched-morphology-N0321-v2"
V3 = HERE.parent / "2026-11-28-branched-morphology-N0321-v3"
for _p in (V3, V2, V1):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

REGIONS = ("soma", "dend", "prox", "ais", "axon")
SHIFT_PROFILES = ("uniform", "graded")
SHIFT_H = ("both", "act_only")
DEFAULT_SPEC = dict(start_um=7.0, ais_um=28.0, d_ais=0.6, d_axon=0.31, L_axon=1000.0, na_ratio=1.0, axon_ratio=1.0,
                    vm_shift=0.0, shift_profile="uniform", shift_h="both", ka_fraction=None, ka_loss=0.0, dx_max=0.25,
                    kv7_mode=None, kv7_g_nS=0.0, kv7_place="uniform", kv7_loss=0.0, kv7_tau_ms=80.0,
                    kv7_vhalf_mV=-27.3966, kv7_slope_mV=11.7788)
KV7_MODES = ("add", "diff")
KV7_PLACEMENTS = dict(
    uniform=dict(soma=1.0, dend=1.0, prox=1.0, ais=1.0, axon=1.0),
    ais10=dict(soma=1.0, dend=1.0, prox=1.0, ais=10.0, axon=1.0),
    ais50=dict(soma=1.0, dend=1.0, prox=1.0, ais=50.0, axon=1.0),
    ais_only=dict(soma=0.0, dend=0.0, prox=0.0, ais=1.0, axon=0.0),
    soma10=dict(soma=10.0, dend=1.0, prox=1.0, ais=1.0, axon=1.0),
    soma_only=dict(soma=1.0, dend=0.0, prox=0.0, ais=0.0, axon=0.0))
KV7_DLL = Path(__file__).with_name('nrnmech.dll')
# [claude] 2026-12-11: численные ограждения входов. Это не биологические диапазоны: они отсекают значения, при которых
# расчёт теряет смысл, переполняется или не помещается в память. Сценарные сетки лежат глубоко внутри.
# Копия -- assumptions.json, ключ a2_numeric_guards.
GUARDS = dict(length_um=(1e-3, 1e5), diameter_um=(1e-3, 100.0), dx_max_um=(1e-3, 1e5), ratio_max=1e6, shift_abs_mV=200.0,
              kv7_g_nS_max=1e6, kv7_tau_ms=(1e-3, 1e7), kv7_slope_mV=(0.1, 100.0), kv7_vhalf_abs_mV=200.0,
              max_subsections=200000)


class AISInputError(ValueError):
    pass


def _num(name, v, lo=None, lo_open=True, hi=None):
    # [claude] 2026-12-11: принимается любое вещественное число, включая числа numpy; bool отклоняется. Целое, не
    # представимое как float, раньше давало OverflowError -- теперь AISInputError.
    if isinstance(v, (bool, np.bool_)) or not isinstance(v, numbers.Real):
        raise AISInputError(f"{name}: нужно конечное число")
    try:
        v = float(v)
    except (OverflowError, ValueError, TypeError):
        raise AISInputError(f"{name}: нужно конечное число") from None
    if not math.isfinite(v):
        raise AISInputError(f"{name}: нужно конечное число")
    if lo is not None and (v <= lo if lo_open else v < lo):
        raise AISInputError(f"{name}: вне допустимой области")
    if hi is not None and v > hi:
        raise AISInputError(f"{name}: вне допустимой области")
    return v


def _guard(name, v, lo, hi):
    if not lo <= v <= hi:
        raise AISInputError(f"{name} = {v}: вне численного ограждения [{lo}, {hi}]")
    return v


def _choice(name, v, allowed):
    if not isinstance(v, str) or v not in allowed:
        raise AISInputError(name)
    return v


def _check_areas(A):
    """Словарь площадей областей: ровно REGIONS, конечные неотрицательные числа, полная площадь > 0.
    Только проверка: арифметика вызывающих функций идёт по исходному словарю (порядок сложения не меняется)."""
    if not isinstance(A, dict) or set(A) != set(REGIONS):
        raise AISInputError(f"площади: нужны ровно области {REGIONS}")
    total = 0.0
    for k in REGIONS:
        total += _num(f"площадь {k}", A[k], lo=0.0, lo_open=False)
    if not (total > 0 and math.isfinite(total)):
        raise AISInputError("площади: нет мембраны или переполнение")


def _finite_mult(name, mult):
    if not all(math.isfinite(v) and v >= 0 for v in mult.values()):
        raise AISInputError(f"{name}: множители не конечны или отрицательны")
    return mult


def make_spec(**kw):
    """Полная проверенная спецификация AIS; неизвестные ключи отклоняются."""
    unknown = set(kw) - set(DEFAULT_SPEC)
    if unknown:
        raise AISInputError(f"неизвестные параметры: {sorted(unknown)}")
    s = dict(DEFAULT_SPEC)
    s.update(kw)
    for k in ("start_um", "ais_um", "d_ais", "d_axon", "L_axon", "dx_max"):
        s[k] = _num(k, s[k], lo=0.0)
    for k in ("start_um", "ais_um", "L_axon"):
        _guard(k, s[k], *GUARDS["length_um"])
    for k in ("d_ais", "d_axon"):
        _guard(k, s[k], *GUARDS["diameter_um"])
    _guard("dx_max", s["dx_max"], *GUARDS["dx_max_um"])
    if (s["start_um"] + s["ais_um"]) / s["dx_max"] > GUARDS["max_subsections"]:
        raise AISInputError("dx_max: слишком много подсекций prox и AIS")
    for k in ("na_ratio", "axon_ratio"):
        s[k] = _num(k, s[k], lo=0.0, lo_open=False, hi=GUARDS["ratio_max"])
    s["vm_shift"] = _guard("vm_shift", _num("vm_shift", s["vm_shift"]), -GUARDS["shift_abs_mV"], GUARDS["shift_abs_mV"])
    s["ka_loss"] = _num("ka_loss", s["ka_loss"], lo=0.0, lo_open=False, hi=1.0)
    if s["ka_fraction"] is not None:
        s["ka_fraction"] = _num("ka_fraction", s["ka_fraction"], lo=0.0, lo_open=False, hi=1.0)
    _choice("shift_profile", s["shift_profile"], SHIFT_PROFILES)
    _choice("shift_h", s["shift_h"], SHIFT_H)
    if s["kv7_mode"] is not None:
        _choice("kv7_mode", s["kv7_mode"], KV7_MODES)
    _choice("kv7_place", s["kv7_place"], KV7_PLACEMENTS)
    if s["kv7_mode"] == "diff" and s["kv7_place"] != "uniform":
        # правка 2026-12-01 до серии A4: однородный подогнанный профиль не может содержать сосредоточенный неявный KCNQ;
        # вычитание даёт отрицательную суммарную проводимость (проверка I2: расхождение на шаре при ais_only)
        raise AISInputError("kv7_mode diff допускается только при kv7_place uniform")
    s["kv7_g_nS"] = _num("kv7_g_nS", s["kv7_g_nS"], lo=0.0, lo_open=False, hi=GUARDS["kv7_g_nS_max"])
    s["kv7_loss"] = _num("kv7_loss", s["kv7_loss"], lo=0.0, lo_open=False, hi=1.0)
    s["kv7_tau_ms"] = _guard("kv7_tau_ms", _num("kv7_tau_ms", s["kv7_tau_ms"], lo=0.0), *GUARDS["kv7_tau_ms"])
    s["kv7_slope_mV"] = _guard("kv7_slope_mV", _num("kv7_slope_mV", s["kv7_slope_mV"], lo=0.0), *GUARDS["kv7_slope_mV"])
    s["kv7_vhalf_mV"] = _guard("kv7_vhalf_mV", _num("kv7_vhalf_mV", s["kv7_vhalf_mV"]),
                               -GUARDS["kv7_vhalf_abs_mV"], GUARDS["kv7_vhalf_abs_mV"])
    return s


def kv7_scale(spec):
    """Множитель тока Kv7: None -- ток выключен; add -- 1 - L; diff -- -L."""
    if spec["kv7_mode"] is None:
        return None
    return 1.0 - spec["kv7_loss"] if spec["kv7_mode"] == "add" else -spec["kv7_loss"]


def kv7_density_S_cm2(spec, prof):
    """Базовая плотность Kv7 (См/см2): g клетки профиля / площадь профиля; 1 нС/мкм2 = 0,1 См/см2."""
    return 0.1 * spec["kv7_g_nS"] / prof["area_um2"]


def kv7_multipliers(A, place):
    """Множители плотности Kv7 по областям: веса размещения при сохранении бюджета d0 * (полная площадь)."""
    _check_areas(A)
    w = KV7_PLACEMENTS[_choice("kv7_place", place, KV7_PLACEMENTS)]
    denom = sum(w[k] * A[k] for k in REGIONS)
    if not denom > 0:
        raise AISInputError("kv7_place: нет мембраны с ненулевым весом")
    scale = sum(A.values()) / denom
    return _finite_mult("kv7_place", {k: scale * w[k] for k in REGIONS})


def uniform_control(spec):
    """Однородная мембрана той же геометрии и того же бюджета каналов.
    [claude] 2026-12-11: размещение Kv7 тоже приводится к равномерному (раньше оставалось заданным; серии A3-A4 функцию
    с Kv7 не вызывали). Режим, проводимость и потеря Kv7 не меняются: это бюджет, а не размещение."""
    c = dict(spec)
    c.update(na_ratio=1.0, axon_ratio=1.0, vm_shift=0.0, ka_fraction=None, ka_loss=0.0, kv7_place="uniform")
    return c


def ball_morphology(area_um2, name="ball"):
    """Изопотенциальная сома заданной площади без дендритов (сфера той же площади)."""
    from morphology_tree import Morphology
    a = _num("area_um2", area_um2, lo=0.0)
    r = math.sqrt(a / (4.0 * math.pi))
    return Morphology(name, a, 4.0 / 3.0 * math.pi * r ** 3, 1, False, [], 0.0, 0.0, 0.0, 0.0)


def add_ais_axon(m, spec):
    """Присоединяет prox, AIS и дистальный аксон к соме. Возвращает (морфология, info).

    info: region (sid -> область), ais_pos (sid -> (x0, x1) положение подсекции в AIS, 0..1), списки секций, длины."""
    from morphology_tree import Section
    s = make_spec(**spec)
    m2 = copy.deepcopy(m)
    region = {sec.sid: "dend" for sec in m2.sections}
    ais_pos = {}
    down = np.array([0.0, 0.0, -1.0])
    state = dict(p=np.array([0.0, 0.0, -math.sqrt(m2.soma_area_um2 / (4.0 * math.pi))]), parent=-1)

    def chain(length, d, label, dx):
        n = max(1, int(math.ceil(length / dx - 1e-9)))
        seg = length / n
        ids = []
        for k in range(n):
            arc = np.linspace(0.0, seg, 3)
            xyz = state["p"][None, :] + arc[:, None] * down[None, :]
            sid = len(m2.sections)
            m2.sections.append(Section(sid, state["parent"], arc, np.full(3, d / 2.0), xyz, 2))
            if state["parent"] >= 0:
                m2.sections[state["parent"]].children.append(sid)
            region[sid] = label
            if label == "ais":
                ais_pos[sid] = (k / n, (k + 1) / n)
            ids.append(sid)
            state["p"] = xyz[-1].copy()
            state["parent"] = sid
        return ids

    prox = chain(s["start_um"], s["d_ais"], "prox", s["dx_max"])
    ais = chain(s["ais_um"], s["d_ais"], "ais", s["dx_max"])
    axon = chain(s["L_axon"], s["d_axon"], "axon", s["L_axon"])
    info = dict(region=region, ais_pos=ais_pos, prox=prox, ais=ais, axon=axon, spec=s,
                analytic_area_um2=dict(prox=math.pi * s["d_ais"] * s["start_um"], ais=math.pi * s["d_ais"] * s["ais_um"],
                                       axon=math.pi * s["d_axon"] * s["L_axon"]))
    return m2, info


def node_regions(comp, info):
    """Область каждого узла сетки и положение x в AIS (NaN вне AIS)."""
    reg = np.array(["soma" if sid < 0 else info["region"][int(sid)] for sid in comp.node_section], dtype=object)
    x = np.full(len(reg), np.nan)
    for i, sid in enumerate(comp.node_section):
        if sid >= 0 and int(sid) in info["ais_pos"]:
            a, b = info["ais_pos"][int(sid)]
            x[i] = a + float(comp.node_x[i]) * (b - a)
    return reg, x


def region_areas(areas, regions):
    """Сумма площадей по областям; areas и regions -- параллельные последовательности."""
    out = {k: 0.0 for k in REGIONS}
    for a, r in zip(areas, regions):
        out[r] += float(a)
    return out


def na_multipliers(A, na_ratio, axon_ratio):
    """Множители плотности Na по областям при сохранении полного числа каналов."""
    _check_areas(A)
    na_ratio = _num("na_ratio", na_ratio, lo=0.0, lo_open=False, hi=GUARDS["ratio_max"])
    axon_ratio = _num("axon_ratio", axon_ratio, lo=0.0, lo_open=False, hi=GUARDS["ratio_max"])
    r = dict(soma=1.0, dend=1.0, prox=1.0, ais=float(na_ratio), axon=float(axon_ratio))
    denom = sum(r[k] * A[k] for k in REGIONS)
    if not denom > 0:
        raise AISInputError("нет мембраны с ненулевой плотностью Na")
    scale = sum(A.values()) / denom
    return _finite_mult("Na", {k: scale * r[k] for k in REGIONS})


def ka_multipliers(A, ka_fraction, ka_loss=0.0):
    """Множители плотности адаптационного K. ka_fraction None -- равномерно; иначе доля бюджета в AIS.
    Сумма долей бюджета равна 1 - f * ka_loss (f -- доля AIS): потеря намеренно не восполняется."""
    _check_areas(A)
    ka_loss = _num("ka_loss", ka_loss, lo=0.0, lo_open=False, hi=1.0)
    if ka_fraction is not None:
        ka_fraction = _num("ka_fraction", ka_fraction, lo=0.0, lo_open=False, hi=1.0)
    if ka_fraction is None:
        mult = {k: 1.0 for k in REGIONS}
    else:
        total = sum(A.values())
        if not A["ais"] > 0 or not total > A["ais"]:
            raise AISInputError("ka_fraction: нужна площадь AIS и мембрана вне AIS")
        other = (1.0 - ka_fraction) * total / (total - A["ais"])
        mult = {k: other for k in REGIONS}
        mult["ais"] = ka_fraction * total / A["ais"]
    mult = dict(mult)
    mult["ais"] *= (1.0 - ka_loss)
    return _finite_mult("Ka", mult)


def shift_at(x, shift, profile):
    """Сдвиг активации в точке x AIS (0 -- начало, 1 -- конец). Центры узлов сетки значений x = 0 и 1 не достигают."""
    return shift if profile == "uniform" else shift * x


def node_parameters(comp, info):
    """Массивы по узлам: множители Na и ga, сдвиги vm и vh (мВ). Узлы без площади получают множитель области."""
    s = info["spec"]
    reg, x = node_regions(comp, info)
    A = region_areas(comp.area_um2, reg)
    mna = na_multipliers(A, s["na_ratio"], s["axon_ratio"])
    mka = ka_multipliers(A, s["ka_fraction"], s["ka_loss"])
    na = np.array([mna[r] for r in reg])
    ka = np.array([mka[r] for r in reg])
    dvm = np.where(reg == "ais", shift_at(np.nan_to_num(x), s["vm_shift"], s["shift_profile"]), 0.0)
    dvh = dvm.copy() if s["shift_h"] == "both" else np.zeros_like(dvm)
    mk7 = kv7_multipliers(A, s["kv7_place"])
    k7 = np.array([mk7[r] for r in reg])
    return dict(region=reg, ais_x=x, areas=A, na=na, ka=ka, dvm=dvm, dvh=dvh, na_mult=mna, ka_mult=mka, kv7=k7, kv7_mult=mk7)


def budget(areas, mult):
    """Отношение фактического бюджета (sum множитель * площадь) к равномерному (sum площадь)."""
    a = np.asarray(areas, float)
    return float(np.sum(a * np.asarray(mult, float)) / np.sum(a))


def record_sites(comp, info):
    """Узлы записи: имя -> индекс узла сетки (центры сегментов)."""
    def centers(sid):
        return np.flatnonzero((comp.node_section == sid) & (comp.area_um2 > 0))

    ais = info["ais"]
    ax = centers(info["axon"][0])
    xs = comp.node_x[ax]
    sites = dict(ais_start=int(centers(ais[0])[0]), ais_mid=int(centers(ais[len(ais) // 2])[0]), ais_end=int(centers(ais[-1])[-1]),
                 axon_10=int(ax[np.argmin(np.abs(xs - 0.1))]), axon_50=int(ax[np.argmin(np.abs(xs - 0.5))]), axon_end=int(ax[-1]))
    return sites


def apply_neuron(soma, secs, m, comp, info, prof):
    """Плотности и сдвиги по сегментам NEURON. Возвращает проверку бюджета по площадям NEURON."""
    s = info["spec"]
    g, ga, vm, vh = prof["p"][0] / 1000.0, prof["p"][12] / 1000.0, prof["p"][1], prof["p"][6]
    segs = [(seg, "soma", float("nan")) for seg in soma]
    for sec in m.sections:
        r = info["region"][sec.sid]
        for seg in secs[sec.sid]:
            x = float("nan")
            if r == "ais":
                a, b = info["ais_pos"][sec.sid]
                x = a + seg.x * (b - a)
            segs.append((seg, r, x))
    areas = [seg.area() for seg, _, _ in segs]
    A = region_areas(areas, [r for _, r, _ in segs])
    mna = na_multipliers(A, s["na_ratio"], s["axon_ratio"])
    mka = ka_multipliers(A, s["ka_fraction"], s["ka_loss"])
    for seg, r, x in segs:
        k = seg.ipscmulti
        k.gna = g * mna[r]
        k.ga = ga * mka[r]
        if r == "ais":
            d = shift_at(x, s["vm_shift"], s["shift_profile"])
            k.vm = vm + d
            if s["shift_h"] == "both":
                k.vh = vh + d
    out = dict(areas=A, na_budget=budget(areas, [mna[r] for _, r, _ in segs]),
               ka_budget=budget(areas, [mka[r] for _, r, _ in segs]), na_mult=mna, ka_mult=mka)
    sc = kv7_scale(s)
    if sc is not None:
        from neuron import h
        if not hasattr(h, "kv7ais"):
            h.nrn_load_dll(str(KV7_DLL))
        mk7 = kv7_multipliers(A, s["kv7_place"])
        d0 = kv7_density_S_cm2(s, prof)
        for sec in [soma] + [secs[q.sid] for q in m.sections]:
            sec.insert("kv7ais")
        for seg, r, _ in segs:
            q = seg.kv7ais
            q.gbar, q.scale, q.ek = d0 * mk7[r], sc, float(prof["c"][4])
            q.vhalf, q.slope, q.tau = s["kv7_vhalf_mV"], s["kv7_slope_mV"], s["kv7_tau_ms"]
        tot = sum(areas)
        out.update(kv7_budget=budget(areas, [mk7[r] for _, r, _ in segs]), kv7_mult=mk7,
                   kv7_share={r: mk7[r] * A[r] / tot for r in REGIONS}, kv7_d0_S_cm2=d0, kv7_scale=sc)
    return out


def run_solve(stim_seg, record_segs, prof, amp_pA, *, pre_ms, post_ms, atol=1e-6):
    """Как active_tree.run с CVODE (atol, rtol 0, secondorder 0), но до конца интегрирует CVode.solve(t_stop):
    continuerun останавливается при t >= t_stop - dt/2, где dt -- последний шаг решателя (найдено в A3b)."""
    from neuron import h
    dur = prof["duration_ms"]
    stim = h.IClamp(stim_seg)
    stim.delay, stim.dur, stim.amp = pre_ms, dur, amp_pA / 1000.0
    vecs = [h.Vector().record(s._ref_v) for s in record_segs]
    tvec = h.Vector().record(h._ref_t)
    CV = h.CVode()
    CV.active(1)
    CV.atol(atol)
    CV.rtol(0)
    h.secondorder = 0
    h.finitialize(prof["init_mV"])
    CV.solve(pre_ms + dur + post_ms)
    CV.active(0)
    t = np.array(tvec)
    out = [np.array(v) for v in vecs]
    stim = None
    return t, out


def simulate_neuron(m, comp, info, prof, amp_pA, atol=1e-6, pre_ms=None, post_ms=None):
    """NEURON CVODE: ступень тока в сому. Возвращает t, {имя: V}, проверку бюджета.

    pre_ms None -- как в A2-A3 (active_tree.run, continuerun, предстимульный период 200 мс); иначе run_solve.
    [claude] 2026-12-11: pre_ms и post_ms задаются только вместе; секции удаляются и при ошибке расчёта.
    Внимание: at.delete_all() удаляет ВСЕ секции NEURON текущего процесса -- функцию нельзя вызывать внутри чужой модели."""
    if (pre_ms is None) != (post_ms is None):
        raise AISInputError("pre_ms и post_ms задаются только вместе")
    import active_tree as at
    try:
        soma, secs = at.build_tree(m, comp, prof)
        chk = apply_neuron(soma, secs, m, comp, info, prof)
        sites = record_sites(comp, info)
        names = list(sites)
        rec = [soma(0.5)] + [secs[int(comp.node_section[sites[k]])](float(comp.node_x[sites[k]])) for k in names]
        if pre_ms is None:
            t, vs = at.run(soma(0.5), rec, prof, amp_pA, atol=atol)
        else:
            t, vs = run_solve(soma(0.5), rec, prof, amp_pA, pre_ms=pre_ms, post_ms=post_ms, atol=atol)
    finally:
        at.delete_all()
    return t, dict(zip(["soma"] + names, vs)), chk


def simulate_own(comp, info, prof, amp_pA, *, pre_ms, post_ms, tol=1e-9):
    """Независимый решатель (SciPy BDF): уравнения ipscmulti с плотностями и сдвигами по узлам."""
    import scipy.sparse as sp
    from scipy.integrate import solve_ivp
    from own_active_solver import sig
    from passive_cable import kron_reduce, matrices
    p, c = prof["p"], prof["c"]
    par = node_parameters(comp, info)
    K, C, _ = matrices(comp, 0.0, 1.0)
    Kred, Cp, keep = kron_reduce(K, C)
    Kred = Kred.tocsr()
    n = len(Cp)
    pos = {int(k): i for i, k in enumerate(keep)}
    sites = record_sites(comp, info)
    names = ["soma"] + list(sites)
    rec = [pos[0]] + [pos[int(sites[k])] for k in sites]
    na, ka, dvm, dvh, k7 = (par[k][keep] for k in ("na", "ka", "dvm", "dvh", "kv7"))
    gna, vm, km, gk, vn, kn, vh, kh, tm, thmin, threc, tn, ga, ta, tmfast, tndeact = p
    invC = 1.0 / Cp
    gl, el_eff, ENa, EK = prof["gl"], prof["el_eff"], c[3], c[4]
    inj = pos[0]
    s = info["spec"]
    sc = kv7_scale(s)
    # плотность Kv7 в единицах профиля (мСм/см2): 1000 * См/см2
    gk7 = None if sc is None else sc * 1000.0 * kv7_density_S_cm2(s, prof) * k7
    k7v, k7s, k7t = s["kv7_vhalf_mV"], s["kv7_slope_mV"], s["kv7_tau_ms"]

    def gates(V):
        mi = sig((V - (vm + dvm)) / km)
        hi = sig(((vh + dvh) - V) / kh)
        ni = sig((V - vn) / kn)
        wi = sig((V + 20) / 5)
        th = thmin + threc * sig(-(V + 40) / 5)
        tw = 2 + (ta - 2) * (1 - wi)
        tmm = tmfast + (tm - tmfast) * sig(-(V + 30) / 10)
        tnn = tndeact + (tn - tndeact) * sig((V + 20) / 10)
        return (mi, hi, ni, wi), (tmm, th, tnn, tw)

    def kinf(V):
        return sig((V - k7v) / k7s)

    def rhs(I):
        def f(t, y):
            V, mm, hh, nn, ww = y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:4 * n], y[4 * n:5 * n]
            (mi, hi, ni, wi), (tmm, th, tnn, tw) = gates(V)
            iion = gna * na * mm ** 3 * hh * (V - ENa) + (gk * nn ** 4 + ga * ka * ww) * (V - EK) + gl * (V - el_eff)
            parts = [None, (mi - mm) / tmm, (hi - hh) / th, (ni - nn) / tnn, (wi - ww) / tw]
            if gk7 is not None:
                qq = y[5 * n:]
                iion = iion + gk7 * qq * (V - EK)
                parts.append((kinf(V) - qq) / k7t)
            dV = -(Kred @ V) * invC - iion
            dV[inj] += I * invC[inj]
            parts[0] = dV
            return np.concatenate(parts)
        return f

    eye = sp.eye(n, format="csr")
    blk = (Kred != 0).astype(int) + eye
    rows = [[blk, eye, eye, eye, eye], [eye, eye, None, None, None], [eye, None, eye, None, None],
            [eye, None, None, eye, None], [eye, None, None, None, eye]]
    if gk7 is not None:
        for r in rows:
            r.append(None)
        rows[0][5] = eye
        rows.append([eye, None, None, None, None, eye])
    S = sp.bmat(rows, format="csc")
    v0 = np.full(n, prof["init_mV"])
    (mi, hi, ni, wi), _ = gates(v0)
    y = np.concatenate([v0, mi, hi, ni, wi] + ([kinf(v0)] if gk7 is not None else []))
    dur = prof["duration_ms"]
    T, VV = [], []
    for a0, b0, I in ((0.0, pre_ms, 0.0), (pre_ms, pre_ms + dur, amp_pA), (pre_ms + dur, pre_ms + dur + post_ms, 0.0)):
        sol = solve_ivp(rhs(I), (a0, b0), y, method="BDF", rtol=tol, atol=tol, jac_sparsity=S)
        if not sol.success:
            raise RuntimeError(sol.message)
        sl = slice(None) if not T else slice(1, None)
        T.append(sol.t[sl])
        VV.append(sol.y[rec][:, sl])
        y = sol.y[:, -1]
    V = np.concatenate(VV, axis=1)
    chk = dict(areas=par["areas"], na_budget=budget(comp.area_um2, par["na"]), ka_budget=budget(comp.area_um2, par["ka"]),
               na_mult=par["na_mult"], ka_mult=par["ka_mult"])
    if gk7 is not None:
        tot = sum(par["areas"].values())
        chk.update(kv7_budget=budget(comp.area_um2, par["kv7"]), kv7_mult=par["kv7_mult"],
                   kv7_share={r: par["kv7_mult"][r] * par["areas"][r] / tot for r in REGIONS},
                   kv7_d0_S_cm2=kv7_density_S_cm2(s, prof), kv7_scale=sc)
    return np.concatenate(T), {k: V[i] for i, k in enumerate(names)}, chk


def summarize(t, v_by_site, prof, pre_ms):
    """Счёт сомы детектором профиля, события по точкам и место запуска первого импульса.

    «Первый импульс» -- первое событие сомы после начала стимула; в остальных точках берётся ближайшее к нему событие
    в пределах 20 мс. Если сома уровень не пересекла, место запуска не определяется (None), даже когда аксон сработал.
    initiation_site -- точка с самым ранним временем. [claude] 2026-12-11: добавлены initiation_runner_up и
    initiation_margin_ms (вторая по времени точка и её отставание): при отставании меньше остатка сетки (0,008 мс при
    dx_max 0,25 мкм) категория места численно не различима. pre_stimulus_soma_events -- число событий сомы до стимула:
    при ненулевом значении «первый импульс» может быть самопроизвольным."""
    import active_tree as at
    from axon_v2 import events
    lev = at.crossing_level(prof)
    summ = at.spike_summary(t, v_by_site["soma"], prof, pre_ms=pre_ms)
    ev = {k: events(t, v, lev, pre_ms) for k, v in v_by_site.items()}
    first = {}
    soma_first = next((e for e in ev["soma"] if not e["pre_stimulus"]), None)
    if soma_first is not None:
        for k, lst in ev.items():
            cand = [e for e in lst if abs(e["t"] - soma_first["t"]) <= 20.0]
            if cand:
                e = min(cand, key=lambda q: abs(q["t"] - soma_first["t"]))
                first[k] = dict(t=e["t"], peak=e["peak"], dvdt=e["dvdt"])
    site = min(first, key=lambda k: first[k]["t"]) if first else None
    order = sorted(first, key=lambda k: first[k]["t"])
    runner = order[1] if len(order) > 1 else None
    margin = (first[runner]["t"] - first[site]["t"]) if runner is not None else None
    n_pre = sum(1 for e in ev["soma"] if e["pre_stimulus"])
    lead = (first["soma"]["t"] - first["ais_end"]["t"]) if ("soma" in first and "ais_end" in first) else None
    return dict(count=int(summ["count"]), late=int(summ["late"]), first_latency_ms=summ["first_latency_ms"],
                threshold_mV=summ["threshold_mV"], peak_mV=summ["peak_mV"], halfwidth_ms=summ["halfwidth_ms"],
                soma_times_ms=[e["t"] for e in ev["soma"]], site_times_ms={k: [e["t"] for e in lst] for k, lst in ev.items()},
                site_counts={k: len(lst) for k, lst in ev.items()}, first_spike=first, initiation_site=site,
                initiation_runner_up=runner, initiation_margin_ms=margin, pre_stimulus_soma_events=n_pre,
                ais_end_lead_ms=lead, v_max_mV={k: float(np.max(v)) for k, v in v_by_site.items()})
