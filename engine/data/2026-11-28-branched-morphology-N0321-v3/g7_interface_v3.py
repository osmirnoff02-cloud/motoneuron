"""[claude] 2026-11-28. N03.2.1 v3: интерфейс геометрии и бюджетов для G7 -- исправление C3 (замечание Codex к v2).

Общий нейрон здесь не переписывается и не импортируется. Отличия от g7_interface_v2.py (сохранён):
- interface_from_chain проверяет ВЕСЬ контракт цепочки: обязательные поля, длины массивов N / N-1 (N = K + 1), конечность и
  положительность, возрастание X_bounds, площадь и объём сомы по контракту, доступный объём каждого отсека =
  accessible_fraction * геометрический (иначе отказ), паспорт цепочки (Ra, K, мембрана подгонки, идентификатор геометрии
  дерева, SHA SWC). Массивы не обрезаются молча (никакого zip без проверки длин).
- Химическая связь q_geom считается только из Ra, записанного в паспорте цепочки при экспорте; аргумент Ra_ohm_cm, не
  совпадающий с паспортом, отклоняется. Читатель не может изменить химическую проводимость, меняя электрический параметр.
- transfer_amounts обещает сохранение количества и поэтому отклоняет всё, что его нарушает: число групп должно равняться
  числу старых отсеков; пустая группа -- отказ (кроме явно разрешённого случая нулевого количества); каждый новый отсек --
  ровно один старый владелец; индексы в диапазоне и без повторов; объёмы конечные > 0; концентрации конечные >= 0;
  итоговый баланс каждого старого отсека проверяется с техническим допуском TOL_REL (1e-12), нарушение -- исключение.
- transfer_pools переносит несколько веществ, проверяя баланс КАЖДОГО вещества и каждого владельца отдельно.
- migrate_checkpoint -- переход состояния между геометриями с сохранением количеств: время и история не меняются,
  накопительные счётчики переносятся как количества и не обнуляются, изменение концентраций записывается, и результат
  помечается как новая опора (не «сохранение прежнего покоя»). Это проверяемая заготовка политики, не миграция общего нейрона.
"""
from __future__ import annotations

import copy
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TOL_REL = 1e-12
SIGN = "потребление ATP > 0; поток J_k->k+1 > 0 -- от отсека k к k+1"
CHAIN_KEYS = ("contract", "passport", "area_um2", "volume_geom_um3", "accessible_volume_um3", "R_MOhm", "R_equivalent_cable_MOhm", "X_bounds", "Xmax")
PASSPORT_KEYS = ("Ra_ohm_cm", "K", "gm_fit_S_cm2", "tree_geometry_id", "swc_sha256", "builder")
CONTRACT_KEYS = ("soma_shape", "soma_area_um2", "soma_volume_geom_um3", "accessible_fraction")


class InterfaceError(ValueError):
    pass


def _vec(x, name, n=None, positive=True):
    try:
        v = np.asarray(x, dtype=float)
    except (TypeError, ValueError):
        raise InterfaceError(f"{name}: не числовой массив")
    if v.ndim != 1:
        raise InterfaceError(f"{name}: нужен одномерный массив")
    if n is not None and len(v) != n:
        raise InterfaceError(f"{name}: длина {len(v)}, нужна {n}")
    if not np.all(np.isfinite(v)):
        raise InterfaceError(f"{name}: NaN или Inf")
    if positive and np.any(v <= 0):
        raise InterfaceError(f"{name}: нужны значения > 0")
    return v


def validate_chain(chain):
    if not isinstance(chain, dict):
        raise InterfaceError("цепочка -- не словарь")
    for k in CHAIN_KEYS:
        if k not in chain:
            raise InterfaceError(f"нет поля {k}")
    c, ps = chain["contract"], chain["passport"]
    for k in CONTRACT_KEYS:
        if k not in c:
            raise InterfaceError(f"контракт: нет поля {k}")
    for k in PASSPORT_KEYS:
        if k not in ps:
            raise InterfaceError(f"паспорт цепочки: нет поля {k}")
    if c.get("organelle_volume_fraction"):
        raise InterfaceError("доля органелл в контракте задана, но не поддержана -- явный отказ")
    K = ps["K"]
    if not (isinstance(K, int) and not isinstance(K, bool) and K >= 1):
        raise InterfaceError("паспорт: K -- целое >= 1")
    Ra, frac = ps["Ra_ohm_cm"], c["accessible_fraction"]
    for nm, v in (("Ra_ohm_cm", Ra), ("accessible_fraction", frac), ("soma_area_um2", c["soma_area_um2"]),
                  ("soma_volume_geom_um3", c["soma_volume_geom_um3"]), ("Xmax", chain["Xmax"])):
        if not (isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v > 0):
            raise InterfaceError(f"{nm}: нужен конечный > 0")
    if frac > 1:
        raise InterfaceError("accessible_fraction > 1")
    N = K + 1
    A = _vec(chain["area_um2"], "area_um2", N)
    V = _vec(chain["volume_geom_um3"], "volume_geom_um3", N)
    Vacc = _vec(chain["accessible_volume_um3"], "accessible_volume_um3", N)
    Rfit = _vec(chain["R_MOhm"], "R_MOhm", K)
    Req = _vec(chain["R_equivalent_cable_MOhm"], "R_equivalent_cable_MOhm", K)
    Xb = _vec(chain["X_bounds"], "X_bounds", N, positive=False)
    if Xb[0] != 0 or np.any(np.diff(Xb) <= 0) or abs(Xb[-1] / chain["Xmax"] - 1) > 1e-12:
        raise InterfaceError("X_bounds: нужны 0 = X_0 < ... < X_K = Xmax")
    if abs(A[0] / c["soma_area_um2"] - 1) > TOL_REL:
        raise InterfaceError("площадь сомы цепочки не совпадает с контрактом")
    if abs(V[0] / c["soma_volume_geom_um3"] - 1) > TOL_REL:
        raise InterfaceError("объём сомы цепочки не совпадает с контрактом")
    if np.max(np.abs(Vacc / (frac * V) - 1)) > TOL_REL:
        raise InterfaceError("доступный объём не равен accessible_fraction * геометрический объём")
    return dict(K=K, N=N, Ra=float(Ra), frac=float(frac), A=A, V=V, Vacc=Vacc, Rfit=Rfit, Req=Req)


def interface_from_chain(chain, budget, *, Ra_ohm_cm=None, key=""):
    v = validate_chain(chain)
    if Ra_ohm_cm is not None and abs(float(Ra_ohm_cm) / v["Ra"] - 1) > TOL_REL:
        raise InterfaceError(f"Ra_ohm_cm = {Ra_ohm_cm} не совпадает с паспортом цепочки ({v['Ra']}); q_geom считается только из паспорта")
    sel = budget["selected"]
    J_m, k_v = float(sel["J_m"]), float(sel["k_v"])
    if not (math.isfinite(J_m) and math.isfinite(k_v) and J_m >= 0 and k_v >= 0):
        raise InterfaceError("бюджет: J_m/k_v нечисловые или отрицательные")
    names = ["soma"] + [f"dendrite_ring_{k}" for k in range(1, v["N"])]
    q_geom = v["Ra"] * 1e-2 / v["Req"]                      # мкм: R[МОм] = Ra[Ом*см] * 1e-2 * int dx/A[мкм^-1]
    dem_m, dem_v = J_m * v["A"], k_v * v["Vacc"]
    return dict(key=key, K=v["K"], sign=SIGN, contract=chain["contract"], passport=chain["passport"],
                compartments=[dict(name=names[i], area_um2=float(v["A"][i]), volume_geom_um3=float(v["V"][i]),
                                   volume_accessible_um3=float(v["Vacc"][i])) for i in range(v["N"])],
                edges=[dict(src=names[k], dst=names[k + 1]) for k in range(v["K"])],
                electrical=dict(R_fit_MOhm=v["Rfit"].tolist(), R_equivalent_cable_MOhm=v["Req"].tolist(), Ra_ohm_cm=v["Ra"],
                                valid_for="пассивная электрика: R_fit подогнан к дереву при мембране подгонки из паспорта; для других "
                                          "мембран -- R_equivalent_cable или повторная подгонка; не для химии"),
                chemical=dict(q_geom_um=q_geom.tolist(), accessible_fraction=v["frac"], Ra_source="паспорт цепочки",
                              law="J = D * f * q_geom * (c_k - c_{k+1}), мкМ*мкм^3/с; c -- концентрация в доступной воде, D -- мкм^2/с",
                              status="геометрия эквивалентного кабеля; соответствие химии дерева не проверено (длительное задание)"),
                budgets=dict(state=sel["state"], J_m=J_m, k_v=k_v, units="мкМ*мкм^3/с", demand_membrane=dem_m.tolist(),
                             demand_volume=dem_v.tolist(), demand_total=(dem_m + dem_v).tolist(),
                             sources="местный гликолиз (доля 1 - oxphos_share) и размещаемый OXPHOS (сценарии M1-M4) -- отдельно; "
                                     "сценарий «переносится вся продукция» -- отдельное имя",
                             oxphos_share=sel.get("oxphos_share"), status="производные величины модели, не измерения"))


def _groups(groups, n_old, n_new):
    if not isinstance(groups, (list, tuple)) or len(groups) != n_old:
        raise InterfaceError(f"число групп ({len(groups) if isinstance(groups, (list, tuple)) else '?'}) должно равняться числу старых отсеков ({n_old})")
    seen, out = set(), []
    for i, g in enumerate(groups):
        if not isinstance(g, (list, tuple)):
            raise InterfaceError(f"группа {i}: нужен список индексов")
        idx = []
        for j in g:
            if not (isinstance(j, (int, np.integer)) and not isinstance(j, bool)) or j < 0 or j >= n_new:
                raise InterfaceError(f"группа {i}: индекс {j!r} вне диапазона 0..{n_new - 1}")
            if int(j) in seen:
                raise InterfaceError(f"новый отсек {j} назначен дважды")
            seen.add(int(j))
            idx.append(int(j))
        out.append(idx)
    if len(seen) != n_new:
        raise InterfaceError(f"новые отсеки без владельца: {sorted(set(range(n_new)) - seen)}")
    return out


def transfer_amounts(c_old, V_old_acc, V_new_acc, groups, *, allow_empty_zero=False, name="pool"):
    """Количество старого отсека i делится между новыми отсеками groups[i] пропорционально доступному объёму.
    Возвращает (c_new, отчёт). Любое нарушение сохранения количества -- InterfaceError."""
    c_old = _vec(c_old, f"{name}: c_old", positive=False)
    V_old = _vec(V_old_acc, f"{name}: V_old", len(c_old))
    V_new = _vec(V_new_acc, f"{name}: V_new")
    if np.any(c_old < 0):
        raise InterfaceError(f"{name}: отрицательная концентрация")
    G = _groups(groups, len(c_old), len(V_new))
    c_new = np.zeros(len(V_new))
    rep = []
    for i, g in enumerate(G):
        n = float(c_old[i] * V_old[i])
        if not g:
            if n == 0.0 and allow_empty_zero:
                rep.append(dict(old=i, amount=0.0, V_old=float(V_old[i]), V_new=0.0, concentration_ratio=None, empty=True))
                continue
            raise InterfaceError(f"{name}: старый отсек {i} (количество {n}) не имеет назначения")
        Vg = float(V_new[g].sum())
        c_new[g] = n / Vg
        back = float((c_new[g] * V_new[g]).sum())
        if abs(back - n) > TOL_REL * max(abs(n), 1e-300):
            raise InterfaceError(f"{name}: баланс старого отсека {i} нарушен ({back} против {n})")
        rep.append(dict(old=i, amount=n, V_old=float(V_old[i]), V_new=Vg, concentration_ratio=float(V_old[i] / Vg), empty=False))
    if not np.all(np.isfinite(c_new)):
        raise InterfaceError(f"{name}: нечисловой результат")
    tot_old, tot_new = float((c_old * V_old).sum()), float((c_new * V_new).sum())
    err = abs(tot_new - tot_old) / max(abs(tot_old), 1e-300) if tot_old != 0 else abs(tot_new)
    if err > 10 * TOL_REL:
        raise InterfaceError(f"{name}: полный баланс нарушен, относительная ошибка {err}")
    return c_new, dict(name=name, groups=rep, amount_old=tot_old, amount_new=tot_new, amount_rel_error=err, tol_rel=TOL_REL)


def transfer_pools(pools, V_old_acc, V_new_acc, groups, *, allow_empty_zero=False):
    """pools: имя -> концентрации по старым отсекам. Баланс проверяется для каждого вещества отдельно."""
    if not isinstance(pools, dict) or not pools:
        raise InterfaceError("pools: нужен непустой словарь")
    out, reps = {}, {}
    for nm, c in pools.items():
        out[nm], reps[nm] = transfer_amounts(c, V_old_acc, V_new_acc, groups, allow_empty_zero=allow_empty_zero, name=str(nm))
    return out, reps


def migrate_checkpoint(ckpt, V_old_acc, V_new_acc, groups, *, new_contract_id):
    """Переход с сохранением количеств. ckpt: dict(time_s, pools, counters, history, geometry_contract_id).
    Время и история не меняются; счётчики -- накопленные величины в единицах концентрации старого отсека -- переносятся как
    количества (не обнуляются). Результат -- новая опора с записью миграции, а не прежний покой."""
    for k in ("time_s", "pools", "counters", "history", "geometry_contract_id"):
        if k not in ckpt:
            raise InterfaceError(f"checkpoint: нет поля {k}")
    if not (isinstance(ckpt["time_s"], (int, float)) and math.isfinite(ckpt["time_s"])):
        raise InterfaceError("checkpoint: time_s нечисловое")
    if not new_contract_id or new_contract_id == ckpt["geometry_contract_id"]:
        raise InterfaceError("нужен новый идентификатор геометрического контракта, отличный от прежнего")
    pools, rp = transfer_pools(ckpt["pools"], V_old_acc, V_new_acc, groups)
    counters, rc = (transfer_pools(ckpt["counters"], V_old_acc, V_new_acc, groups, allow_empty_zero=False)
                    if ckpt["counters"] else ({}, {}))
    new = dict(time_s=ckpt["time_s"], pools={k: v.tolist() for k, v in pools.items()},
               counters={k: v.tolist() for k, v in counters.items()}, history=copy.deepcopy(ckpt["history"]),
               geometry_contract_id=new_contract_id,
               migration=dict(policy="amount_conserving", from_contract=ckpt["geometry_contract_id"], to_contract=new_contract_id,
                              concentration_ratio_by_old_compartment=[g["concentration_ratio"] for g in next(iter(rp.values()))["groups"]],
                              note="переход с сохранением количеств меняет концентрации; это новая опора, не сохранение прежнего покоя",
                              pool_reports=rp, counter_reports=rc))
    if new["time_s"] != ckpt["time_s"] or new["history"] != ckpt["history"]:
        raise InterfaceError("время или история изменились при миграции")
    return new


def axon_compartments(L, d, n_collat=0, n_seg=10, collat_frac=0.25, f=0.1):
    """Цилиндрический аксон G6: ствол n_seg отсеков, каждая коллатераль -- n_seg/2 отсеков; точные A, V, q_geom."""
    for nm, x in (("L", L), ("d", d), ("collat_frac", collat_frac), ("f", f)):
        if not (isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) and x > 0):
            raise InterfaceError(f"{nm} должно быть конечным > 0")
    if f > 1:
        raise InterfaceError("f > 1")
    if not (isinstance(n_collat, int) and not isinstance(n_collat, bool) and n_collat >= 0 and isinstance(n_seg, int) and n_seg >= 2):
        raise InterfaceError("n_collat -- целое >= 0, n_seg -- целое >= 2")
    out = []
    Ax = math.pi * d * d / 4
    for br, (length, ns) in enumerate([(L, n_seg)] + [(collat_frac * L, max(n_seg // 2, 1))] * n_collat):
        dx = length / ns
        for j in range(ns):
            out.append(dict(branch="trunk" if br == 0 else f"collat_{br - 1}", index=j, area_um2=math.pi * d * dx,
                            volume_geom_um3=Ax * dx, volume_accessible_um3=f * Ax * dx, q_geom_to_next_um=(Ax / dx if j < ns - 1 else None)))
    return out
