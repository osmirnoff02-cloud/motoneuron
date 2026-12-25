"""[codex] 2026-12-11. N17.3.3. Declarative protocols, selection and scoring.

No imports of the neuron or numerical libraries. Planning reads declarations
only. The injected backend owns all numerical integration.
"""
from copy import deepcopy
from dataclasses import dataclass
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import math
import re


NAME = re.compile(r"[a-z][a-z0-9_]*")
FIELD = re.compile(r"[A-Za-z][A-Za-z0-9_]*(?:\.[A-Za-z][A-Za-z0-9_]*)*")
ROLES = {"check", "effect", "observe", "fit", "holdout"}
REDUCERS = {"first", "last", "min", "max", "change", "span", "mean", "max_abs"}
SOURCES = {"technical", "scenario", "human_mn", "other"}
LEVELS = {"quick", "full"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    return type(x) in (int, float) and math.isfinite(x)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dumps(data):
    return json.dumps(data, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n"


def read(path):
    def unique(pairs):
        out = {}
        for k, v in pairs:
            require(k not in out, f"{path.name}: duplicate key {k}")
            out[k] = v
        return out
    data = json.loads(path.read_text("utf-8-sig"), object_pairs_hook=unique)
    dumps(data)  # reject NaN / infinity, including overflowed numbers
    return data


def fields(obj, allowed, required, where):
    require(isinstance(obj, dict), f"{where}: expected object")
    missing, extra = set(required) - obj.keys(), obj.keys() - set(allowed)
    require(not missing and not extra, f"{where}: missing {sorted(missing)}, extra {sorted(extra)}")


def order(graph):
    result, stack = [], []
    def visit(key):
        require(key in graph, f"Unknown dependency {key}: {stack}")
        require(key not in stack, f"Cycle: {stack + [key]}")
        if key not in result:
            stack.append(key)
            for parent in graph[key]:
                visit(parent)
            stack.pop()
            result.append(key)
    for key in sorted(graph):
        visit(key)
    return result


def read_registry(folder):
    """Discover new local cards without importing arbitrary Python plug-ins."""
    folder = Path(folder)
    contents = {"phases": {}, "mechanisms": {}, "files": {}}
    paths = sorted(p for p in folder.iterdir()
                   if re.fullmatch(r".+_calibration_(?:codex|claude)\.json", p.name))
    require(paths, "No *_calibration.json / *_calibration.json declarations")
    for path in paths:
        rec = read(path)
        fields(rec, ["version", "settings", "phases", "mechanisms", "note"],
               ["version", "mechanisms"], path.name)
        require(rec["version"] == 1, f"{path}: unsupported schema")
        contents["files"][path.name] = digest(path)
        if "settings" in rec:
            require("settings" not in contents, "Multiple program settings")
            contents["settings"] = rec["settings"]
        for section in ("phases", "mechanisms"):
            for k, v in rec.get(section, {}).items():
                require(NAME.fullmatch(k) and k not in contents[section],
                        f"{path.name}: invalid or duplicate {section} {k}")
                contents[section][k] = v
    validate(contents)
    owners = set(contents["settings"]["infrastructure"])
    for m in contents["mechanisms"].values():
        owners.update(m.get("files", []))
    unclaimed = sorted(p.name for p in folder.iterdir()
                       if (p.suffix == ".py" or re.search(r"_assumptions_(codex|claude)\.json$", p.name))
                       and p.name not in owners)
    require(not unclaimed, "Missing calibration declaration for: " + ", ".join(unclaimed))
    require(all(Path(name).name == name for name in owners), "Expected local filenames")
    # A portable plan may be viewed before the full working model is installed.
    contents["missing_files"] = sorted(name for name in owners if not (folder / name).is_file())
    return contents


def validate(reg):
    phases, cards = reg["phases"], reg["mechanisms"]
    s = reg.get("settings", {})
    fields(s, ["profile", "source", "rest", "max_candidates", "infrastructure", "options"],
           ["profile", "source", "rest", "max_candidates", "infrastructure", "options"], "settings")
    require(cards and phases and s["profile"] == "extended" and s["source"], "Empty program / wrong profile")
    require(type(s["max_candidates"]) is int and s["max_candidates"] > 0, "Invalid candidate budget")
    require(isinstance(s["options"], dict) and isinstance(s["infrastructure"], list), "Settings types")
    rest = s["rest"]
    fields(rest, ["phase", "consecutive", "max_windows", "limits"],
           ["phase", "consecutive", "max_windows", "limits"], "rest")
    require(rest["phase"] in phases and type(rest["consecutive"]) is int
            and type(rest["max_windows"]) is int and 2 <= rest["consecutive"] <= rest["max_windows"]
            and rest["limits"] and all(number(x) and x > 0 for x in rest["limits"].values()),
            "Need at least two bounded resting windows")
    for name, p in phases.items():
        fields(p, ["parent", "duration_s", "sample_s", "max_step_s", "inputs", "note"],
               ["duration_s", "sample_s", "max_step_s"], name)
        require(all(number(p[x]) and 0 < p[x] <= p["duration_s"]
                    for x in ("duration_s", "sample_s", "max_step_s")), f"{name}: invalid time grid")
        require(isinstance(p.get("inputs", {}), dict), f"{name}: inputs")
        require("parent" not in p or isinstance(p["parent"], str), f"{name}: parent")
    order({n: [p["parent"]] if "parent" in p else [] for n, p in phases.items()})
    require(not phases[rest["phase"]].get("inputs"), "Intervention in resting window")
    fit_sources, held_sources, owned = set(), set(), set()
    for name, m in cards.items():
        fields(m, ["title", "plan", "requires", "checks", "parameters", "source", "gap",
                   "files", "kind", "references"],
               ["title", "plan", "requires", "checks", "source", "gap"], name)
        require(all(isinstance(m[k], str) and m[k].strip() for k in ("title", "gap", "source"))
                and isinstance(m["requires"], list) and isinstance(m["checks"], list) and m["checks"]
                and isinstance(m["plan"], list) and m["plan"]
                and all(re.fullmatch(r"N\d\d\.\d+\.\d+", x) for x in m["plan"]), name + ": incomplete card")
        require(m.get("kind", "dynamic") in ("dynamic", "readout", "system"), name + ": kind")
        require(isinstance(m.get("files", []), list) and isinstance(m.get("references", []), list),
                name + ": file lists")
        for param, spec in m.get("parameters", {}).items():
            fields(spec, ["grid", "unit", "source"], ["grid", "unit", "source"], param)
            vals = spec["grid"]
            require(FIELD.fullmatch(param) and param not in owned and spec["unit"] and spec["source"]
                    and isinstance(vals, list) and len(vals) >= 2 and all(map(number, vals))
                    and len(set(vals)) == len(vals), f"{name}: duplicate or invalid parameter {param}")
            owned.add(param)
        seen = set()
        for c in m["checks"]:
            fields(c, ["id", "phase", "signal", "unit", "role", "level", "stat", "against",
                       "low", "high", "target", "tolerance", "weight", "source", "evidence",
                       "dataset", "context", "direction", "epsilon"],
                   ["id", "phase", "signal", "unit", "role", "level"], name)
            label = f"{name}.{c['id']}"
            require(NAME.fullmatch(c["id"]) and c["id"] not in seen and c["phase"] in phases
                    and c["role"] in ROLES and c["level"] in LEVELS and c["unit"] and c["signal"]
                    and c.get("stat", "last") in REDUCERS, label + ": invalid criterion")
            seen.add(c["id"])
            if "against" in c:
                require(c["against"] in phases and c["against"] != c["phase"], label + ": bad control")
                if c["role"] in ("effect", "fit", "holdout"):
                    a, b = phases[c["phase"]], phases[c["against"]]
                    require(a["duration_s"] == b["duration_s"] and a["sample_s"] == b["sample_s"],
                            label + ": unmatched measurement windows")
            if c["role"] in ("fit", "holdout"):
                require(c["level"] == "full" and all(isinstance(c.get(k), str) and c[k].strip()
                            for k in ("source", "context", "dataset")) and c.get("evidence") in SOURCES
                        and number(c.get("target")) and number(c.get("tolerance")) and c["tolerance"] > 0
                        and number(c.get("weight", 1)) and c.get("weight", 1) > 0,
                        label + ": target, matching assay, scale and source required")
                (fit_sources if c["role"] == "fit" else held_sources).add(c["dataset"].strip().casefold())
            elif c["role"] == "effect":
                require("against" in c and c.get("direction") in ("up", "down", "either")
                        and number(c.get("epsilon")) and c["epsilon"] >= 0, label + ": effect definition")
            elif c["role"] == "check":
                require(("low" in c or "high" in c) and all(number(c[k]) for k in ("low", "high") if k in c)
                        and c.get("low", -math.inf) <= c.get("high", math.inf), label + ": check bounds")
            extra = {"check": {"low","high"}, "effect": {"direction","epsilon"}, "observe": set(),
                     "fit": {"target","tolerance","dataset","context","evidence","weight"},
                     "holdout": {"target","tolerance","dataset","context","evidence"}}[c["role"]]
            require(not (set(c) - {"id","signal","phase","against","level","unit","role","stat","source"} - extra),
                    label + ": fields incompatible with role")
        require(any(c["role"] != "observe" for c in m["checks"]), name + ": no acceptance criterion")
        require(any(c["role"] == "check" and c["level"] == "quick" for c in m["checks"]),
                name + ": missing quick numerical criterion")
        if m.get("parameters"):
            require(any(c["role"] == "fit" for c in m["checks"]), name + ": parameter without a fit target")
    for n, phase in phases.items():
        require(not (set(phase.get("inputs", {})) & (owned | s["options"].keys())),
                n + ": phase shadows a calibration option")
    require(not fit_sources.intersection(held_sources), "Data leakage: same dataset in fit and holdout")
    order({n: m["requires"] for n, m in cards.items()})


def compile_plan(reg, level="full", changed=()):
    """Affected dependents plus their prerequisites. Never drop a missing dependency."""
    require(level in LEVELS, "Unknown level")
    cards, phases = reg["mechanisms"], reg["phases"]
    deps = {n: m["requires"] for n, m in cards.items()}
    names = order(deps)
    selected = set(changed or names)
    require(selected <= set(cards), "Unknown mechanism: " + str(selected - set(cards)))
    for key in names:
        if selected.intersection(deps[key]):
            selected.add(key)
    for key in reversed(names):
        if key in selected:
            selected.update(deps[key])
    checks, params, wanted, active = [], {}, set(), []
    for key in names:
        if key not in selected:
            continue
        m = cards[key]
        active.append(key)
        for c in m["checks"]:
            if level == "quick" and (c["level"] != "quick" or c["role"] in ("fit","holdout")):
                continue
            row = dict(c, mechanism=key)
            checks.append(row)
            wanted.add(c["phase"])
            if "against" in c:
                wanted.add(c["against"])
        if level == "full":
            params.update(m.get("parameters", {}))
    require(checks, "No registered tests for this selection")
    topo = order({n: [p["parent"]] if "parent" in p else [] for n, p in phases.items()})
    for n in reversed(topo):
        if n in wanted and "parent" in phases[n]:
            wanted.add(phases[n]["parent"])
    phase_names = [n for n in topo if n in wanted]
    require(level != "quick" or reg["settings"]["rest"]["phase"] not in wanted,
            "Quick plan would trigger a long preparation")
    size = math.prod(len(x["grid"]) for x in params.values())
    require(size <= reg["settings"]["max_candidates"], f"Grid requires {size} candidates, above declared budget")
    require(bool(params) == any(c["role"] == "fit" for c in checks),
            "A calibration program needs both adjustable parameters and targets")
    return dict(level=level, changed=list(changed), selected=active, phases=phase_names, checks=checks,
                parameters=params, candidates=size, files=reg["files"], missing_files=reg.get("missing_files", []))


@dataclass
class Block:
    signals: dict
    checkpoint: dict
    audit: dict


def reduce_signal(block, spec):
    key = spec["signal"]
    require(key in block.signals, "Missing signal " + key)
    seq = block.signals[key]
    require(len(seq) > 0 and all(number(float(x)) for x in seq), f"Non-finite or empty signal {key}")
    vals = list(map(float, seq))
    stat = spec.get("stat", "last")
    return {"min": lambda: min(vals), "max": lambda: max(vals),
            "last": lambda: vals[-1], "first": lambda: vals[0],
            "change": lambda: vals[-1]-vals[0], "span": lambda: max(vals)-min(vals),
            "max_abs": lambda: max(map(abs, vals)), "mean": lambda: math.fsum(vals)/len(vals)}[stat]()


def assess(c, blocks):
    val = reduce_signal(blocks[c["phase"]], c)
    base = reduce_signal(blocks[c["against"]], c) if "against" in c else None
    value = val if base is None else val-base
    require(math.isfinite(value), "Non-finite comparison")
    row = dict(c, raw=val, control=base, value=value)
    role = c["role"]
    if role in ("fit", "holdout"):
        z = (value-c["target"]) / c["tolerance"]
        require(math.isfinite(z*z), "Non-finite residual")
        row.update(passed=abs(z) <= 1, residual=z, loss=z*z*c.get("weight", 1))
    elif role == "effect":
        direction = c["direction"]
        magnitude = value if direction == "up" else -value if direction == "down" else abs(value)
        row["detected"] = magnitude > c["epsilon"]
    elif role == "check":
        row["passed"] = c.get("low", -math.inf) <= value <= c.get("high", math.inf)
    return row


def execution(reg, plan, backend, log=lambda event: None):
    """Recompute the preparation per candidate. Only the fixed winner sees holdout."""
    settings, phases = reg["settings"], reg["phases"]
    rest = settings["rest"]
    fit = [c for c in plan["checks"] if c["role"] == "fit"]
    criteria = [c for c in plan["checks"] if c["role"] != "holdout"]
    ranking, keys = [], sorted(plan["parameters"])
    grid = [plan["parameters"][k]["grid"] for k in keys]
    require(not keys or fit, "Missing calibration targets")
    require(not fit or keys, "Missing adjustable parameters")
    require(plan["candidates"] == math.prod(map(len, grid)), "Candidate mismatch")

    def simulate(label, params, selected):
        options = dict(settings["options"], **params)
        blocks, history = {}, []
        requested = {rest["phase"]: set(rest["limits"])}
        for c in selected:
            for key in ("phase", "against"):
                if key in c:
                    requested.setdefault(c[key], set()).add(c["signal"])
        needed = {c[k] for c in selected for k in ("phase", "against") if k in c}
        for n in reversed(plan["phases"]):
            if n in needed and "parent" in phases[n]:
                needed.add(phases[n]["parent"])
        for n in plan["phases"]:
            if n not in needed:
                continue
            phase = phases[n]
            parent = blocks.get(phase.get("parent"))
            cp = parent.checkpoint if parent else None
            stable = 0
            sampled=[]
            for index in range(1, (rest["max_windows"] if n == rest["phase"] else 1)+1):
                tag = f"{label}__{n}__{index:04d}"
                log(dict(event="start", block=tag, parameters=params))
                block = backend(tag, phase, deepcopy(options), deepcopy(cp), requested.get(n, set()))
                require(isinstance(block, Block) and block.audit.get("passed") is True,
                        f"{tag}: numerical or checkpoint checks failed")
                require(block.checkpoint.get("fingerprint"), tag + ": missing configuration fingerprint")
                begin = cp["time_s"] if cp else 0.
                require(number(block.checkpoint["time_s"]) and math.isclose(
                    block.checkpoint["time_s"], begin+phase["duration_s"], rel_tol=0, abs_tol=1.e-8),
                    tag + ": incomplete integration")
                if cp:
                    require(cp["fingerprint"] == block.checkpoint["fingerprint"],
                            tag + ": configuration changed at restart")
                cp = block.checkpoint
                entry = dict(block=tag, phase=n, end_s=cp["time_s"], audit=block.audit)
                if n == rest["phase"]:
                    span = {k: reduce_signal(block, dict(signal=k, stat="span")) for k in rest["limits"]}
                    stable = stable+1 if all(span[k] <= lim for k, lim in rest["limits"].items()) else 0
                    if 'origin_calibration.json' in reg['files']:
                        import rest_windows as windows
                        rules=read(Path(__file__).with_name('rest_program.json'))['signals']
                        sampled.append(block.signals['p5_window'])
                        for rule in rules:rule['reference']=sampled[0]['signals'][rule['name']][0]
                        decision=windows.assess(rules,sampled,21600,consecutive=2,inherited_window_s=21600)
                        entry['p5_windows']=decision
                        stable=decision['consecutive'] if decision['accepted'] else 0
                    entry.update(span=span, consecutive=stable)
                log(dict(event="completed", **entry))
                history.append(entry)
                if n != rest["phase"] or stable >= rest["consecutive"]:
                    break
            if n == rest["phase"]:
                require(stable >= rest["consecutive"], "Rest drift outside declared screen. Dependent phases stopped")
            blocks[n] = block
            # Fail before the next intervention, including when its sibling was the control.
            for c in selected:
                if (c["role"] == "check" and n in (c["phase"], c.get("against"))
                        and c["phase"] in blocks and ("against" not in c or c["against"] in blocks)):
                    row = assess(c, blocks)
                    if not row["passed"]:
                        log(dict(event="criterion_failed", row=row))
                        raise ValueError(f"{c['mechanism']}.{c['id']} outside numerical bounds: {row['value']}")
        for c in selected:
            if "against" in c:
                t1, t2 = (blocks[c[k]].checkpoint["time_s"] for k in ("phase", "against"))
                require(abs(t1-t2) <= 1.e-8, c["id"] + ": unmatched control time")
        return [assess(c, blocks) for c in selected], history

    if fit:
        # Technical / physiological reference must remain identifiable per target.
        selection = fit + [c for c in criteria if c["role"] == "check" and c["level"] == "quick"]
        for i, vals in enumerate(product(*grid)):
            params = dict(zip(keys, vals))
            rows, history = simulate(f"fit{i:04d}", params, selection)
            scores = [r for r in rows if r["role"] == "fit"]
            loss = math.fsum(r["loss"] for r in scores) / math.fsum(r.get("weight",1) for r in scores)
            require(math.isfinite(loss), "Invalid grid score")
            item = dict(parameters=params, loss=loss, scores=scores, blocks=len(history))
            ranking.append(item)
            log(dict(event="candidate", **item))
        ranking.sort(key=lambda row: row["loss"])
        best = ranking[0]["parameters"]
        log(dict(event="parameters_frozen", parameters=best))
    else:
        best = {}
    # A clean replay protects against accidentally carrying state between fits.
    results, runs = simulate("final", best, plan["checks"])
    if ranking:
        replay = {(r["mechanism"], r["id"]): r["value"] for r in results if r["role"] == "fit"}
        for original in ranking[0]["scores"]:
            key = original["mechanism"], original["id"]
            require(math.isclose(replay[key], original["value"], rel_tol=1.e-8, abs_tol=1.e-10),
                    "Calibration replay mismatch at " + ".".join(key))
    ties = [r["parameters"] for r in ranking if r["loss"] == ranking[0]["loss"]]
    tied = {k for k in keys if len({t[k] for t in ties}) > 1}
    summary = {}
    for name in plan["selected"]:
        card = reg["mechanisms"][name]
        rows = [c for c in results if c["mechanism"] == name]
        fitted = [r for r in rows if r["role"] == "fit"]
        held = [r for r in rows if r["role"] == "holdout"]
        effects = [r["detected"] for r in rows if r["role"] == "effect"]
        if card.get("kind") == "readout":
            effect = "readout_only" if rows else "not_run"
        else:
            effect = ("detected" if all(effects) else "not_detected") if effects else "not_tested"
        def status(group):
            return ("pass" if all(r["passed"] for r in group) else "outside") if group else "not_run"
        summary[name] = dict(title=card["title"], plan=card["plan"], gap=card["gap"],
            numerical=status([r for r in rows if r["role"] == "check"]),
            observed=bool(rows), effect=effect, fit=status(fitted), holdout=status(held),
            human_targets=status([r for r in fitted if r["evidence"] == "human_mn"]),
            human_holdout=status([r for r in held if r["evidence"] == "human_mn"]),
            tied=sorted(tied.intersection(card.get("parameters", {}))))
    outside = [f"{r['mechanism']}.{r['id']}" for r in results if r.get("passed") is False]
    absent = [f"{r['mechanism']}.{r['id']}" for r in results if r.get("detected") is False]
    return dict(status="outside" if outside else "completed", failed=outside, level=plan["level"],
                parameters=best, ranking=ranking, tied_parameters=sorted(tied), mechanisms=summary,
                undetected_effects=absent,
                checks=results, history=runs, prepared=any(b["phase"] == rest["phase"] for b in runs),
                healthy_human_rest_certified=False, human_model_calibrated=False)


def markdown(report):
    def fmt(value):
        return str(value).replace("|", r"\|").replace("\n", " ")
    labels = dict(pass_="пройдена", outside="вне допуска", not_run="нет", readout_only="наблюдение",
                  detected="обнаружен", not_detected="не обнаружен", not_tested="не оценён")
    labels["pass"] = labels.pop("pass_")
    heading = {"completed": "расчёт завершён", "outside": "есть отклонения",
               "error": "остановлено из-за ошибки"}[report["status"]]
    lines = ["# Калибровка и проверка нейрона", "",
             f"[codex] {report.get('date_MSK', '')} · {heading}.",
             "", "Успешный расчёт не подтверждает здоровое состояние человека. "
             "Технические цели и данные человека учитываются раздельно.", ""]
    if "error" in report:
        lines += ["**Причина остановки**", "", fmt(report["error"]),
                  "", "Последний этап сохранён в журнале событий. Параметры модели не заменены."]
        return "\n".join(lines) + "\n"
    lines += [f"Режим `{report['level']}`. Подготовка по выбранным показателям "
              + ("выполнена." if report["prepared"] else "не оценивалась."),
              "", "| Механизм | Численная проверка | Эффект | Подбор | Отложенная проверка | Подбор по МН человека | Проверка по МН человека |",
              "|---|---|---|---|---|---|---|"]
    for m in report["mechanisms"].values():
        row = [fmt(m["title"])] + [labels[m[k]] for k in ("numerical","effect","fit","holdout","human_targets","human_holdout")]
        lines.append("| " + " | ".join(row) + " |")
    lines += ["", "## Подбор и ограничения", ""]
    if report["undetected_effects"]:
        lines += ["Не подтверждены ожидаемые изменения — " + ", ".join(report["undetected_effects"]) + ".", ""]
    if report["ranking"]:
        lines.append("Выбранный вариант для повторного расчёта — " + fmt(report["parameters"]) + ".")
        if report["tied_parameters"]:
            lines.append("Несколько равных решений. Не определены однозначно " + ", ".join(report["tied_parameters"]) + ".")
    else:
        lines.append("Подбор не выполнялся.")
    lines += [""] + [f"- {fmt(m['title'])} — {fmt(m['gap'])}" for m in report["mechanisms"].values()]
    lines += ["", "## Фактические значения", "", "| Критерий | Условие | Значение или разность | Единица | Цель или границы |",
              "|---|---|---:|---|---|"]
    for c in report["checks"]:
        ref = (f"{c['target']} ± {c['tolerance']}" if "target" in c else
               f"{c.get('low','−∞')} … {c.get('high','+∞')}" if c["role"] == "check" else
               f"{c['direction']}, ε={c['epsilon']}" if c["role"] == "effect" else "наблюдение")
        arm = c["phase"] + (" − " + c["against"] if "against" in c else "")
        lines.append(f"| {c['mechanism']}.{c['id']} | {arm} | {c['value']:.8g} | {fmt(c['unit'])} | {ref} |")
    return "\n".join(lines) + "\n"
