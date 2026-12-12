// Figure 3 of the homepage: hourly courses from data/tdp43-courses.json,
// plus the contents highlight and the one-time growth of the Figure 2 bars.
"use strict";

(() => {
  const NS = "http://www.w3.org/2000/svg";
  const START = 24; // perturbations begin 24 h after the time label 2528 h
  const RESTORED_AT = 192;
  const M = { top: 18, right: 18, bottom: 46, left: 58 };
  let W = 760, H = 380;
  const COLOURS = { loss50: "var(--loss50)", loss25: "var(--loss25)", leak3: "var(--leak3)", leak10: "var(--leak10)", return: "var(--return)" };

  const el = (name, attrs = {}, parent) => {
    const node = document.createElementNS(NS, name);
    for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
    if (parent) parent.appendChild(node);
    return node;
  };
  const day = (hour) => (hour - START) / 24;

  function niceStep(span) {
    const raw = span / 5, power = 10 ** Math.floor(Math.log10(raw));
    return [1, 2, 2.5, 5, 10].map((m) => m * power).find((s) => s >= raw);
  }

  function nearest(hours, target) {
    let lo = 0, hi = hours.length - 1;
    if (target < hours[0] || target > hours[hi]) return -1;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (hours[mid] <= target) lo = mid; else hi = mid;
    }
    return target - hours[lo] <= hours[hi] - target ? lo : hi;
  }

  async function explorer(figure) {
    const host = figure.querySelector(".chart-host");
    let data;
    try {
      const response = await fetch(host.dataset.src);
      if (!response.ok) return;
      data = await response.json();
    } catch {
      return; // keep the static fallback image
    }

    const controls = figure.querySelector(".explorer-controls");
    const readoutBox = figure.querySelector('[data-role="readouts"]');
    const branchBox = figure.querySelector('[data-role="branches"]');
    const live = figure.querySelector(".readout");
    const state = { readout: "tdp_nuclear", shown: new Set(data.branches.map((b) => b.key)) };

    for (const r of data.readouts) {
      const label = document.createElement("label");
      label.innerHTML = `<input type="radio" name="readout" value="${r.key}"> ${r.label}`;
      label.firstChild.checked = r.key === state.readout;
      readoutBox.appendChild(label);
    }
    for (const b of data.branches) {
      const label = document.createElement("label");
      label.innerHTML = `<input type="checkbox" value="${b.key}" checked> <span class="swatch" style="--c:${COLOURS[b.key]}"></span> ${b.label}`;
      branchBox.appendChild(label);
    }
    controls.hidden = false;

    const svg = el("svg", { class: "chart", viewBox: `0 0 ${W} ${H}`, role: "img" });
    const title = el("title", {}, svg);
    host.replaceChildren(svg);

    let scale = null;
    const draw = () => {
      W = Math.round(Math.max(320, Math.min(760, figure.querySelector(".fig-body").clientWidth - 2)));
      H = W < 520 ? Math.round(W * 0.8) : 380;
      svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
      const readout = data.readouts.find((r) => r.key === state.readout);
      const share = readout.unit === "share";
      const factor = 100;
      const branches = data.branches.filter((b) => state.shown.has(b.key) && b.series[readout.key]);
      for (const input of branchBox.querySelectorAll("input")) {
        const b = data.branches.find((x) => x.key === input.value);
        input.disabled = !b.series[readout.key];
      }

      const control = share ? 1 : 100;
      let lo = control, hi = control;
      for (const b of branches) for (const v of b.series[readout.key]) {
        lo = Math.min(lo, v * factor); hi = Math.max(hi, v * factor);
      }
      const pad = Math.max((hi - lo) * 0.08, share ? 0.2 : 0.4);
      const step = niceStep(hi - lo + 2 * pad);
      lo = Math.floor((lo - pad) / step) * step; hi = Math.ceil((hi + pad) / step) * step;
      const x0 = 0, x1 = 27;
      const sx = (d) => M.left + ((d - x0) / (x1 - x0)) * (W - M.left - M.right);
      const sy = (v) => H - M.bottom - ((v - lo) / (hi - lo)) * (H - M.top - M.bottom);
      scale = { sx, sy, branches, readout, factor, share, x0, x1 };

      svg.replaceChildren(title);
      title.textContent = `${readout.label}, ${share ? "percent of KCNQ2 RNA" : "percent of matched control"}, over 27 days for ${branches.map((b) => b.label).join(", ") || "no branch"}.`;
      const grid = el("g", { class: "grid" }, svg), axis = el("g", { class: "axis" }, svg);
      const digits = step < 1 ? (step < 0.1 ? 2 : 1) : 0;
      for (let v = lo; v <= hi + step / 2; v += step) {
        el("line", { x1: M.left, x2: W - M.right, y1: sy(v), y2: sy(v) }, grid);
        el("text", { x: M.left - 8, y: sy(v) + 4, "text-anchor": "end" }, axis).textContent = v.toFixed(digits);
      }
      for (let d = 0; d <= 27; d += W < 520 ? 6 : 3) {
        el("line", { x1: sx(d), x2: sx(d), y1: M.top, y2: H - M.bottom }, grid);
        el("text", { x: sx(d), y: H - M.bottom + 18, "text-anchor": "middle" }, axis).textContent = d;
      }
      el("text", { class: "axis-title", x: (M.left + W - M.right) / 2, y: H - 6, "text-anchor": "middle" }, svg).textContent = "Days after the perturbation starts";
      el("text", { class: "axis-title", transform: `translate(14 ${(M.top + H - M.bottom) / 2}) rotate(-90)`, "text-anchor": "middle" }, svg).textContent = share ? "% of KCNQ2 RNA without exon 5" : "% of matched control";

      el("line", { class: "control-line", x1: sx(0), x2: sx(27), y1: sy(control), y2: sy(control) }, svg);
      if (branches.some((b) => b.key === "return")) {
        const ev = el("g", { class: "event" }, svg);
        el("line", { x1: sx(day(RESTORED_AT)), x2: sx(day(RESTORED_AT)), y1: M.top, y2: H - M.bottom }, ev);
        el("text", { x: sx(day(RESTORED_AT)) + 5, y: M.top + 12 }, ev).textContent = "production restored";
      }
      for (const b of branches) {
        const values = b.series[readout.key];
        const d = b.hours.map((h, i) => `${i ? "L" : "M"}${sx(day(h)).toFixed(1)} ${sy(values[i] * factor).toFixed(1)}`).join("");
        el("path", { class: "series", d, style: `stroke:${COLOURS[b.key]}` }, svg);
      }
      scale.cursor = el("line", { class: "cursor", y1: M.top, y2: H - M.bottom, visibility: "hidden" }, svg);
      scale.dots = branches.map((b) => el("circle", { class: "dot", r: 4.5, style: `fill:${COLOURS[b.key]}`, visibility: "hidden" }, svg));
      summary();
    };

    const fmt = (v) => (scale.share ? (v * 100).toFixed(2) + "%" : (v * 100).toFixed(1) + "%");
    const list = (items) => `<ul>${items.map(([b, text]) => `<li><span class="swatch" style="--c:${COLOURS[b.key]}"></span> ${b.label}: <strong>${text}</strong></li>`).join("")}</ul>`;

    function summary() {
      const { branches, readout, share } = scale;
      if (!branches.length) { live.innerHTML = "Select at least one branch."; return; }
      const items = branches.map((b) => {
        const values = b.series[readout.key];
        const last = values.length - 1;
        return [b, `${fmt(values[last])} at day ${day(b.hours[last])}`];
      });
      live.innerHTML = `Final values${share ? "" : " relative to control"}:` + list(items);
    }

    function point(event) {
      if (!scale || !scale.branches.length) return;
      const box = svg.getBoundingClientRect();
      const px = ((event.clientX - box.left) / box.width) * W;
      const d = Math.min(scale.x1, Math.max(scale.x0, ((px - M.left) / (W - M.left - M.right)) * (scale.x1 - scale.x0)));
      const hour = d * 24 + START;
      const items = [];
      scale.branches.forEach((b, i) => {
        const k = nearest(b.hours, hour), dot = scale.dots[i];
        if (k < 0) { dot.setAttribute("visibility", "hidden"); return; }
        const v = b.series[scale.readout.key][k];
        dot.setAttribute("cx", scale.sx(day(b.hours[k])));
        dot.setAttribute("cy", scale.sy(v * scale.factor));
        dot.setAttribute("visibility", "visible");
        items.push([b, fmt(v)]);
      });
      scale.cursor.setAttribute("x1", scale.sx(d));
      scale.cursor.setAttribute("x2", scale.sx(d));
      scale.cursor.setAttribute("visibility", "visible");
      live.innerHTML = `Day ${d.toFixed(1)} (hour ${Math.round(hour)}):` + list(items);
    }
    function leave() {
      if (!scale) return;
      scale.cursor.setAttribute("visibility", "hidden");
      scale.dots.forEach((dot) => dot.setAttribute("visibility", "hidden"));
      summary();
    }

    svg.addEventListener("pointermove", point);
    svg.addEventListener("pointerdown", point);
    svg.addEventListener("pointerleave", leave);
    readoutBox.addEventListener("change", (e) => { state.readout = e.target.value; draw(); });
    branchBox.addEventListener("change", (e) => {
      if (e.target.checked) state.shown.add(e.target.value); else state.shown.delete(e.target.value);
      draw();
    });
    let width = 0;
    new ResizeObserver(() => {
      const now = figure.clientWidth;
      if (now !== width) { width = now; draw(); }
    }).observe(figure);
  }

  function contents() {
    const links = [...document.querySelectorAll(".toc a")];
    const targets = links.map((a) => document.querySelector(a.getAttribute("href"))).filter(Boolean);
    if (!targets.length || !("IntersectionObserver" in window)) return;
    const visible = new Set();
    const observer = new IntersectionObserver((entries) => {
      for (const entry of entries) {
        if (entry.isIntersecting) visible.add(entry.target); else visible.delete(entry.target);
      }
      const current = targets.filter((t) => visible.has(t)).pop();
      if (!current) return;
      for (const a of links) {
        if (a.getAttribute("href") === `#${current.id}`) a.setAttribute("aria-current", "true");
        else a.removeAttribute("aria-current");
      }
    }, { rootMargin: "0px 0px -70% 0px" });
    targets.forEach((t) => observer.observe(t));
  }

  function bars() {
    const chain = document.querySelector(".chain");
    if (!chain) return;
    if (!("IntersectionObserver" in window)) return;
    chain.classList.add("pending");
    const observer = new IntersectionObserver((entries) => {
      if (entries.some((e) => e.isIntersecting)) { chain.classList.add("visible"); observer.disconnect(); }
    }, { threshold: 0.4 });
    observer.observe(chain);
  }

  document.addEventListener("DOMContentLoaded", () => {
    const figure = document.getElementById("explorer");
    if (figure) explorer(figure);
    contents();
    bars();
  });
})();
