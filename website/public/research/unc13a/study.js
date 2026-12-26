"use strict";

const arms = [
  ["KD", "No correction", "#a3215b", "4 3"],
  ["corrected", "Correction from the start", "#2b4aa0", "10 4"],
  ["delayed", "Correction from 72 h", "#106755", "none"]
];

function chosen(plot, key) {
  return plot.querySelector("[data-" + key + '][aria-pressed="true"]');
}

function chart(plot, spec) {
  const {title, unit, start, end, ticks, floor, lines, marks, rows, head, caption} = spec;
  const w = Math.max(270, Math.round(plot.clientWidth));
  const h = Math.max(244, Math.min(320, w * .56));
  const x = v => 45 + (w - 62) * (v - start) / (end - start);
  const y = v => h - 48 - (h - 68) * (v - floor) / (105 - floor);
  const legend = [], ink = [];
  for (let tick = Math.ceil(floor / 20) * 20; tick <= 100; tick += 20) {
    ink.push('<path d="M45 ' + y(tick) + "H" + (w - 17) + '" stroke="#d8ccc5"/>',
             '<text x="39" y="' + (y(tick) + 4) + '" text-anchor="end">' + tick + "%</text>");
  }
  for (const tick of ticks) ink.push('<text x="' + x(tick) + '" y="' + (h - 27) + '">' + tick + "</text>");
  ink.push('<text x="' + (w / 2 + 10) + '" y="' + (h - 4) + '">' + unit + "</text>");
  for (const [at, label] of marks) {
    ink.push('<path d="M' + x(at) + " 20V" + (h - 48) + '" stroke="#106755" stroke-dasharray="6 4"/>',
             '<text x="' + (x(at) + 6) + '" y="' + (h - 56) + '" text-anchor="start" fill="#106755">' + label + "</text>");
  }
  lines.forEach(({label, color, dash, points, at, values}) => {
    const stroke = 'stroke="' + color + '" stroke-width="2.8" stroke-dasharray="' + dash + '" fill="none"';
    const dot = (a, b, r) => '<circle cx="' + a + '" cy="' + b + '" r="' + r + '" fill="' + color +
      '" stroke="#fcf8f4" stroke-width="1.2"/>';
    legend.push('<span><svg width="24" height="14" aria-hidden="true">' + (points ? dot(12, 7, 5) :
      '<path d="M0 7h24" ' + stroke + "/>") + "</svg>" + label + "</span>");
    if (!points) ink.push('<polyline points="' + at.map((t, i) => x(t) + "," + y(values[i])).join(" ") +
      '" ' + stroke + "/>");
    at.forEach((t, i) => ink.push(dot(x(t), y(values[i]), points ? 5 : 3)));
  });
  plot.querySelector(".graphic").innerHTML = '<div class="legend">' + legend.join("") +
    '</div><svg role="img" aria-label="' + title + '" viewBox="0 0 ' + w + " " + h +
    '" fill="#524652" text-anchor="middle" font-size="12">' + ink.join("") + "</svg>";
  plot.querySelector(".scroller").innerHTML = "<table><caption>" + caption + "</caption><thead><tr>" +
    head.map(v => '<th scope="col">' + v + "</th>").join("") + "</tr></thead><tbody>" +
    rows.map(r => '<tr><th scope="row">' + r[0] + "</th>" + r.slice(1).map(v =>
      "<td>" + (v === null ? "—" : v.toFixed(1)) + "</td>").join("") + "</tr>").join("") + "</tbody></table>";
}

function draw(plot, data) {
  const hours = data.visits_h;
  const delivery = chosen(plot, "tau");
  const series = data.series[delivery ? delivery.dataset.tau : "4"];
  if (plot.dataset.view === "course") {
    const button = chosen(plot, "field");
    const field = button.dataset.field;
    const title = button.textContent + " as a percentage of control by hour";
    chart(plot, {
      title, unit: "Hours", start: 0, end: 240, ticks: [0, 24, 48, 72, 96, 120, 144, 168, 240], floor: 30,
      marks: [[data.correction_from_h, "correction"]],
      lines: arms.map(([arm, label, color, dash]) => ({label, color, dash, at: hours, values: series[arm][field]})),
      head: ["Hours"].concat(arms.map(a => a[1])), caption: title,
      rows: hours.map((t, i) => [t].concat(arms.map(a => series[a[0]][field][i])))
    });
    return;
  }
  const halo = data.halo;
  const model = hours.map((t, i) => [t / 24, series.KD.terminal_protein[i]]);
  const title = "UNC13A protein as a percentage of the start by day";
  chart(plot, {
    title, unit: "Day", start: 0, end: 10, ticks: [0, 2, 4, 6, 8, 10], floor: 0, marks: [],
    lines: [
      {label: "Simulation · terminal UNC13A, no correction", color: "#106755", dash: "none",
       at: model.map(v => v[0]), values: model.map(v => v[1])},
      {label: "Keuss et al. · Fig. 1f, mean of two replicates", color: "#a3215b", dash: "none", points: true,
       at: halo.days, values: halo.UNC13A_protein_pct}
    ],
    head: ["Day", "Simulation", "Keuss et al."],
    caption: title + ". A dash marks a day without a value.",
    rows: [...new Set(model.map(v => v[0]).concat(halo.days))].sort((a, b) => a - b).map(day => {
      const m = model.find(v => v[0] === day), k = halo.days.indexOf(day);
      return [day, m ? m[1] : null, k < 0 ? null : halo.UNC13A_protein_pct[k]];
    })
  });
}

async function loadStudy() {
  const response = await fetch("study.json");
  if (!response.ok) throw new Error("Chart data unavailable");
  const data = await response.json();
  document.querySelectorAll(".plot").forEach(plot => {
    plot.querySelectorAll(".chooser").forEach(group => {
      const buttons = group.querySelectorAll("button");
      buttons.forEach(b => b.addEventListener("click", () => {
        buttons.forEach(a => a.setAttribute("aria-pressed", String(a === b)));
        draw(plot, data);
      }));
      group.hidden = false;
    });
    draw(plot, data);
    plot.querySelector("details").hidden = false;
    let width = plot.clientWidth;
    new ResizeObserver(() => {
      if (width !== plot.clientWidth) {
        width = plot.clientWidth;
        draw(plot, data);
      }
    }).observe(plot);
  });
}

loadStudy().catch(() => {
  for (const target of document.querySelectorAll(".graphic")) {
    target.innerHTML = '<p>Chart unavailable. <a href="#data">Open the data and figures</a>.</p>';
  }
});
