"use strict";

const seriesColors = ["#106755", "#2b4aa0", "#a3215b", "#6c4b22", "#5e4385"];
const patterns = ["none", "10 4", "4 3", "2 4", "12 3 2 3"];
const timeLabels = {
  STMN2_mRNA: ["Model mRNA", "Full-length RNA · Fig. 1A", "The model uses a same-age control. Experimental marks read from the printed RNA graph are approximate."],
  STMN2_body_proxy: ["Cell body proxy", "Lysate protein · Fig. 1A", "Lysate includes material beyond the soma. Its signal and the modeled cell body proxy have different scopes."],
  intact_TDP_U_plus_P: ["Soluble intact pool", "Whole-cell stain · Fig. 1D", "Whole-cell staining and soluble intact TDP-43 are different measurements. Neither is a direct measure of nuclear activity."]
};

function selectSeries(data, view, field) {
  if (view === "time") {
    const [label, observed, note] = timeLabels[field];
    const tdp = field === "intact_TDP_U_plus_P";
    const readings = tdp ? data.fig1D : data.fig1A;
    const col = field === "STMN2_body_proxy" ? 1 : 0;
    const values = data.daily.production[field];
    return {start: 0, end: 30, interval: 5, note, lines: [
      {label, values}, {label: observed, points: true, values: values.map((_,i) => readings[i]?.[col] ?? null)}
    ]};
  }
  const split = view === "paths";
  const arms = split ? ["restore_both", "restore_transport", "restore_production", "restore_neither"]
                     : ["isolated_0.94", "isolated_0.85", "isolated_0.5", "isolated_0.25", "isolated_0.0"];
  const labels = split ? ["Both", "Delivery", "Production", "Neither"] : ["94%", "85%", "50%", "25%", "0%"];
  return {start: 14, end: split ? 28 : 42, interval: split ? 2 : 4,
          lines: arms.map((arm,i) => ({label: labels[i], values: data.daily[arm][field]}))};
}

function draw(plot, data) {
  const view = plot.dataset.view;
  const active = plot.querySelector('[aria-pressed="true"]');
  const {start, end, interval, lines, note} = selectSeries(data, view, active.dataset.field);
  const graphic = plot.querySelector(".graphic");
  const w = Math.max(270, Math.round(plot.clientWidth));
  const h = Math.max(244, Math.min(320, w*.56));
  const x = d => 45+(w-62)*(d-start)/(end-start);
  const y = v => h-48-(h-68)*v/100;
  const legend = [], ink = [], table = [];
  const title = active.textContent+" as a percentage by day";
  for (const tick of [0,25,50,75,100]) {
    ink.push('<path d="M45 '+y(tick)+'H'+(w-17)+'" stroke="#d8ccc5"/>',
             '<text x="39" y="'+(y(tick)+4)+'" text-anchor="end">'+tick+'%</text>');
  }
  for (let d=start; d<=end; d++) {
    if ((d-start)%interval === 0) ink.push('<text x="'+x(d)+'" y="'+(h-27)+'">'+d+'</text>');
    table.push('<tr><th scope="row">'+d+'</th>'+lines.map(s =>
      '<td>'+(s.values[d] === null ? "—" : s.values[d].toFixed(s.points ? 0 : 2))+'</td>').join("")+'</tr>');
  }
  ink.push('<text x="'+(w/2+10)+'" y="'+(h-4)+'">Day</text>');
  lines.forEach(({label, points, values},i) => {
    const color = points ? "#a3215b" : seriesColors[i];
    const stroke = 'stroke="'+color+'" stroke-width="2.8" stroke-dasharray="'+patterns[i]+'" fill="none"';
    const dot = (a,b) => '<circle cx="'+a+'" cy="'+b+'" r="5" fill="'+color+'" stroke="#fcf8f4" stroke-width="1.4"/>';
    legend.push('<span><svg width="24" height="14" aria-hidden="true">'+(points ? dot(12,7) :
      '<path d="M0 7h24" '+stroke+'/>')+'</svg>'+label+'</span>');
    const path = [];
    for (let d=start; d<=end; d++) {
      if (values[d] === null) continue;
      if (points) ink.push(dot(x(d),y(values[d])));
      else path.push(x(d)+","+y(values[d]));
    }
    if (!points) ink.push('<polyline points="'+path.join(" ")+'" '+stroke+'/>');
  });
  graphic.innerHTML = '<div class="legend">'+legend.join("")+'</div><svg role="img" aria-label="'+title+
    '" viewBox="0 0 '+w+' '+h+'" fill="#524652" text-anchor="middle" font-size="12">'+ink.join("")+'</svg>'+
    (note ? '<p class="fine">'+note+'</p>' : "");
  plot.querySelector(".scroller").innerHTML = '<table><caption>'+title+(view === "time" ? ". A dash marks an unavailable value." : "")+
    '</caption><thead><tr><th>Day</th>'+lines.map(s => '<th scope="col">'+s.label+'</th>').join("")+
    '</tr></thead><tbody>'+table.join("")+'</tbody></table>';
}

async function loadStudy() {
  const response = await fetch("study.json");
  if (!response.ok) throw new Error("Chart data unavailable");
  const data = await response.json();
  document.querySelectorAll(".plot").forEach(plot => {
    const buttons = plot.querySelectorAll("button");
    buttons.forEach(b => b.addEventListener("click", () => {
      buttons.forEach(a => a.setAttribute("aria-pressed", String(a === b)));
      draw(plot, data);
    }));
    draw(plot, data);
    plot.querySelector(".chooser").hidden = false;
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
