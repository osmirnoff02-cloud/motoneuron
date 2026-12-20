// The visible results table is also the source for the interactive figure.
const controls = document.querySelector(".stimuli");
const rows = document.querySelectorAll("#times tbody tr");
const bars = document.querySelectorAll(".bar-row");
const inputs = ["GABA at 20 Hz for 10 s", "Glycine at 50 Hz for 10 s", "Current step of +100 pA for 60 s"];
function showStimulus(button) {
  const index = Number(button.dataset.arm);
  for (const option of controls.querySelectorAll("button")) {
    option.setAttribute("aria-pressed", String(option === button));
  }
  document.querySelector("#protocol").textContent = inputs[index] + ". Rows show tonic GABA conductance.";
  rows.forEach((row, i) => {
    const seconds = row.cells[2 + index].textContent;
    const censored = seconds.startsWith(">");
    const segment = bars[i].querySelector("i");
    segment.classList.toggle("beyond", censored);
    segment.style.width = censored ? "100%" : (100 * Number(seconds) / 120) + "%";
    bars[i].querySelector("b").textContent = seconds + " s";
  });
}
for (const option of controls.querySelectorAll("button")) {
  option.addEventListener("click", () => showStimulus(option));
}
showStimulus(controls.querySelector("button"));
controls.hidden = false;
