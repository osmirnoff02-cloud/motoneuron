"""Render the homepage figures using the pinned research environment."""

import argparse
import csv
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse, PathPatch
from matplotlib.path import Path as PlotPath
from matplotlib.ticker import PercentFormatter


PAPER = "#fffdf9"
INK = "#332635"
MUTED = "#605362"
ACCENT = "#963f27"
RESTORED = "#256658"
SOURCE = (
    Path(__file__).resolve().parents[1]
    / "experiments/tdp43-stmn2-recovery/results/courses.csv"
)


def curve(axes, points, *, color=ACCENT, width=2, fill="none"):
    codes = [PlotPath.MOVETO] + [PlotPath.CURVE4] * (len(points) - 1)
    axes.add_patch(PathPatch(
        PlotPath(points, codes), facecolor=fill, edgecolor=color,
        linewidth=width, capstyle="round", joinstyle="round",
    ))


def model_diagram(output, figure):
    axes = figure.add_axes((0, 0, 1, 1))
    axes.set(xlim=(0, 160), ylim=(0, 62), aspect="equal")
    axes.set_axis_off()

    # Branches are schematic and have no modeled lengths or diameters.
    for points in (
        [(51, 35), (45, 37), (38, 40), (33, 45), (29, 49), (25, 49), (19, 51)],
        [(33, 45), (33, 49), (34, 52), (30, 55)],
        [(45, 38), (44, 44), (47, 49), (46, 54)],
        [(47, 30), (39, 31), (33, 36), (22, 35), (17, 35), (14, 37), (9, 40)],
        [(26, 35), (20, 32), (18, 30), (12, 31)],
        [(43, 29), (36, 27), (32, 23), (25, 23), (20, 23), (17, 24), (12, 21)],
        [(30, 24), (30, 21), (27, 19), (23, 18)],
        [(50, 25), (45, 21), (41, 18), (34, 17)],
    ):
        curve(axes, points)

    axon = [(54, 29), (69, 28), (77, 34), (93, 33),
            (105, 32), (113, 26), (128, 30)]
    curve(axes, axon, width=8)
    curve(axes, axon, color="#e5a181", width=5.5)
    for points in (
        [(126, 30), (134, 31), (134, 37), (142, 41)],
        [(133, 34), (140, 35), (148, 34), (151, 38)],
        [(126, 30), (135, 32), (144, 28), (151, 29)],
        [(127, 30), (133, 29), (137, 24), (143, 21)],
    ):
        curve(axes, points, width=2.3)
        axes.add_patch(Ellipse(points[-1], 2.4, 2.1, facecolor=ACCENT))

    curve(axes, [
        (41, 31), (46, 35), (44, 42), (52, 40),
        (60, 39), (56, 35), (63, 31), (56, 30), (59, 24), (53, 23),
        (47, 21), (47, 26), (41, 31),
    ], fill="#e5a181")
    axes.add_patch(Ellipse((51, 32), 7.4, 7.9, angle=22,
                           facecolor="#9f5b69", edgecolor="#754151", linewidth=1.5))
    axes.add_patch(Ellipse((50.6, 32.7), 2.2, 2.1, facecolor="#f9c8b0"))

    for label, place, path in (
        ("Cell body", (59, 51), [(58, 49), (58, 44), (55, 39)]),
        ("Nucleus", (49, 9.5), [(49, 13), (49, 22), (51, 29)]),
        ("Neuronal process (axon)", (92, 48), [(92, 45), (92, 40), (92, 34)]),
        ("Terminal", (134, 9.5), [(134, 13), (134, 17), (141, 23)]),
    ):
        xs, ys = zip(*path)
        axes.plot(xs, ys, color="#78646d", linewidth=1)
        axes.plot(xs[-1], ys[-1], marker="o", markersize=3, color=INK)
        axes.text(*place, label, fontsize=14, fontweight="bold",
                  ha="center", va="center", color=INK)

    figure.savefig(output, pil_kwargs={"lossless": True})


def experiment_chart(output, figure):
    # Published protocol hours are relative to the 2528 h start state.
    # The website sets day zero at the start of the perturbation.
    start_hour = 24
    restore_hour = 192
    reduced, restored = {}, {}
    with SOURCE.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            hour = int(row["hours_after_2528h"])
            if row["branch"] == "loss50":
                reduced[hour] = float(row["stmn2_mrna"])
            elif row["branch"] == "return":
                restored[hour] = float(row["stmn2_mrna"])
    shared = {hour: value for hour, value in restored.items() if hour <= restore_hour}
    if shared != {hour: reduced[hour] for hour in range(start_hour, restore_hour + 1)}:
        raise ValueError("The published branches no longer share the first seven days.")
    if sorted(reduced) != list(range(start_hour, 673)) or sorted(restored) != list(range(start_hour, 529)):
        raise ValueError("Unexpected time coverage in the Experiment 03 reference.")

    axes = figure.add_axes((.16, .19, .81, .73), facecolor=PAPER)
    restoration_day = (restore_hour - start_hour) / 24
    axes.set(xlim=(0, 27), ylim=(.90, 1.034), xticks=(0, 7, 14, 21, 27),
             yticks=(.90, .95, 1.00))
    axes.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes.grid(axis="y", color="#e2d7d2", linewidth=.7)
    axes.axvline(restoration_day, color="#9d8b91", linewidth=.8)
    axes.text(restoration_day + .65, 1.019, "Production restored", color=INK, fontsize=10)
    # The input values are already divided by the control at each hour.
    axes.axhline(1, color=MUTED, linestyle=":", linewidth=1.8)
    for series, first_hour, color, linestyle in (
        (reduced, start_hour, ACCENT, "--"),
        (restored, restore_hour, RESTORED, "-"),
    ):
        points = sorted((hour, value) for hour, value in series.items() if hour >= first_hour)
        axes.plot([(hour - start_hour) / 24 for hour, _ in points],
                  [value for _, value in points], color=color, linestyle=linestyle, linewidth=2)
    axes.spines[["top", "right"]].set_visible(False)
    axes.spines[["left", "bottom"]].set_color("#9d8b91")
    axes.tick_params(axis="both", colors=INK, labelsize=10, length=3)
    axes.set_xlabel("Simulated days since reduction started", color=INK, fontsize=10, labelpad=8)
    figure.savefig(output, pil_kwargs={"lossless": True})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New directory for the figures")
    output = parser.parse_args().output
    output.mkdir()

    diagram = Figure(figsize=(10, 3.875), dpi=160, facecolor=PAPER)
    chart = Figure(figsize=(5.2, 3.25), dpi=200, facecolor=PAPER)
    FigureCanvasAgg(diagram)
    FigureCanvasAgg(chart)
    model_diagram(output / "model-compartments.webp", diagram)
    experiment_chart(output / "experiment-03-stmn2.webp", chart)


if __name__ == "__main__":
    main()
