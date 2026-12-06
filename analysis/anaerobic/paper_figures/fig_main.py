"""Figures 1 and 3 of the manuscript, from the tables of r1_major3_attribution/results/repro.

fig1_sjoberg: growth rate and production rates of the batch cultures used during
curation (Sjoberg et al. 2024), measured and predicted by Yeast9.0.2 with the
original and the updated anaerobic constraints and by Yeast9.1.2 with the
updated constraints.
fig3_predictions: predicted against measured growth rates of the chemostat cultures
(A, B) and fluxes of the 13C and physiological studies, relative to the glucose
uptake rate (C, D), for Yeast9.0.2 with the original constraints (A, C) and
Yeast9.1.2 with the updated constraints (B, D).

Reads repro/ in ANAEROBIC_RESULTS (the committed copy in
r1_major3_attribution/results/repro if that folder does not exist) and writes
figures/fig1_sjoberg.{pdf,png} and figures/fig3_predictions.{pdf,png} next to it
(paper_figures/results/figures for the committed copy).
Usage: python fig_main.py [--no-stats]
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from matplotlib.ticker import AutoMinorLocator

STUDY = Path(__file__).resolve().parents[1]
R = Path(os.environ.get("ANAEROBIC_RESULTS", STUDY / "results"))
if (R / "repro").is_dir():
    REPRO, OUT = R / "repro", R / "figures"
else:
    REPRO, OUT = STUDY / "r1_major3_attribution" / "results" / "repro", STUDY / "paper_figures" / "results" / "figures"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
})
INK = "#262626"
AXIS = "#6e6e6e"
FRAME = "#9a9a9a"
CM = 1 / 2.54


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def figure1() -> None:
    rows = read(REPRO / "fig1_sjoberg.tsv")
    cols = [  # variant, source, version, constraints, face colour
        ("v902_old", "Model", "9.0.2", "Original", "#c5e8c0"),
        ("v902_new", "Model", "9.0.2", "Updated", "#84cc89"),
        ("vdev_new", "Model", "9.1.2", "Updated", "#279a57"),
        (None, "Experiment", "n/a", "n/a", "#8886c0"),
    ]
    panels = [  # quantity, y label, y limit, ticks, top and bottom of the panel in the 1333 x 2000 layout
        ("growth", "Specific growth rate\n(h$^{-1}$)", 0.65, [0, 0.2, 0.4, 0.6], (8, 405)),
        ("glycerol", "Glycerol flux\n(mmol gDW$^{-1}$ h$^{-1}$)", 5.4, [0, 2, 4], (443, 843)),
        ("ethanol", "Ethanol flux\n(mmol gDW$^{-1}$ h$^{-1}$)", 45.6, [0, 20, 40], (873, 1272)),
        ("CO2", "CO$_2$ flux\n(mmol gDW$^{-1}$ h$^{-1}$)", 54.8, [0, 20, 40], (1308, 1705)),
    ]
    lookup = {(r["variant"], r["quantity"]): r for r in rows}
    exp = {q: lookup[("vdev_new", q)] for q, *_ in panels}

    w_px, h_px = 1333, 2000
    fig = plt.figure(figsize=(8.49 * CM, 12.82 * CM))
    left, right = 235 / w_px, 1315 / w_px
    spacing = 233.0  # pixels between bar centres; the first bar is centred at pixel 422
    xlim = ((235 - 422) / spacing, (1315 - 422) / spacing)
    for q, ylabel, ylim, ticks, (top, bottom) in panels:
        ax = fig.add_axes([left, 1 - bottom / h_px, right - left, (bottom - top) / h_px])
        for i, (variant, _, _, _, colour) in enumerate(cols):
            if variant is None:
                value, err = float(exp[q]["measured"]), float(exp[q]["sd"])
            else:
                value, err = float(lookup[(variant, q)]["simulated"]), None
            ax.bar(i, value, width=0.82, color=colour, edgecolor="#3a3a3a", linewidth=0.6,
                   yerr=err, error_kw={"ecolor": "black", "elinewidth": 0.8, "capsize": 4.5, "capthick": 0.8})
        ax.set_xlim(*xlim)
        ax.set_ylim(0, ylim)
        ax.set_yticks(ticks)
        ax.set_yticklabels([f"{t:g}" for t in ticks], fontsize=7, color=INK)
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.set_xticks([])
        ax.tick_params(axis="y", which="both", color=FRAME, direction="out", length=2.5)
        ax.tick_params(axis="y", which="minor", length=1.5)
        for spine in ax.spines.values():
            spine.set_color(FRAME)
        ax.set_ylabel(ylabel, fontsize=7, color=INK, linespacing=1.1)
        ax.yaxis.set_label_coords(-0.108, 0.5)

    table = fig.add_axes([0, 0, 1, 1], facecolor="none")
    table.set_xlim(0, w_px)
    table.set_ylim(h_px, 0)
    table.axis("off")
    rows_y = [1735, 1800, 1868, 1980]
    col_x = [305 + k * (1242 - 305) / 4 for k in range(5)]
    labels = ["Source", "Version", "Anaerobic\nconstraints"]
    for r in range(3):
        y0, y1 = rows_y[r], rows_y[r + 1]
        table.add_patch(Rectangle((8, y0), col_x[0] - 8, y1 - y0, fill=False, edgecolor="black", linewidth=0.7))
        table.text(26, (y0 + y1) / 2, labels[r], fontsize=7, fontweight="bold", va="center", ha="left", color=INK, linespacing=1.1)
        for c in range(4):
            table.add_patch(Rectangle((col_x[c], y0), col_x[c + 1] - col_x[c], y1 - y0, fill=False, edgecolor="black", linewidth=0.7))
            table.text((col_x[c] + col_x[c + 1]) / 2, (y0 + y1) / 2, cols[c][1 + r], fontsize=7, va="center", ha="center", color=INK)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig1_sjoberg.{ext}", dpi=600)
    plt.close(fig)


def figure3(stats: bool) -> None:
    growth = read(REPRO / "fig3ab_points.tsv")
    flux = read(REPRO / "fig3cd_points.tsv")
    gsum = {r["variant"]: r for r in read(REPRO / "fig3ab_summary.tsv")}
    fsum = {r["variant"]: r for r in read(REPRO / "fig3cd_summary.tsv")}
    series_g = [  # condition, marker, face colour, marker size
        ("C-limited aerobic", "o", "#c3a5cd", 5.6),
        ("C-limited anaerobic", "s", "#e6dbec", 6.8),
        ("N-limited aerobic", "^", "#c8e2c4", 4.6),
        ("N-limited anaerobic", "p", "#7dcda5", 6.0),
    ]
    series_f = [
        ("Celton2012", "v", "#c2a46a", 4.6),
        ("Jouhten2008", "<", "#d3bd7c", 4.6),
        ("Nissen01", "o", "#bdd59d", 5.2),
        ("Nissen02", "h", "#eba0c5", 5.4),
        ("Nissen03", "s", "#c6c5e0", 5.6),
        ("Nissen04", "p", "#e8b88f", 5.6),
        ("Wasylenko2014", "^", "#5cc9ad", 4.6),
    ]
    panels = {"A": ("v902_old", growth, "condition", series_g, gsum), "B": ("vdev_new", growth, "condition", series_g, gsum),
              "C": ("v902_old", flux, "dataset", series_f, fsum), "D": ("vdev_new", flux, "dataset", series_f, fsum)}

    fig = plt.figure(figsize=(15.32 * CM, 15.28 * CM))
    pos = {"A": (0.0663, 0.5532), "B": (0.5626, 0.5532), "C": (0.0663, 0.0520), "D": (0.5626, 0.0520)}
    size = 0.4073
    for letter, (variant, rows, key, series, summary) in panels.items():
        ax = fig.add_axes([*pos[letter], size, size])
        is_growth = key == "condition"
        lim = 0.6 if is_growth else 210
        ax.plot([0, lim], [0, lim], linestyle=(0, (7, 5)), color="#8c8c8c", linewidth=0.8, zorder=1)
        for name, marker, colour, ms in series:
            pts = [(float(r["measured"]), float(r["simulated"])) for r in rows if r["variant"] == variant and r[key] == name]
            ax.plot(*zip(*pts), linestyle="none", marker=marker, markersize=ms, markerfacecolor=to_rgba(colour, 0.9),
                    markeredgecolor="#2e2e2e", markeredgewidth=0.45, label=name, zorder=3)
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        if is_growth:
            ticks = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
            ax.set_xlabel("Experimental growth rate (h$^{-1}$)", fontsize=7, color=INK, labelpad=3)
            ax.set_ylabel("Predicted growth rate (h$^{-1}$)", fontsize=7, color=INK, labelpad=3)
        else:
            ticks = [0, 50, 100, 150, 200]
            ax.set_xlabel("Experimental flux (% of glucose uptake)", fontsize=7, color=INK, labelpad=3)
            ax.set_ylabel("Predicted flux (% of glucose uptake)", fontsize=7, color=INK, labelpad=3)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_ticks(ticks)
            axis.set_ticklabels([f"{t:g}" for t in ticks])
        ax.tick_params(labelsize=7, colors=AXIS, labelcolor=INK, direction="out", length=2.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(AXIS)
        ax.legend(loc="upper left", bbox_to_anchor=(0.075, 1.0), borderaxespad=0, fontsize=7, frameon=True, fancybox=False,
                  edgecolor="#8a8a8a", facecolor="white", framealpha=1, handletextpad=0.5, labelspacing=0.5, borderpad=0.55,
                  handlelength=1.2).get_frame().set_linewidth(0.7)
        if stats:
            s = summary[variant]
            text = f"R$^2$ = {float(s['R2_identity']):.{2 if is_growth else 3}f}\nMRE = {float(s['MRE']):.2f}"
            ax.text(0.97, 0.15 if is_growth else 0.66, text, transform=ax.transAxes, fontsize=7, color=INK, ha="right",
                    va="bottom" if is_growth else "top", linespacing=1.3)
        if not is_growth:
            ax.add_patch(Rectangle((0, 0), 25, 25, fill=False, edgecolor=AXIS, linewidth=0.7, zorder=2))
            inset = ax.inset_axes([0.61, 0.08, 0.43, 0.43])
            inset.plot([0, 25], [0, 25], linestyle=(0, (7, 5)), color="#8c8c8c", linewidth=0.8, zorder=1)
            for name, marker, colour, ms in series:
                pts = [(float(r["measured"]), float(r["simulated"])) for r in rows if r["variant"] == variant and r[key] == name]
                inset.plot(*zip(*pts), linestyle="none", marker=marker, markersize=ms, markerfacecolor=to_rgba(colour, 0.9),
                           markeredgecolor="#2e2e2e", markeredgewidth=0.45, zorder=3)
            inset.set_xlim(0, 25)
            inset.set_ylim(0, 25)
            inset.set_xticks([0, 10, 20])
            inset.set_yticks([0, 10, 20])
            inset.tick_params(labelsize=7, colors=AXIS, labelcolor=INK, direction="out", length=2.5)
            for spine in inset.spines.values():
                spine.set_color(AXIS)
        fig.text(pos[letter][0] - 0.0663, pos[letter][1] + size + (0.004 if letter in "AB" else 0.014),
                 letter, fontsize=11, fontweight="bold", color="black", ha="left", va="bottom")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig3_predictions.{ext}", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--no-stats", action="store_true", help="leave R2 and the mean relative error out of Figure 3")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    figure1()
    figure3(stats=not args.no_stats)
    print(f"written to {OUT}")
