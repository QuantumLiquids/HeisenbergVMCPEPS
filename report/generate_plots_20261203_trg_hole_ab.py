#!/usr/bin/env python3
"""A/B of the TRG hole method in PBC Heisenberg VMC (2026-12-02/03, susphy).

Arm A: frozen-split TRG holes (default). Arm B: holes through the truncated SVD
(TRGHoleMethod=SVDDerivative). Same start state, settings and binary per system.

Panel (a): 16x16 J2=0 D=8, TRGDmax=16 (randomized split), SR lr 0.1, 1320 samples,
continuing 20261119_8x8tiled_sr_trgfix (its 60 steps shown at negative iterations).
Panel (b): 8x8 J2=0 D=8, TRGDmax=8 (exact split), SR lr 0.1, 4800 samples, from the
converged Dc=16 state; right of the trajectories, the final states re-measured
with mc_measure at Dc=8 (28000 samples each).

Data: report/data/20261203_trg_hole_ab_trajectories.csv
"""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "20261203_trg_hole_ab_trajectories.csv"
OUT = HERE / "figures" / "fig_20261203_trg_hole_ab.png"

SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT2 = "#52514e"
GRID = "#e4e3df"
COLOR = {"frozen": "#2a78d6", "svdderiv": "#eb6834", "preceding_20261119": "#9a9993"}
LABEL = {"frozen": "A: frozen-split holes", "svdderiv": "B: SVD-derivative holes",
         "preceding_20261119": "preceding run (frozen, exact split)"}

# Independent re-measurement of the 8x8 final states at Dc=8 (mc_measure, 28000 samples).
MEASURED_8x8_DC8 = {"frozen": (-0.6734447, 1.30e-5), "svdderiv": (-0.6734557, 1.28e-5)}
QMC_16 = -0.669976


def load():
    series = defaultdict(list)
    with open(DATA) as f:
        for row in csv.DictReader(f):
            series[(row["system"], row["arm"])].append(
                (int(row["iter"]), float(row["E_per_site"]), float(row["err_per_site"])))
    return {k: np.array(sorted(v)) for k, v in series.items()}


def running_mean(y, w=5):
    out = np.full_like(y, np.nan)
    for i in range(len(y)):
        lo = max(0, i - w + 1)
        out[i] = y[lo:i + 1].mean()
    return out


def style(ax):
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, linewidth=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT2)
    ax.tick_params(colors=TEXT2, labelsize=9)
    ax.yaxis.label.set_color(TEXT)
    ax.xaxis.label.set_color(TEXT)


def plot_arm(ax, data, arm, offset=0.0):
    it, e, s = data[:, 0], data[:, 1], data[:, 2]
    c = COLOR[arm]
    ax.errorbar(it + offset, e, yerr=s, fmt="o", ms=3.5, color=c, alpha=0.45,
                elinewidth=0.8, capsize=0, zorder=2)
    ax.plot(it + offset, running_mean(e), color=c, linewidth=2.0, label=LABEL[arm], zorder=3)


def main():
    d = load()
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), facecolor=SURFACE,
                             gridspec_kw={"width_ratios": [1.45, 1]})

    # (a) 16x16
    ax = axes[0]
    style(ax)
    plot_arm(ax, d[("16x16", "preceding_20261119")], "preceding_20261119")
    plot_arm(ax, d[("16x16", "frozen")], "frozen", -0.12)
    plot_arm(ax, d[("16x16", "svdderiv")], "svdderiv", 0.12)
    ax.axvline(-0.5, color=TEXT2, linewidth=1.0, linestyle="--", zorder=1)
    ax.text(0.5, ax.get_ylim()[1], " A/B start", color=TEXT2, fontsize=9, va="top")
    ax.set_title("(a) 16x16 J2=0 D=8, TRGDmax=16", color=TEXT, fontsize=11, loc="left")
    ax.set_xlabel("SR iteration")
    ax.set_ylabel("E / N  (lines: 5-iteration running mean)")
    for arm, dy in (("frozen", 2.2e-5), ("svdderiv", -2.2e-5)):
        x = d[("16x16", arm)]
        late = x[x[:, 0] >= 15][:, 1]
        ax.text(x[-1, 0] + 1.0, running_mean(x[:, 1])[-1] + dy, f"{late.mean():.6f}",
                color=TEXT, fontsize=8.5, va="center")
    ax.text(0.01, 0.02, f"QMC {QMC_16} lies {abs(QMC_16 + 0.66974) * 1e4:.1f}e-4 below (off scale); "
            "labels: mean of iterations >= 15",
            transform=ax.transAxes, color=TEXT2, fontsize=8)
    ax.set_xlim(-62, 36)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.06), fontsize=8.5, frameon=False,
              labelcolor=TEXT)

    # (b) 8x8, Dc=8
    ax = axes[1]
    style(ax)
    for arm, off in (("frozen", -0.12), ("svdderiv", 0.12)):
        plot_arm(ax, d[("8x8_dc8", arm)], arm, off)
    for arm, xpos in (("frozen", 43.0), ("svdderiv", 44.2)):
        e, s = MEASURED_8x8_DC8[arm]
        ax.errorbar([xpos], [e], yerr=[s], fmt="D", ms=6, color=COLOR[arm], elinewidth=1.4,
                    capsize=3, zorder=4)
    ax.axvline(41.5, color=TEXT2, linewidth=1.0, linestyle=":", zorder=1)
    ax.text(42.0, ax.get_ylim()[1], "final state,\nmc_measure\n(28000 samples)", color=TEXT2,
            fontsize=8, va="top")
    ax.set_title("(b) 8x8 J2=0 D=8, TRGDmax=8", color=TEXT, fontsize=11, loc="left")
    ax.set_xlabel("SR iteration")
    ax.set_xlim(-1, 48)
    ax.legend(loc="upper right", fontsize=8.5, frameon=False, labelcolor=TEXT,
              bbox_to_anchor=(0.86, 1.0))

    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=160, facecolor=SURFACE)
    print(OUT)


if __name__ == "__main__":
    main()
