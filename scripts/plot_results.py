"""Render the six-panel results figure from the archived scores."""

import argparse
import csv
import gzip
import itertools
import math
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

from common import ARTIFACTS, read_csv

METHODS = ("random", "farthest")
COLORS = ("#17649B", "#B75925")
MARKERS = ("o", "^")
LABELS = ("Stratified random", "Within-stratum farthest point")
SCOPE_LABELS = {
    "archive": "Complete archive",
    **{f"S{i:02d}": f"Site S{i:02d}" for i in range(1, 5)},
}


def read_draws():
    draws = defaultdict(list)
    with gzip.open(
        ARTIFACTS / "scores/draw_metrics.csv.gz", "rt", encoding="utf-8"
    ) as stream:
        for row in csv.DictReader(stream):
            if row["scenario"] == "full":
                draws[row["scope"], row["method"]].append(row)
    for rows in draws.values():
        rows.sort(key=lambda row: int(row["seed"]))
    return draws


def render(output):
    draws = read_draws()
    full = {
        r["scope"]: r
        for r in read_csv(ARTIFACTS / "scores/paired_contrasts.csv")
        if r["scenario"] == "full"
    }
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#677780",
            "axes.linewidth": 0.75,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 6.6))
    ymax = (
        math.ceil(
            max(100 * float(r["MAE"]) for rows in draws.values() for r in rows) * 2
        )
        / 2
    )
    for panel, ax, (scope, row) in zip("abcde", axes.flat, full.items()):
        draws_for_site = [draws[scope, method] for method in METHODS]
        all_x = [
            int(rec["discovered"])
            for rec in itertools.chain.from_iterable(draws_for_site)
        ]
        for rows, offset, marker, color in zip(
            draws_for_site, [-0.07, 0.07], MARKERS, COLORS
        ):
            x = [int(rec["discovered"]) + offset for rec in rows]
            y = [100 * float(rec["MAE"]) for rec in rows]
            ax.scatter(x, y, s=20, marker=marker, color=color, alpha=0.53, linewidths=0)
        lo, hi = min(all_x), max(all_x)
        ax.set_xlim(lo - 0.56, hi + 0.56)
        ax.set_xticks(range(lo, hi + 1, max(1, math.ceil((hi - lo + 1) / 7))))
        ax.set_ylim(0, ymax)
        ax.set_title(
            f"{panel}  {SCOPE_LABELS[scope]}  ·  {int(row['K']):,} windows",
            loc="left",
            fontsize=11,
            pad=19,
        )
        ax.text(
            0,
            1.025,
            f"Mean paired Δ  {float(row['species_delta']):+.2f} species   /   "
            f"{100 * float(row['MAE_delta']):+.2f} pp",
            transform=ax.transAxes,
            fontsize=8.4,
            color="#445463",
        )
        ax.set_xlabel("Species discovered")
        ax.set_ylabel("Mean absolute error (pp)")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax = axes.flat[-1]
    rnd, far = (draws["archive", m] for m in METHODS)
    if [r["seed"] for r in rnd] != [r["seed"] for r in far]:
        raise ValueError("Pairing mismatch")
    dx = np.array(
        [int(f["discovered"]) - int(r["discovered"]) for r, f in zip(rnd, far)]
    )
    dy = np.array([100 * (float(f["MAE"]) - float(r["MAE"])) for r, f in zip(rnd, far)])
    ax.axvline(0, color="#9BA9B4", lw=0.8, linestyle="--", zorder=0)
    ax.scatter(dx, dy, color="#5B5580", s=23, alpha=0.51, linewidths=0)
    ax.scatter(
        [dx.mean()],
        [dy.mean()],
        marker="D",
        facecolor="white",
        edgecolor="#29253C",
        s=60,
        zorder=4,
    )
    ax.set_title("f  Paired differences", loc="left", fontsize=11, pad=19)
    ax.text(
        0,
        1.025,
        "Complete archive · diamond marks the mean",
        transform=ax.transAxes,
        fontsize=8.4,
        color="#445463",
    )
    ax.set_xlabel("Difference in species discovered")
    ax.set_ylabel("Difference in mean error (pp)")
    ax.set_ylim(min(0, float(dy.min()) * 1.1), max(0, float(dy.max()) * 1.12))
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    for ax in axes.flat:
        ax.grid(axis="y", alpha=0.24)
        ax.set_axisbelow(True)
    fig.subplots_adjust(
        left=0.078, right=0.983, top=0.83, bottom=0.09, wspace=0.36, hspace=0.70
    )
    fig.text(
        0.078, 0.955, "Species discovery and occurrence error", fontsize=14, va="top"
    )
    handles = [
        Line2D(
            [0], [0], color=c, label=label, marker=m, linestyle="None", markersize=6.3
        )
        for label, c, m in zip(LABELS, COLORS, MARKERS)
    ]
    fig.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.987, 0.972),
        frameon=False,
        ncol=2,
    )
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / "budget_tradeoff.png", dpi=180)
    fig.savefig(
        output / "budget_tradeoff.pdf",
        metadata={
            "Title": "Species discovery and occurrence error",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    render(parser.parse_args().output)
