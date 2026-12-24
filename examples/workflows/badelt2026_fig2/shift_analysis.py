#!/usr/bin/env python3
"""Plot the shift analysis of ff-explore (built with the feature
ff_kinetics/shift_analysis): one panel each for the three-way (tw) and the
four-way (fw) shifts, the second energy of each shift against the first,
colored by the kind of rearrangement.

Input, one shift per line (energies in 10 cal/mol, as ff-explore prints
them; lines with fewer fields are skipped):

    <tw|fw> <dE> <max dE> <barrier> <kind>

dE is the energy change of the shift, max dE the larger change of the two
loops, barrier the larger of 0, dE and max dE (not plotted). Needs numpy
and matplotlib.

    cat dld1_lm1_d12.se | python shift_analysis.py -o dld1_de12.png
"""

import argparse
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np

COLORS = {
    "add_stack": "steelblue",
    "del_stack": "darkorange",
    "neutral_2s": "deeppink",
    "neutral_1s": "teal",
    "neutral_trans": "deeppink",
    "neutral_cis": "teal",
    "other": "lightgrey",
}
LIMITS = (-10, 15)  # kcal/mol, both axes


def load(source):
    """The shifts by type (tw, fw): (dE, max dE, kind) in kcal/mol."""
    rows = defaultdict(list)
    for line in source:
        parts = line.split()
        if len(parts) < 5:
            continue
        rows[parts[0]].append((float(parts[1]) / 100, float(parts[2]) / 100, parts[4]))
    return rows


def panel(ax, rows, xlabel, ylabel, title):
    """One scatter plot, other kinds first (underneath)."""
    kinds = sorted({kind for _, _, kind in rows}, key=lambda k: (k != "other", k))
    for kind in kinds:
        x = np.array([r[0] for r in rows if r[2] == kind])
        y = np.array([r[1] for r in rows if r[2] == kind])
        ax.scatter(x, y, alpha=0.6, edgecolors="white", linewidths=0.4, s=40,
                   color=COLORS.get(kind, "lightgrey"), zorder=3, label=kind)
    pad = (LIMITS[1] - LIMITS[0]) * 0.05
    lims = (LIMITS[0] - pad, LIMITS[1] + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.plot(lims, lims, color="grey", linewidth=1.0, linestyle="--", zorder=1, label="y = x")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(f"{title}  (n={len(rows)})")
    ax.grid(True, linestyle=":", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    ax.legend(fontsize=8, loc="lower right")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", nargs="?", default=None, help="input file (default: stdin)")
    parser.add_argument("-o", "--output", default=None, help="image file (default: show)")
    parser.add_argument("--xlabel", default="dE [kcal/mol]")
    parser.add_argument("--ylabel", default="max dE [kcal/mol]")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    if args.input is None:
        rows = load(sys.stdin)
    else:
        with open(args.input) as f:
            rows = load(f)

    fig, axes = plt.subplots(2, 1, figsize=(4.5, 7.5))
    fig.suptitle(args.title, fontsize=13, y=0.99)
    panel(axes[0], rows["tw"], args.xlabel, args.ylabel, "three-way shift evaluation")
    panel(axes[1], rows["fw"], args.xlabel, args.ylabel, "four-way shift evaluation")
    fig.tight_layout()
    if args.output:
        fig.savefig(args.output, dpi=150)
        print(f"Saved: {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
