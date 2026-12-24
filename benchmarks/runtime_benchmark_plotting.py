#!/usr/bin/env python3
"""Plot runtimes against the simulated time, per sequence length.

Reads the results of runtime_benchmark.py: one directory per
configuration (runtimes/<configuration>), one panel each, with shared
axes. Per length: the mean (solid), the median (dashed), the interquartile
range (thick bar) and the range (dotted bar).

    python benchmarks/runtime_benchmark_plotting.py runtimes/ff runtimes/kinfold -o runtimes.svg

Needs pandas and matplotlib.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def summary(df):
    return (df.groupby(["length", "t_end"])["seconds"]
            .agg(mean="mean", median="median",
                 q1=lambda x: x.quantile(0.25), q3=lambda x: x.quantile(0.75),
                 min="min", max="max")
            .reset_index())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directories", nargs="+", type=Path)
    parser.add_argument("-o", "--output", default="runtimes.svg")
    args = parser.parse_args()

    fig, axes = plt.subplots(1, len(args.directories), figsize=(7 * len(args.directories), 5),
                             sharex=True, sharey=True, squeeze=False)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for ax, directory in zip(axes[0], args.directories):
        df = pd.concat(pd.read_csv(f) for f in sorted(directory.glob("t*_len*.csv")))
        lengths = sorted(df["length"].unique())
        for length, g in summary(df).groupby("length"):
            color = colors[lengths.index(length) % len(colors)]
            ax.plot(g["t_end"], g["mean"], color=color, marker="o", label=f"L={length} mean")
            ax.plot(g["t_end"], g["median"], color=color, linestyle="--", marker=".", label=f"L={length} median")
            ax.vlines(g["t_end"], g["q1"], g["q3"], color=color, linewidth=3)
            ax.vlines(g["t_end"], g["min"], g["max"], color=color, linewidth=1, linestyles=":")
        sizes = df.groupby(["length", "t_end"]).size()
        repeats = f"{sizes.min()}" if sizes.min() == sizes.max() else f"{sizes.min()}-{sizes.max()}"
        ax.set_title(f"{df['configuration'].iloc[0]} ({repeats} structures per point)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.grid(True, which="major", linestyle="-", linewidth=0.6, alpha=0.6)
        ax.grid(True, which="minor", linestyle=":", linewidth=0.4, alpha=0.4)
        ax.set_xlabel("Simulated time (1/k0)")
        ax.legend(ncol=2, fontsize=8)
    axes[0][0].set_ylabel("Wall-clock runtime (s)")
    fig.tight_layout()
    fig.savefig(args.output)
    print(f"Wrote {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
