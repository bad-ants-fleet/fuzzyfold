#!/usr/bin/env python3
"""Wall-clock runtimes of simulations on the nested benchmark sets.

Each configuration is one call of a simulator, run once per structure of
the set random_structures_len_<L>.na (benchmarks/data, the length in four
digits), from that structure, for a simulated time T. Every combination of
configuration, T and L is written to its own file,
runtimes/<configuration>/t<T>_len<L>.csv, once all its runs are done:
running a combination again replaces its file, and combinations can run
in parallel (e.g. one process each, to keep the machine under constant
load). runtime_benchmark_plotting.py plots them.

    python benchmarks/runtime_benchmark.py ff --t-end 1000 --lengths 250
    python benchmarks/runtime_benchmark.py ff kinfold --t-end 10 100 --lengths 50 100

Configurations: ff (fuzzyfold with the model of ViennaRNA, the landscape
of Kinfold), ff_3w, ff_4w, ff_shifts (with shift moves), ff_default (the
default model), ff_cotr (co-transcriptional) and kinfold. Every row of a
result has the command line and the version of the program. The programs
must be in the PATH. Times are in units of 1/k0 (k0 = 1, the unit of
Kinfold).
"""

import argparse
import csv
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"

# fuzzyfold with the model of ViennaRNA (Turner 2004, dangles on both
# sides), the landscape of Kinfold.
FF = "ff-trajectory --k0 1 --model viennarna --rna turner2004 --silent"

# Each configuration: the call with {t} for the simulated time, and
# whether the input is the sequence only (co-transcriptional, from the
# first base) or the sequence and the start structure.
CONFIGURATIONS = {
    "ff": (FF + " --t-end {t}", False),
    "ff_3w": (FF + " --k3ws 1 --t-end {t}", False),
    "ff_4w": (FF + " --k4ws 1 --t-end {t}", False),
    "ff_shifts": (FF + " --k3ws 1 --k4ws 1 --t-end {t}", False),
    "ff_default": ("ff-trajectory --k0 1 --silent --t-end {t}", False),
    "ff_cotr": (FF + " --t-ext {t} --t-end {t}", True),
    # Kinfold flags switch its defaults off: --fpt no stop at the first
    # passage, --logML a linear multiloop, --met the Metropolis rule
    # instead of Kawasaki, --noShift no shift moves.
    "kinfold": ("Kinfold --noShift --fpt --met --time {t} --start --logML --silent", False),
}


def records(length):
    """(sequence, structure) of each entry of a benchmark set."""
    lines = (DATA / f"random_structures_len_{length:04}.na").read_text().splitlines()
    return [(lines[k + 1], lines[k + 2]) for k in range(0, len(lines), 3)]


def version(program):
    try:
        out = subprocess.run([program, "--version"], capture_output=True, text=True, timeout=10)
        return (out.stdout or out.stderr).strip().splitlines()[0]
    except (OSError, IndexError, subprocess.TimeoutExpired):
        return "unknown"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("configurations", nargs="+", choices=CONFIGURATIONS)
    parser.add_argument("--t-end", nargs="+", type=float, required=True, help="simulated times")
    parser.add_argument("--lengths", nargs="+", type=int, default=[50, 100, 250, 500, 1000])
    parser.add_argument("--limit", type=int, help="only the first structures of each set")
    parser.add_argument("--out", type=Path, default=Path("runtimes"), help="directory of the results")
    args = parser.parse_args()

    for name in args.configurations:
        call, sequence_only = CONFIGURATIONS[name]
        program_version = version(call.split()[0])
        for t_end in args.t_end:
            command = call.format(t=f"{t_end:g}")
            for length in args.lengths:
                entries = records(length)[:args.limit]
                print(f"{name}: {command} on {len(entries)} structures of length {length}", file=sys.stderr)
                rows = []
                for index, (seq, structure) in enumerate(entries, 1):
                    stdin = seq + "\n" if sequence_only else f"{seq}\n{structure}\n"
                    start = time.perf_counter()
                    subprocess.run(shlex.split(command), input=stdin, text=True,
                                   stdout=subprocess.DEVNULL, check=True)
                    seconds = time.perf_counter() - start
                    rows.append([name, command, program_version, t_end, length, index, f"{seconds:.6f}"])
                # Written whole, under its final name only when complete.
                path = args.out / name / f"t{t_end:g}_len{length}.csv"
                path.parent.mkdir(parents=True, exist_ok=True)
                partial = path.with_suffix(f".{os.getpid()}.part")
                with partial.open("w", newline="") as f:
                    out = csv.writer(f)
                    out.writerow(["configuration", "command", "version", "t_end", "length", "index", "seconds"])
                    out.writerows(rows)
                partial.replace(path)
                print(f"Wrote {path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
