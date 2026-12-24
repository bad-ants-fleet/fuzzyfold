#!/usr/bin/env python3
"""The macrostate occupancies of many trajectories (.tln, .nxy, .svg).

The same as ff-timecourse, with the fuzzyfold Python package. An existing
<output>.tln is extended with the new simulations.

    python ff_timecourse.py --macrostates dld1*.ms --t-end 1 -n 100 -o dld1_lm3_t1 dld1_lm3.na

Requires fuzzyfold with matplotlib: pip install "fuzzyfold[plot]"
"""

import sys
import argparse
from pathlib import Path

import fuzzyfold as ff
from fuzzyfold.plotting import plot_timecourse


def read_input(handle):
    """Header (or None), sequence and start structure of the first record."""
    lines = [l.strip() for l in handle if l.strip()]
    header = lines.pop(0)[1:].strip() if lines and lines[0].startswith(">") else None
    if len(lines) < 2:
        sys.exit("Expected a sequence and a structure.")
    return header, lines[0], lines[1].split()[0]


def output_times(args, num_ext):
    """t_sep and the output times, as ff-timecourse chooses them."""
    if args.t_ext is not None and num_ext == 0:
        sys.exit("--t-ext is given, but the start structure has the length of the sequence")
    transcription = args.t_ext * num_ext if args.t_ext is not None else 0.0
    if args.t_ext is not None and args.t_sep is None:
        t_sep, t_lin = transcription, args.t_lin or num_ext
    else:
        t_sep, t_lin = args.t_sep or 1e-4, args.t_lin or 50
    return t_sep, ff.lin_log_times(t_sep, transcription + args.t_end, t_lin, args.t_log)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("input", nargs="?", default="-", help='input file, or "-" for stdin (default: -)')
    p.add_argument("-n", "--num-sims", type=int, default=1, help="(default: %(default)s)")
    p.add_argument("--macrostates", nargs="+", default=[], metavar="FILE")
    p.add_argument("-o", "--output", required=True, metavar="FILE")
    p.add_argument("-t", "--title")

    t = p.add_argument_group("Simulation parameters")
    t.add_argument("--t-ext", type=float, help="time per extension (co-transcriptional)")
    t.add_argument("--t-end", type=float, default=1.0, help="time at full length (default: %(default)s)")
    t.add_argument("--t-sep", type=float, help="end of the linear output times (default: 1e-4, or the end of transcription)")
    t.add_argument("--t-lin", type=int, help="number of linear output times (default: 50, or one per extension)")
    t.add_argument("--t-log", type=int, default=50, help="number of log output times (default: %(default)s)")

    e = p.add_argument_group("Energy model parameters")
    e.add_argument("--params", default="rna_extended", choices=["rna_extended", "rna_turner_2004", "dna"],
                   help="(default: %(default)s)")
    e.add_argument("--celsius", type=float, default=37.0, help="(default: %(default)s)")

    k = p.add_argument_group("Kinetic model parameters")
    k.add_argument("--k0", type=float, default=1e5, help="(default: %(default)s)")
    k.add_argument("--k3ws", type=float, default=0.0, help="(default: %(default)s)")
    k.add_argument("--k4ws", type=float, default=0.0, help="(default: %(default)s)")
    k.add_argument("--k-AtoI", dest="k_atoi", type=float, default=0.0, help="(default: %(default)s)")
    args = p.parse_args()

    if args.input == "-":
        header, sequence, start = read_input(sys.stdin)
    else:
        with open(args.input) as f:
            header, sequence, start = read_input(f)
    if header:
        print(header)
    print(sequence)

    num_ext = len(sequence) - len(start)
    t_sep, times = output_times(args, num_ext)

    sim = ff.Simulator(params=args.params, celsius=args.celsius, k0=args.k0,
                       k3ws=args.k3ws, k4ws=args.k4ws, k_atoi=args.k_atoi)
    tc = sim.simulate_timecourse(sequence, start=start, t_ext=args.t_ext, times=times,
                                 num_sims=args.num_sims, macrostates=args.macrostates)
    tc.t_sep = t_sep

    # If the .tln file exists, add to it.
    output = Path(args.output)
    tln = output.with_suffix(".tln")
    if tln.exists():
        print(f"Loading existing time course from: {tln}")
        tc = ff.Timecourse.read(tln, t_sep=t_sep, t_ext=args.t_ext,
                                seq_length=tc.seq_length, start_length=tc.start_length).merge(tc)

    tc.save(output.with_suffix(".nxy"))
    tc.save(tln)
    print(f"Wrote {output.with_suffix('.nxy')} and {tln}")

    n = tc.num_sims
    count = f"{n:_}" if n >= 10000 else str(n)
    title = args.title or f"ff-timecourse ({count} simulations)"
    plot_timecourse(tc, str(output.with_suffix(".svg")), title=title)
    print(f"Wrote {output.with_suffix('.svg')}")


if __name__ == "__main__":
    main()
