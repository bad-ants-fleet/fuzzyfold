#!/usr/bin/env python3
"""Generate the nested benchmark sets: random sequences (A, C, G, U at equal
frequencies), each with one structure sampled from its Boltzmann ensemble
(ViennaRNA at 37 C, dangles 2, as RNAsubopt -p 1), written to
data/random_structures_len_<length>.na (the length in four digits), 100
records per length by default.

Existing sets are kept: the tests and benchmarks of the crates use copies of
them. -f writes them again (with new random sequences).

Needs the ViennaRNA Python bindings (pip install ViennaRNA).

    python benchmarks/gen_random_structures.py [-f] [-n count] length...
"""

import argparse
import random
import sys
from pathlib import Path

import RNA

DATA = Path(__file__).resolve().parent / "data"


def sample(seq):
    """One structure of the Boltzmann ensemble of the sequence."""
    md = RNA.md()
    md.uniq_ML = 1  # needed for stochastic backtracking
    fc = RNA.fold_compound(seq, md)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    fc.pf()
    return fc.pbacktrack()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("lengths", nargs="+", type=int)
    parser.add_argument("-f", action="store_true", help="write existing sets again")
    parser.add_argument("-n", type=int, default=100, help="records per set")
    args = parser.parse_args()
    for length in args.lengths:
        path = DATA / f"random_structures_len_{length:04}.na"
        if path.exists() and not args.f:
            print(f"Kept {path} (exists; -f to write it again)")
            continue
        out = []
        for i in range(1, args.n + 1):
            seq = "".join(random.choice("ACGU") for _ in range(length))
            out.append(f">random_str_{i}\n{seq}\n{sample(seq)}\n")
        path.write_text("".join(out))
        print(f"Wrote {args.n} structures of length {length} to {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
