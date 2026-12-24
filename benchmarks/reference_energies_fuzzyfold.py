#!/usr/bin/env python3
"""Recorded energies of the pseudoknotted benchmark sets.

For each structure of random_pseudoknots_len_{0050,0100,0500,1000} in
data/, the energy of fuzzyfold's default model (Fuzzyfold, rna_extended,
37 C) in its four variants: one strand, four strands, circular, and four
strands with the third circular (the files without suffix, _four, _circ,
_four_circ), in units of 10 cal/mol. The regression test tests/pseudoknot_energies.rs of
ff_energy compares with them; record them again after an intended change of
the model.

Needs the fuzzyfold Python package (crates/ff_python).

    python benchmarks/reference_energies_fuzzyfold.py
"""

import sys
from importlib.metadata import version
from pathlib import Path

import fuzzyfold as ff

DATA = Path(__file__).resolve().parent / "data"
LENGTHS = [50, 100, 500, 1000]
VARIANTS = ["one", "four", "circ", "four_circ"]


def records(length, variant):
    """(sequence, structure) of each record of a variant of a set."""
    suffix = "" if variant == "one" else f"_{variant}"
    lines = (DATA / f"random_pseudoknots_len_{length:04}{suffix}.na").read_text().splitlines()
    return [(lines[k + 1], lines[k + 2]) for k in range(0, len(lines), 3)]


def main():
    model = ff.Fuzzyfold()
    for length in LENGTHS:
        out = [f"# fuzzyfold {version('fuzzyfold')} energies (Fuzzyfold, rna_extended, 37 C) in 10 cal/mol of",
               f"# random_pseudoknots_len_{length:04}, one line per structure:",
               "# " + " ".join(VARIANTS)]
        sets = [records(length, v) for v in VARIANTS]
        for row in zip(*sets, strict=True):
            out.append(" ".join(str(round(model.energy_of_structure(seq, db) * 100)) for seq, db in row))
        path = DATA / f"random_pseudoknots_len_{length:04}_fuzzyfold.txt"
        path.write_text("\n".join(out) + "\n")
        print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
