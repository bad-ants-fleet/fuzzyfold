#!/usr/bin/env python3
"""Generate the macrostate files of the nested benchmark sets: for each
structure of data/random_structures_len_<length>.na (the length in four
digits), the structures within 1 kcal/mol and one move of it
(ff-explore --delta 1 --maxdist 1), one block per structure, written to
data/random_macrostates_len_<length>.ms.

Needs ff-explore in the PATH.

    python benchmarks/gen_macrostates.py length...
"""

import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    for length in map(int, sys.argv[1:]):
        lines = (DATA / f"random_structures_len_{length:04}.na").read_text().splitlines()
        blocks = []
        for k in range(0, len(lines), 3):
            record = "\n".join(lines[k:k + 3]) + "\n"
            blocks.append(subprocess.run(["ff-explore", "--delta", "1", "--maxdist", "1"], input=record,
                                         capture_output=True, text=True, check=True).stdout)
        path = DATA / f"random_macrostates_len_{length:04}.ms"
        path.write_text("".join(blocks))
        print(f"Wrote {len(blocks)} macrostates to {path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
