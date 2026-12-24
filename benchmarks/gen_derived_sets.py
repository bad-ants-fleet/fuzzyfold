#!/usr/bin/env python3
"""Generate the benchmark sets derived from the nested ones in data/.

Variants: each set of one strand (random_<set>_len_<length>.na) is also
written as four strands, cut at the quarters (_four), circular (_circ), and
four strands with the third circular (_four_circ). Every structure of every
variant must evaluate in fuzzyfold. In the circular variants of the nested
sets, the pairs that could close a hairpin of fewer than three unpaired
bases through the wrap are dropped, and so are the pairs between a circle
and another strand: they cross the wrap (a pseudoknot), and the nested sets
stay nested.

Pseudoknots (random_pseudoknots_len_<length>.na): each nested structure is
cut into segments that are written in another order, with every pair kept
between its (moved) bases, so that pairs between the segments cross. A third
of the structures each get a pseudoknot density (Rastegari & Condon,
fuzzyfold.density) of 2, 3, and 4 or more: cut at random into 2, 3, ...
segments and shuffled (seeded) until the density fits. Pairs that could
close a hairpin with fewer than three unpaired bases are dropped: inside,
or through the wrap of any circular variant, so that all variants have the
same pairs.

Needs the fuzzyfold Python package (crates/ff_python).

    python benchmarks/gen_derived_sets.py length...

The sets depend only on the nested ones, so writing an existing set again
gives the same file. Length 10 has no variant four_circ: its circle of two
bases is too short for any structure.
"""

import sys
from collections import Counter
from pathlib import Path

import fuzzyfold as ff

DATA = Path(__file__).resolve().parent / "data"
BRACKETS = ["()", "[]", "{}", "<>"] + [c + c.lower() for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"]
MASK = (1 << 64) - 1
VARIANTS = ["four", "circ", "four_circ"]


class Lcg:
    """A small deterministic generator (the one of the former Rust version)."""

    def __init__(self, seed):
        self.state = seed

    def below(self, m):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & MASK
        return (self.state >> 33) % m


def quarters(s, ends):
    """The string cut into four at the quarters, with the given strand ends."""
    n = len(s)
    cuts = [0, n // 4, n // 2, 3 * n // 4, n]
    parts = [s[cuts[k]:cuts[k + 1]] for k in range(4)]
    return parts[0] + ends[0] + parts[1] + ends[1] + parts[2] + ends[2] + parts[3]


def variant(s, name):
    """A sequence or structure of one strand as the given variant."""
    return {
        "four": quarters(s, "+++"),
        "circ": s + "^",
        "four_circ": quarters(s, "++^"),
    }[name]


def circles(n, name):
    """The circles of a variant: their first and last base."""
    return {"four": [], "circ": [(0, n - 1)], "four_circ": [(n // 2, 3 * n // 4 - 1)]}[name]


def fits(p, q, circles):
    """Whether pair (p, q), p < q, leaves at least three unpaired bases inside,
    and also outside within each circle that holds it (through the wrap)."""
    return q - p > 3 and all(not (f <= p and q <= l) or (l - q) + (p - f) >= 3
                             for f, l in circles)


def dot_bracket(n, pairs):
    """A dot-bracket string of the pairs, normalized (levels from '(' up)."""
    levels = []
    chars = ["."] * n
    for i, j in sorted(pairs):
        for level, taken in enumerate(levels):
            if all(not (a < i < b < j or i < a < j < b) for a, b in taken):
                taken.append((i, j))
                break
        else:
            level = len(levels)
            levels.append([(i, j)])
        chars[i], chars[j] = BRACKETS[level][0], BRACKETS[level][1]
    return ff.normalize("".join(chars))


def permuted(seq, db, cuts, order):
    """The structure cut at cuts and written in the given order of segments,
    with every pair kept between its (moved) bases, except those that do not
    fit into all variants."""
    n = len(seq)
    pos = [0] * n
    new_seq = ""
    for s in order:
        for i in range(cuts[s], cuts[s + 1]):
            pos[i] = len(new_seq) + i - cuts[s]
        new_seq += seq[cuts[s]:cuts[s + 1]]
    all_circles = [c for name in VARIANTS for c in circles(n, name)]
    pairs = []
    for i, j in ff.pairs(db):
        p, q = min(pos[i], pos[j]), max(pos[i], pos[j])
        if fits(p, q, all_circles):
            pairs.append((p, q))
    return new_seq, pairs


def in_class(density, cls):
    """Whether a density belongs to a class: 2, 3, or 4 and more."""
    return density == cls if cls < 4 else density >= 4


def read(path):
    """The records of a set: (name, sequence, structure)."""
    lines = path.read_text().splitlines()
    return [tuple(lines[k:k + 3]) for k in range(0, len(lines), 3)]


def write(path, records):
    path.write_text("".join(f"{name}\n{seq}\n{db}\n" for name, seq, db in records))
    print(f"Wrote {len(records)} records to {path.name}")


def joins(p, q, circles):
    """Whether pair (p, q) joins a circle to a base outside of it."""
    return any((f <= p <= l) != (f <= q <= l) for f, l in circles)


def write_variants(model, set_name, length, records):
    """The variants of a set of one strand; pairs that do not fit a circle
    are dropped (none in the pseudoknotted sets), and in the nested sets
    also the pairs that join a circle to another strand."""
    nested = set_name == "structures"
    for name in VARIANTS:
        out = []
        dropped = 0
        for header, seq, db in records:
            pairs = ff.pairs(db)
            cs = circles(len(seq), name)
            kept = [(i, j) for i, j in pairs if fits(i, j, cs) and not (nested and joins(i, j, cs))]
            dropped += len(pairs) - len(kept)
            s, d = variant(seq, name), variant(dot_bracket(len(seq), kept), name)
            try:
                model.energy_of_structure(s, d)
            except ValueError as e:
                raise ValueError(f"{set_name} {length} {name} {header}: {e}") from e
            out.append((header, s, d))
        if dropped:
            print(f"{set_name} {length} {name}: dropped {dropped} pairs")
        write(DATA / f"random_{set_name}_len_{length:04}_{name}.na", out)


def pseudoknots(records):
    """The pseudoknotted set of a nested one."""
    out = []
    found = [0, 0, 0]
    densities = Counter()
    for r, (name, seq, db) in enumerate(records):
        cls = 2 + r % 3
        rng = Lcg(r)
        best = None
        for k in range(2, 13):
            for _ in range(50):
                order = list(range(k))
                for t in range(k - 1, 0, -1):
                    u = rng.below(t + 1)
                    order[t], order[u] = order[u], order[t]
                # Cut points at random, every segment at least one base.
                cuts = sorted({1 + rng.below(len(seq) - 1) for _ in range(k - 1)} | {0, len(seq)})
                if len(cuts) != k + 1:
                    continue
                new_seq, pairs = permuted(seq, db, cuts, order)
                new_db = dot_bracket(len(new_seq), pairs)
                density = ff.density(new_db)
                if in_class(density, cls):
                    best = (f"{name}_pk", new_seq, new_db)
                    found[cls - 2] += 1
                    densities[density] += 1
                    break
            if best:
                break
        if best is None:
            print(f"{name}: no structure of density class {cls}")
            continue
        out.append(best)
    print(f"density 2, 3, 4+: {found}, densities {dict(sorted(densities.items()))}")
    return out


def main():
    model = ff.Fuzzyfold()
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    for length in map(int, sys.argv[1:]):
        nested = read(DATA / f"random_structures_len_{length:04}.na")
        write_variants(model, "structures", length, nested)
        pk = pseudoknots(nested)
        for _, seq, db in pk:
            model.energy_of_structure(seq, db)
        write(DATA / f"random_pseudoknots_len_{length:04}.na", pk)
        write_variants(model, "pseudoknots", length, pk)
    return 0


if __name__ == "__main__":
    sys.exit(main())
