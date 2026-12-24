# Evaluate structures, also with pseudoknots and circles

Note: Pseudoknot evaluation is based on a preliminary (unpublished) new
model and needs fuzzyfold's default evaluation model (`--model fuzzyfold`); see
[Energy models](../../README.md#energy-models). For pseudoknot-free structures,
the `fuzzyfold` model is equivalent to `--model viennarna`, but with an extended
parameter set.

The program `ff-eval` evaluates the free energy of a structure, also with
pseudoknots, several strands and circular strands:

```bash
ff-eval -v trna.na
```

`-v` lists the energy of each unit of evaluation (a loop, or the loops of
pseudoknots), `-vv` the parts of each unit.

The Python script `ff_eval.py` does the same with the fuzzyfold Python
package and, with `-o`, draws the structure as the energy evaluation sees
it (requires `pip install "fuzzyfold[plot]"`):

```bash
python ff_eval.py trna.na -v -o trna.png
```

The figure shows the loop graph (a vertex per loop, an edge per pair) next
to a circle plot. In the circle plot, the backbone runs clockwise from the
5' end at the bottom; strand ends are gaps with a tick, and the indices
are those of the structure, strand ends included.

## Without pseudoknots

`trna.na` is the cloverleaf of yeast tRNA-Phe. Without pseudoknots, the
loop graph is a tree: the multiloop M, the stacks S of the four stems, the
hairpins H, and the open loop E with the 5' and 3' ends.

![Loop graph and circle plot of tRNA-Phe](trna.png)

## Pseudoknots

| File | Structure |
|---|---|
| `htype.na` | an H-type pseudoknot |
| `kissing_hairpins.na` | kissing hairpins on one strand |
| `kissing_complex.na` | kissing hairpins on two strands |

With pseudoknots, the loop graph has cycles. Pairs on a cycle form the
pseudostems (A, B, ...), drawn in color; the other pairs are dashed. The
pseudostem ends cut the pseudoloops (P1, ...) into arcs, and the arcs
between the ends of one pseudoknot are strained. The figure lists the
pseudoloops, arcs and pseudostems.

![Loop graph and circle plot of kissing hairpins](kissing_hairpins.png)

In the kissing hairpins, the stems of both hairpins form one pseudostem B,
which passes the open loop E between them: a hinge between two rigid
pieces of 6 pairs. In the kissing complex of two strands, the hairpin
stems are no pseudostems: their pairs that end in the strained arcs are
branches.

## Circular strands

| File | Structure |
|---|---|
| `circle.na` | an H-type on a circular strand |
| `four_strands.na` | four strands, the third circular, with an H-type on the circle and a hairpin on the second strand |

A circular strand ends with `^`. In the circle plot, a dashed bracket
outside a circular strand closes its backbone from its last base to its
first (a single circle closes across its gap).

![Loop graph and circle plot of four strands](four_strands.png)

Here the duplex of the second strand with the circle is a pseudostem as
well: through the circle, it lies on a cycle. The pseudoloop P1 is an open
loop (it holds the ends of the second strand) that passes the wrap of the
circle. The first and the fourth strand form a separate duplex.
