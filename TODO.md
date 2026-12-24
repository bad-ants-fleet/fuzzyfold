# Milestones

## Train the pseudoknot parameters

The parameters belong to `Fuzzyfold`, the model under development.
`ViennaRNA` stays the model of ViennaRNA 2.6, without pseudoknots, for
comparisons. `Fuzzyfold` uses the loop energies of `ViennaRNA` until it
diverges (e.g. a new multiloop model or coaxial stacking): then it gets its
own function for that loop type, also where `Fuzzyfold::pseudoknot()`
evaluates regular loops inside a pseudoknot.

Before any release with pseudoknots: the defaults come from a preliminary
training on the HotKnots data sets.

- An Andronescu-style interface: target sequence-structure pairs, some with
  known energies; vary only selected parameters (pseudoknot, multiloop).
- Constraints: the target is not above any structure in its local
  neighborhood (hard); external knots (soft). Decoys come from the local
  neighborhood.
- Decide the loop model (current a + b * branches + c * unpaired, or a
  log-length model) before training, not because of it. A multiloop should
  be consistent with the closing of a long hairpin, and so should a
  pseudoloop. Branch and unpaired terms of pseudoloops could come from the
  multiloop model, but its parameters are more likely to change once the
  pseudoknot terms are fit: fit the pseudoknot terms first, then revisit
  the multiloop parameters.
- Two goals, kept apart. (A) Pseudoknot parameters compatible with the
  nearest neighbor parameters as they are (also the multiloop: unpaired
  bases free, branches favorable, no coaxial stacking): only pseudoknot
  terms are trained. (B) One consistent loop model for all loops (one
  length law; for a loop that spans a distance d, e.g. the ideal chain
  c RT ln n + 3/2 RT d^2 / (n b^2)): a separate model, retrained and
  compared with Turner 2004. A first; B does not block it.
- Pseudoknots (A): a general model for all pseudoknots (`arc` per
  strained arc, shortest paths around rigid pseudostems, `stem_too_long` for long
  rigid pieces; terminal penalties, no dangles into strained segments), and models of
  their own for classes that more is known about: the classic H-type,
  whose stems can stack (shortest loops, coaxial stacking across L2, also
  across a mismatch, dangles that use their base). Trained on ff_training,
  Rounds 6 and 7. Known limits:
  - Enclosed pseudoknots and those of three or more stems are poorly
    evaluated: most of their references lose to a decoy.
  - Two stems that the decomposition reports as a ring (two strands
    with breaks in opposite arcs) follow the ring rule: no stack across
    the nick.
  - Stacks are listed for pseudoknots of at most two pseudostems.
  - H-types with measured energies come out several kcal/mol too stable.
  - The pseudoknot parameters are not rescaled with the temperature.
  Next: a train/test split by family or functional class (PseudoBase);
  remove data artefacts (multi-molecule PDB entries, RNase P records with
  L3 = 0); fit `arc_log`; `PAIRS_PER_BASE` is an estimate.
- Pseudoknot terms: `arc`, `stem_too_long` and `RIGID_MAX_PAIRS` are
  provisional, not trained. Open:
  - Paths of a pseudostem whose ends lie in two pseudoloops (through links of
    other pseudostems, or a ring): not yet defined, no shortest length.
  - Hinges relax a pseudostem completely; a hinge that is only a little
    flexible (a bulge of two) or a ring of many pieces (at most half of a
    circle in one helix?) may need more.
  - Coaxial stacks in pseudoknots of three or more stems: only the
    configuration without stacks is evaluated; compact pseudoknots (the
    xrRNA) are bridged by segments of 0 or 1 nt between stacked helices.
  - False pseudoknots: pseudoknots of three or more pseudostems cost less than
    with `lstrain_extra`; check against nested references with decoys.
- One trained default per nearest neighbor set (Turner 2004, Andronescu
  2007). Temperature dependence of the pseudoknot terms (today: a warning).

Circular strands (evaluated by `Fuzzyfold`, also with pseudoknots and
other strands) raise two questions for the training:

- A circle joined to a linear strand is a pseudoknot: its ring spans the
  helix that joins them, so it pays for its strained arcs.
  Topologically right (a long duplex with a short circle is constrained),
  but a short duplex on a long circle costs several kcal/mol more than on
  a linear strand, and the parameters were trained without circles.
  Compare with data.
- Reference energy of the open circle (no pairs): `Fuzzyfold` uses the
  hairpin initiation of its ring (n - 2 unpaired bases), `ViennaRNA` 0 (as
  ViennaRNA 2.6, which charges the ring only once a pair forms). Compare
  with experimental data on circular RNAs.

## Kinetics with pseudoknots and multiple strands

- Moves on pseudoknots, shift moves for all loop types. Relax the check in `LoopTable::try_from` as
  support grows. `split_loop` / `join_loop` work on loops that meet their
  pairs in order only (`Loop` of a nested structure). A pair added
  in a pseudoknot lies in an interior loop of a stem (splits
  the stem), between stem regions (a new child), encloses branches (they
  move inside), or crosses stem pairs (changes the stems); the last case,
  e.g. extending a stem, does not fit an (outer, inner) result. Removing a
  pair next to a pseudoknot may shrink or remove a stem, or dissolve the
  pseudoknot into nested regions.
- Multiple strands (without pseudoknots: a circle joined to another strand
  is one). A traced loop has at most one gap, so a face with several
  nicks is several open loops. What changes:
  - `split_loop` / `join_loop` find pairs by index and give the gap to the
    outer loop; a joint exterior loop (5' end after its 3' end) breaks
    both (debug assertions). Do both in loop order: the side of the walk
    that holds the gap keeps it; join the loops on the two sides of a pair
    (the loops that arrive at i and at j). `span` and `is_stack` decide
    by index too.
  - Association and dissociation are one operation on two open loops, a
    tail swap: a pair (x, y) between open loops A and B gives A up to x,
    then B from y; and B up to y, then A from x. Between two complexes it
    is an association; within one complex it is a pseudoknot. A pair with
    open loops on both sides is the only connection of its two sides, so
    deleting it is a dissociation.
  - `LoopTable`: a complex per strand; the pair table from all loops, not
    only closing pairs; the delete owned by the loop that arrives at i;
    the duplex initiations in the energy. Association moves (all pairs of
    unpaired bases in the open loops of two complexes) in a group of their
    own. Rate model: concentration, and whether association has its own
    rate constant (Multistrand: k_bi * u, independent of the energy).
  - `LoopTable` and the loop graph (`decomposition/loop_graph.rs`) are two
    representations of the same dual graph: the loops and, per position,
    the loop that arrives at it (the sides of a pair (i, j) are the loops
    at i and at j). Unify them then: one tracer (the walk of the loop
    graph), a per-position lookup for all bases, edges and blocks derived
    on demand; keep the nested fast path of the energy evaluation.
- Macrostates with pseudoknots: a `DotBracketVec` key needs canonical bracket
  levels at every step; compare with `MultiPairTable` keys.
- Runtime expectations: little existing work to compare against (Multistrand
  for multiple strands without pseudoknots). Set up our own benchmarks early.

## ff-findpath

A command line tool for the energy barrier between two structures A and B,
on `MoveSet` and the neighborhood enumeration (`enum_neighbors`), so it
extends to pseudoknots with a pseudoknot move set. Output: the saddle
energy and the path. Replaces the old `crates/ff_findpath` (removed; in
the git history).

- Direct paths (only pairs of A or B, every move one base pair closer to
  B): a breadth-first search by distance that keeps, for each structure,
  the lowest saddle of the paths to it.
  - `--fixed-width w`: keep the w structures with the lowest saddle per
    distance (findpath, Flamm et al. 2001; w = 1 is greedy). Without it,
    exhaustive: the exact direct barrier, exponential in the distance.
  - `--recursive`: take the estimated barrier as an upper bound for a new
    run, until the barrier does not change.
- `--indirect`: the full search over all paths of the move set, raising
  the energy bound until B is reached.
- `--stochastic`: a simple biased stochastic walk: with probability beta an
  SSA step, otherwise a step toward B (the biased walk of pathway
  elaboration, Zolaktaf et al. 2021).
- Open: shift moves on direct paths; restrict the move set to the allowed
  pairs instead of filtering the proposed moves; B as a macrostate.

## A fast heuristic for starting structures

A fast heuristic (pseudoknots allowed) for structures near dominant local
minima, expanded to macrostates with `ff-explore`, as starting points for
simulations of the equilibrium distribution.

## Smaller items

- `ff_structure::closed_regions`: compare with Rastegari & Condon (2007)
  and Zhao (2005) whether a band chains across a pseudoknotted region
  inside it, and how they define the density.
