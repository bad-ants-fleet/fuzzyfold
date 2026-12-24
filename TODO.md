# Milestones

## Remove the interfaces of 0.5

After the proofs of the Bio-protocol (Hartung et al. 2027): the deprecated
parameters of `simulate_ensemble` and `simulate_timecourse` and `Plotter`
(ff_python), their tests and the CHANGELOG entry; rename
examples/workflows/bioprotocol to hartung2027.

## Pseudoknot model

Train the parameters of the Fuzzyfold pseudoknot model (the current
defaults are preliminary), one set per nearest neighbor parameter set, and
with temperature dependence. Known limits: pseudoknots of three or more
stems, enclosed pseudoknots, circles joined to other strands.

## Kinetics with pseudoknots and multiple strands

Moves on pseudoknots and shift moves for all loop types; association and
dissociation of strands; macrostates with pseudoknots.

## ff-findpath

Energy barriers between two structures on the move sets (direct paths,
indirect search, biased stochastic walks); replaces the old crate.

## Starting structures

A fast heuristic for structures near dominant local minima, as starting
points for simulations.
