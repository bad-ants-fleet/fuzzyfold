# Changelog ff_energy

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
### Fixed
- At temperatures other than 37 C, loops longer than 30 bases were
  extrapolated with the temperature in Celsius instead of Kelvin (a hairpin
  of 40 bases at 25 C was 7.5 kcal/mol too unfavorable).
- The Turner 2004 triloop GUUAC was listed as CUUAC (rna_turner_2004
  and rna_extended).

### Added
- LoopDecomposition for MultiPairTable: a structure as units of
  evaluation, loops traced along the backbone and the loops of
  pseudoknots. It works for several strands, circular strands and
  pseudoknots alike, and does not depend on the order of the strands or
  on where a circle is cut.
- Pseudoknots in Fuzzyfold (preliminary): found by the loop graph (a
  vertex per loop, an edge per pair) and evaluated with a cost per
  strained single strand, coaxial stacks across short junctions, and the
  shortest loops that can span a helix (Cao & Chen 2006). The model and
  its parameters are explained on `PKParams`; they are fitted on training
  data and not yet tested on held-out data.
- EnergyTerms: the parts of each loop and pseudoknot that sum to its
  energy, for verbose output (`ff-eval -vv`) and parameter training.
  EnergyModel evaluates energies only, for evaluation and kinetics; both
  share one implementation of the rules.
- Circular strands (`^`): alone as in ViennaRNA 2.8 (RNAeval -c, with
  its open circle 3/2 RT ln(n)), and in Fuzzyfold also together with other
  strands (the open circle: the initiation of a hairpin loop of its ring).
- Multi-stranded structures: the duplex initiation is a term of the
  complexes (strands minus complexes), also for strands joined by a
  pseudoknot alone.
- check_sequence: does a structure fit a sequence?
- Benchmark sets (from `benchmarks/data`, new random sequences) of nested
  and pseudoknotted structures, one file per variant (one strand, four
  strands, circular, four strands with the third circular), and workloads
  for instruction counts.

### Changed
- EnergyModel works on the units of the new decomposition
  (energy_of_loop, energy_of_pseudoknots, energy_of_structure); Loop is the
  loop type of energies and move sets. The types of the decomposition
  (Loop, Gap, EvalUnit, Pseudoknots, ...) are in the module
  ff_energy::decomposition.
- ViennaRNA is the fixed model of ViennaRNA 2.8 (Turner 2004 by default,
  no pseudoknots); Fuzzyfold is the model under development. Model is
  either of them, chosen at run time (by the tools and the Python package).
- Indices are usize; NucleotideVec keeps its bases private; Base::I is
  Base::IN; parameters::rna is parameters::rna_extended.
- Energy evaluation no longer logs; fewer dependencies (pastey instead of
  the unmaintained paste).

### Removed
- The decomposition of PairTable (PairTable is removed from ff_structure)
  and its loop type NearestNeighborLoop.

## 0.5.0 - 2026-10-06
### Fixed
- GU stacking enthalpies.

### Added
- Inosine parameters.

### Changed
- Handling of closing penalties.

## [0.4.1] - 2026-06-18
### Fixed
- Revised duplicate hairpin free-energy parameters.

### Added
- is_stack for NearestNeighborLoop (helper for shift-classification).

### Changed
- Added Send + Sync supertrait for Energy-model.

## [0.4.0] - 2026-03-04
### Fixed
- Mayor compile-time boost.

### Changed
- Switched to supplying parameters in source / no more parameter files.

### Added
- Incorporated pseudouridine parameters (P).
- Added distinctions between RNA vs DNA, Thermodynamic vs Fitted parameters.
- Added fallback modes for smaller parameter-sets.

## [0.3.1] - 2026-02-06
### Fixed
- fix the evaluation of exterior-loops of length 1: '.' 

## [0.3.0] - 2026-01-13
### Added
- multifold evaluation (changes across many files)

### Changed
- Using FxHashMap instead of AHashMap for performance.
- Cargo bench updates.

### Removed
- Preliminary implementations for coaxial stacking.
