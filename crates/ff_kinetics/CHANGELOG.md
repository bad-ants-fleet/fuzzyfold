# Changelog ff_kinetics

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
### Fixed
- A simulation ended one move after t_max (and co-transcriptional
  simulations made one extra move before each extension).
- The neighborhood enumeration missed structures within a step limit, and
  with shift moves used the barriers instead of the energies as budget.
- After an extension, shift moves of the exterior loop kept old rates.

### Added
- write_macrostate_header, write_macrostate_structure: the macrostate files
  of ff-explore (and Explorer.explore of the Python package).
- A-to-I editing: an A opposite a C in a 1x1 interior loop becomes I and
  pairs, at a constant rate (Arrhenius::with_a_to_i).
- Circular strands at full length: moves through the strand wrap.
- OutputTimes and SSA::sample: the times at which a simulation reports
  its state, shared by the tools and the Python bindings.
- ensemble::Ensemble: one writer of .drf files, with times in
  scientific notation.
- Seeded trajectory tests and workloads for instruction counts.

### Changed
- Faster simulation: rates are kept by group of moves (one group per kind
  of move and loop) with a tree over the groups, and only changed groups
  are computed again. Seeded trajectories differ from 0.5.0.
- MoveSet (was Walker) is what a simulation needs; Elongation adds the
  extension at the 3' end. A MoveSet partitions its moves into groups.
- The move types are a runtime setting (MoveTypes) instead of a type
  parameter; Arrhenius::new(celsius, k0) with shift moves and edits added
  by with_three_way, with_four_way and with_a_to_i.
- Timecourse (was the timeline modules): counts of macrostates at the
  output times, read and written as .tln and .nxy.
- Errors instead of panics for move sets and macrostate files; indices
  are usize; rand 0.10.

## 0.5.0 - 2026-10-06
### Changed
- The same macrostate can now be defined at multiple sequence lengths. A flag
allows for automatic generation of macrostates for shorter lengths during
co-transcriptional folding. 
- Timeline printing and visualization has been adapted to merge macrostates 
with the same name across different sequence lengths.
- co_simulate does now modify the callback to reduce tinc in case it goes beyond
the current transcription step. 

### Removed
- preliminary interface to merge timelines.

## 0.4.2 - 2026-06-18
### Changed
- no more lifetimes for macrostate interface to facilitate exports to python.
- default timeline visualization.

### Added
- preliminary interface to merge timelines.
- shift_analysis feature to report shift-move activation energies as they are calculated.

## 0.4.1 - 2026-03-04
### Changed
- added Arrhenius, removed Metropolis/Kawasaki
- removed lifetimes and added Arc<EnergyModel> for Python exports.
- LoopTable now owns the sequence! 
- compatibility-updates to ff_energy v0.4

## [0.4.0] - 2026-02-06
### Added
- three-way and four-way shift moves for Metropolis model.
- co-transcriptional simulations.

### Changed
- removed LoopStructure, replaced it by:
   LoopTable, LoopNeighbors, and the Walker trait.
- renamed explore.rs to enum_neighbors.rs.
- new plotting style (lin/log equal split).

## [0.3.0] - 2026-01-13
### Added
- rate_tree.rs: logarithmic neighbor selection in stochastic simulations (huge speedup).
- explore.rs: basic neighborhood (macrostate) exploration (ff-locmin).
- rate_model.rs: Kawasaki rate model.

### Changed
- Major rewriting of LoopStructure and LoopStructureSSA
- Using FxHashMap instead of AHashMap for performance.
- Cargo bench updates.
- Macrostate naming.

### Removed
- Reaction for SSA.
- Preliminary implementations for commit & delay.

