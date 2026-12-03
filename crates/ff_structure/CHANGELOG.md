# Changelog ff_structure

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
### Added
- Pseudoknots: brackets `()[]{}<>` and `Aa`..`Zz`, 30 levels.
- Circular strands: the strand wrap `^`.
- MultiPairTable::strands, MultiPairTable::strand_start, and MultiPairTable::is_nested.
- Module closed_regions: closed regions, bands and density (Rastegari &
  Condon 2007), a structure analysis.

### Changed
- MultiPairTable is the structure for everything: two bytes per position,
  several strands and pseudoknots; DotBracket is one byte.
- Indices are usize; empty strands are an error.

### Removed
- PairTable (use MultiPairTable), StrandPairTable, LoopTable, PairSet,
  PairList, Pair.

## [0.4.0] - 2026-10-06
### Added
- PairList

## [0.3.1] - 2026-01-13
### Added
- NAIDX indexing for PairTable

## [0.3.0] - 2026-01-13
### Added/Changed
- multi_pair_table.rs: new structures for MultiPairTable & StrandPairTable


