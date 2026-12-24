# Changelog fuzzyfold

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
## Fixed
- A closed pipe (`ff-trajectory | head`) ends the tools quietly.
- ff-ensemble rounded the times in .drf files to three decimals, so
  times below 0.0005 were all written as 0.000. The times are now in
  scientific notation.

## Added
- --model fuzzyfold|viennarna: the energy model.
- Circular strands in all tools; pseudoknots in ff-eval.
- --k-AtoI: A-to-I editing in the simulation tools.
- --assignment-sum and --no-coaxial-stacks: options of the pseudoknot model.
- `ff-eval -v` lists each loop and pseudoknot with its energy, `-vv`
  also their parts.
- The citation and a description in --help of every tool.

## Changed
- The library crates are re-exported as fuzzyfold::structure, energy
  and kinetics.
- --k3ws, --k4ws and --k-AtoI default to 0 (off).
- ff-timecourse counts trajectories as they finish.
- --t-sep defaults to 1e-4 s; --t-lin 0 is no longer supported.

## [0.5.0] - 2026-10-06
## Added
- ff-ensemble to produce detailed output from multiple simulations in DRF format.
- co-transcriptional folding support for ff-timecourse.
- t-sep commandline parameter for timeline construction.
- t-lin/t-log logic adapted for timeline construction.

## Changed
- t-ext now explicit for co-transcriptional folding. 

## [0.4.2] - 2026-02-26
## Added
- fasta flag for ff-trajectory
- title option for ff-timecourse

## Changed
- ff-timecourse output format is now *.nxy
- Now allowing negative temperature (Celsius).

## [0.4.1] - 2026-02-26
## Changed
- Updates for energy evaluation (compiled parameters only, P support).
- Parameters default to "extended" with additional haipin energies and modifications.
- Updates for rate model selection (Arrhenius only).
- Restricted alphabets for RNA {A, C, G, U, P} and DNA {A, C, G, T}.

## [0.4.0] - 2026-02-06
## Added 
- ff-trajectory silent mode.
- ff-trajectory co-transcriptional mode.
- three-way and four-way shift move support for ff-explore and Metropolis rate model.

## Changed
- ff-trajectory / ff-timecourse input formats!
  Both programs now require an input structure. (A starting structure can now
  only be omitted in co-transcriptional mode.)
- ff-explore instead of ff-locmin
  Renamed to avoid confusion with different software. Supports shift moves.
- new default parameters in kinetic parsers.


## [0.3.0] - 2026-01-13
### Added
- ff-eval now supports multi-fold
- ff-locmin release
- Kawasaki support for ff-trajectory / ff-timecourse

### Changed
- ff-trajectory output formatting
- ff-timecourse k0 default for consistency

