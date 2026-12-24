# Changelog ff_python

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
### Added
- The Python package fuzzyfold, with numpy as a dependency and package
  metadata; tests with pytest.
- Pseudoknots: units (the loop decomposition: loops, strained arcs and
  pseudostems) and the options of the pseudoknot model (coaxial_stacks,
  assignment_sum); examples/ff-eval in the repository draws them.
- Timecourse and fuzzyfold.plotting (plot_timecourse, `python -m
  fuzzyfold.plotting`); the extra `plot` installs what the plots and the
  examples of the repository need (matplotlib, networkx, scipy).
- Output times (lin_log_times, transcription_times) and A-to-I editing in
  simulations.
- Simulator and Explorer take `model` ("fuzzyfold" or "viennarna", as
  --model of the tools); params defaults to the parameters of the model.

### Changed
- energy_terms returns `(description, energy)` per term, summing to the
  energy; `parts=True` lists the parts of each loop and pseudoknot.
- Pseudoknot energies follow the preliminary model of ff_energy.
- Simulator and Explorer use the Fuzzyfold model with rna_extended by
  default (0.5: ViennaRNA with rna_turner_2004).
- Explorer.explore writes the macrostate files of ff-explore: the header
  with delta and maxdist, sorted by energy only (0.5: the start structure
  first), energies without padding.
- simulate_ensemble and simulate_timecourse take a list of output times;
  simulate_timecourse returns a Timecourse.
- One wheel for CPython 3.10 and later (stable ABI); pyo3 0.30, rand
  0.10.

### Deprecated
- simulate_ensemble and simulate_timecourse with t_end, t_lin, t_log and
  t_sep (with the defaults of 0.5), and Plotter.plot_timecourse: they work
  with a DeprecationWarning, for the Bio-protocol of Hartung et al. (2027),
  and will be removed after its proofs.

### Removed
- Simulator.aggregate_timecourse_results (use Timecourse.merge).

## 0.5.0 - 2026-10-06
### Changed
- Default rna parameter specification.
- simulate -> simulate_trajectory.

### Added
- export for simulate_ensemble.
- export for simulate_timecourse.
- various file i/o conversions
