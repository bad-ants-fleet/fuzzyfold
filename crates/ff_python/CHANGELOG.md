# Changelog ff_python

All notable changes to this crate will be documented in this file.

## [development] - 0.6.0
### Added
- The Python package fuzzyfold, with numpy as a dependency and package
  metadata; tests with pytest.
- Pseudoknots: pseudostems, units (the loop decomposition) and the options
  of the pseudoknot model (coaxial_stacks, assignment_sum);
  examples/ff_loop_graph.py draws the loop graph.
- Timecourse and fuzzyfold.plotting (plot_timecourse, `python -m
  fuzzyfold.plotting`).
- Output times (lin_log_times, transcription_times) and A-to-I editing in
  simulations.

### Changed
- energy_terms returns `(description, energy)` per term, summing to the
  energy; `parts=True` lists the parts of each loop and pseudoknot.
- stems returns `(pairs, kind)`, kind "pseudostem" or "branch".
- Pseudoknot energies follow the preliminary model of ff_energy.
- simulate_ensemble and simulate_timecourse take a list of output times;
  simulate_timecourse returns a Timecourse.
- One wheel for CPython 3.10 and later (stable ABI); pyo3 0.30, rand
  0.10.

### Removed
- Plotter and Simulator.aggregate_timecourse_results (use
  fuzzyfold.plotting and Timecourse.merge).

## 0.5.0 - 2026-10-06
### Changed
- Default rna parameter specification.
- simulate -> simulate_trajectory.

### Added
- export for simulate_ensemble.
- export for simulate_timecourse.
- various file i/o conversions
