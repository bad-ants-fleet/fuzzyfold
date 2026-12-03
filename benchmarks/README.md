# Benchmark utilities

Scripts that make the benchmark sets of the crates and the reference energies
the tests compare with, and runtimes of simulations, also of other programs.
Only these scripts need other programs (ViennaRNA, Kinfold, Python packages).
The benchmarks of the crates themselves (criterion, and the workloads for
instruction counts) are in `benches/` of each crate.

- `gen_benchmarkset.sh [-f] [-n count] length...`: random sequences
  (`ff-randseq`) and one structure of each sampled from its Boltzmann
  ensemble (`RNAsubopt -p 1`): the nested benchmark sets
  (`benchmark_random_structures_len*.vrna`, in
  `crates/ff_energy/benches/data`), 100 structures per length by default.
  Existing sets are kept unless `-f` is given: the tests compare with the
  energies of the sets of length 50 and 100.
- `pseudoknot_benchmark_set.py [length...]`: the pseudoknotted sets
  (`benchmark_random_pseudoknots_len*.vrna`) from the nested ones, by
  default for every nested set. Needs the fuzzyfold Python package;
  deterministic (about 6 minutes for all sets).
- `viennarna_energies.py`: reference energies of the nested sets (lengths
  50 and 100) from ViennaRNA, for `tests/reference_energies.rs` of ff_energy.
  Needs the ViennaRNA Python bindings.
- `fuzzyfold_energies.py`: the energies of the pseudoknotted sets (lengths
  50 and 100, all variants) for the regression test
  `tests/pseudoknot_energies.rs`; record them again after an intended change
  of the model. Needs the fuzzyfold Python package.
- `runtime_benchmark.py`: wall-clock runtimes of simulations from each
  structure of the nested sets. Each combination of configuration,
  simulated time and length is written to its own file,
  `runtimes/<configuration>/t<T>_len<L>.csv` (with the command line and
  version on every row), once all its runs are done: running it again
  replaces the file, and combinations can run in parallel, e.g. one
  process each to keep the machine under constant load. Configurations:
  `ff` (fuzzyfold with the model of ViennaRNA, the landscape of Kinfold),
  `ff_3w`, `ff_4w`, `ff_shifts` (with shift moves), `ff_default` (the
  default model), `ff_cotr` (co-transcriptional) and `kinfold`. All use
  k0 = 1, the time unit of Kinfold. The programs must be in the PATH.

      python benchmarks/runtime_benchmark.py ff --t-end 1000 --lengths 250
      python benchmarks/runtime_benchmark.py ff kinfold --t-end 10 100 --lengths 50 100

- `plot_runtimes.py`: runtime against simulated time, per length (mean,
  median, interquartile range, range), one panel per configuration
  directory. Needs pandas and matplotlib.

      python benchmarks/plot_runtimes.py runtimes/ff runtimes/kinfold -o runtimes.svg

New lengths: `gen_benchmarkset.sh 2000`, then
`pseudoknot_benchmark_set.py 2000`; `runtime_benchmark.py --lengths 2000`
can use the new set right away.
