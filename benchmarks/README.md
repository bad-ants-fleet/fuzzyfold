# Benchmark utilities

Scripts that make the benchmark sets and their reference energies, count
the instructions of the workloads of the crates, and measure runtimes of
simulations (also of other programs). Usage and details
are in the docstring of each script. The benchmarks of the crates
(criterion, workloads) are in `benches/` of each crate.

## Data

`data/` holds the benchmark sets, records of three lines (name, sequence,
structure), `L` the length in four digits:

- `random_structures_len_L.na`: nested structures.
- `random_pseudoknots_len_L.na`: pseudoknotted structures.
- Suffixes `_four`, `_circ`, `_four_circ`: four strands (cut at the
  quarters), circular, four strands with the third circular.
- `random_macrostates_len_L.ms`: macrostates around the nested structures.
- `*_viennarna.txt`, `*_fuzzyfold.txt`: reference energies.

The tests and benches of the crates read `data/` directly (lengths 50, 100,
500 and 1000), so they need a full clone of the repository; outside of it
(the published packages), the tests that need the data pass without
checking anything.

## Scripts

| Script | Makes | Needs |
|---|---|---|
| `gen_random_structures.py` | nested sets (`-f` overwrites) | ViennaRNA |
| `gen_derived_sets.py` | variants and pseudoknotted sets | fuzzyfold |
| `gen_macrostates.py` | macrostate files | `ff-explore` |
| `reference_energies_viennarna.py` | `*_viennarna.txt` | ViennaRNA |
| `reference_energies_fuzzyfold.py` | `*_fuzzyfold.txt`, again after a change of the model | fuzzyfold |
| `instruction_counts.py` | instructions of the workloads, against the last local run | valgrind |
| `runtime_benchmark.py` | `runtimes/<configuration>/t<T>_len<L>.csv` | the simulators |
| `runtime_benchmark_plotting.py` | plots of the runtimes | pandas, matplotlib |

ViennaRNA and fuzzyfold are the Python packages.

A new length: `gen_random_structures.py`, `gen_derived_sets.py`,
`gen_macrostates.py`, and the reference scripts if a test uses it.
