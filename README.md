# fuzzyfold

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/bad-ants-fleet/fuzzyfold/blob/development/LICENSE)
[![fuzzyfold](https://img.shields.io/crates/v/fuzzyfold.svg?label=fuzzyfold)](https://crates.io/crates/fuzzyfold)
[![ff_structure](https://img.shields.io/crates/v/ff_structure.svg?label=ff_structure)](https://crates.io/crates/ff_structure)
[![ff_energy](https://img.shields.io/crates/v/ff_energy.svg?label=ff_energy)](https://crates.io/crates/ff_energy)
[![ff_kinetics](https://img.shields.io/crates/v/ff_kinetics.svg?label=ff_kinetics)](https://crates.io/crates/ff_kinetics)
[![Contributions welcome](https://img.shields.io/badge/contributions-welcome-brightgreen.svg)](https://github.com/bad-ants-fleet/fuzzyfold/blob/development)

A high-performance framework for stochastic RNA folding kinetics.

`fuzzyfold` is an open-source Rust workspace for nucleic acid secondary
structure analysis with an explicit focus on kinetic modeling. It combines
a Gillespie-type stochastic simulation engine with a flexible move set 
(including three-way and four-way shift moves) and provides both command-line
tools for end users and a library interface with Python bindings for custom
workflows.

## Features

- Stochastic simulation of RNA and DNA secondary structure folding at
  base-pair resolution
- Three-way and four-way shift moves with Arrhenius-based activation energy
  parameterization
- Ensemble-level occupancy analysis via aggregation of parallel trajectories
- Co-transcriptional folding trajectories
- Energy evaluation compatible with ViennaRNA 2.8 (`ViennaRNA`, as
  `RNAeval -d2`), of one or more strands, or one circular strand
- Thermodynamic parameters: RNA (Turner 2004), DNA (Mathews 2004, from
  RNAstructure), extended sets including modification parameters and
  special hairpin parameters
- The energy model of fuzzyfold (`Fuzzyfold`, preliminary): the loops of
  ViennaRNA, circular strands together with other strands, and a
  preliminary, not yet published model of pseudoknots
- Pure Rust workspace: straightforward installation via `cargo`, reproducible
  builds, no external runtime dependencies
- Python bindings for rapid prototyping and custom analysis workflows

## Energy models

There are two energy models: `--model viennarna` and `--model fuzzyfold`
(the default) of the command-line tools, `ViennaRNA` and `Fuzzyfold` in the
libraries and the Python bindings.

- `viennarna`: the model of ViennaRNA 2.8 (as `RNAeval -d2`), for
  structures without pseudoknots, of one or more strands, or one circular
  strand. Default parameters: Turner 2004 (`--rna turner2004`).
- `fuzzyfold`: the model of fuzzyfold, under development. Default
  parameters: Turner 2004 with additional special hairpins and parameters
  for modified bases (`--rna turner2004ext`, see
  [ff_energy](crates/ff_energy/) for the sources).

In version 0.6.0, with the same parameters, both models give the same
energy for any structure without pseudoknots that both evaluate, except
for the open circle (a circular strand without pairs, the reference state
of a circle). Structured circles have the same energy in both models.
ViennaRNA 2.8 charges an open circle of n bases 3/2 RT ln(n). Fuzzyfold
charges it as a hairpin loop of the same ring, with a backbone link in
place of the closing pair: the initiation of a hairpin with n - 2
unpaired bases.

Only `fuzzyfold` evaluates pseudoknots (a preliminary model, with
parameters that are not yet published) and circular strands together with
other strands or with pseudoknots. The kinetic simulations have no moves
for pseudoknots yet, and simulate a circular strand alone.

## Installation

`fuzzyfold` requires a working [Rust toolchain](https://rustup.rs). To install
all command-line tools:

```bash
cargo install fuzzyfold
```

To use the crates as libraries in your own Rust project:

```bash
cargo add ff_structure ff_energy ff_kinetics
```

## Command-line tools

| Program | Description |
|---|---|
| `ff-trajectory` | Single stochastic folding trajectory |
| `ff-ensemble` | Ensemble occupancy of microstates over multiple parallel trajectories |
| `ff-timecourse` | Ensemble occupancy of macrostates over multiple parallel trajectories |
| `ff-explore` | Enumerate secondary structure neighborhoods and macrostates |
| `ff-eval` | Free-energy evaluation for secondary structures |
| `ff-randseq` | Generate a random nucleic acid sequence |

See directory [examples](/examples/) for basic usage of command-line software,
as well as [examples/workflows](/examples/workflows/) to reproduce published analyses.

## Crates

| Crate | Description |
|---|---|
| [`ff_structure`](crates/ff_structure/) | Nucleic acid secondary structure data structures |
| [`ff_energy`](crates/ff_energy/) | Free-energy evaluation using nearest-neighbor parameters |
| [`ff_kinetics`](crates/ff_kinetics/) | Stochastic folding kinetics engine |
| `fuzzyfold` | Command-line interfaces |
| [`ff_python`](crates/ff_python/) | Python bindings (not on crates.io) |

Additional crates are in development and will be published to
[crates.io](https://crates.io) as they mature.

## Python bindings

Python bindings are available for all major simulation and analysis components,
enabling rapid prototyping before contributing high-performance Rust code. See
the [crates/ff_python](crates/ff_python/) directory for examples and installation instructions.

## Repository structure

| Branch | Description |
|---|---|
| `main` | Stable, well-documented, publication-ready code |
| `development` | Integrated development branch; some experimental features |
| `dev_feature` | Early crate or feature proposals |

## Contributing

Contributions are welcome! Please start with small contributions, such as bug
fixes, performance improvements, documentation, or examples. For new features
or new crates associated with fuzzyfold, please reach out before submitting a
pull request. The goal of the workspace is a coherent, well-documented
ecosystem for RNA and DNA secondary-structure modeling and kinetic simulation,
with each crate covering a clearly separated aspect of the workflow.

To run the benchmark suite:

```bash
cargo bench --workspace
```

Please open a GitHub issue to discuss larger changes before submitting a pull
request. [AGENTS.md](AGENTS.md) describes how the crates fit together, the
working rules, and a checklist for changes before they are merged, also
for changes made with coding agents.

## Citation

If you use `fuzzyfold` in your research, please cite:

> Stefan Badelt (2026): **fuzzyfold: a high-performance framework for stochastic RNA folding kinetics**,
bioRxiv preprint, [https://doi.org/10.64898/2026.06.17.732885](https://doi.org/10.64898/2026.06.17.732885)

The citation is also in [CITATION.cff](CITATION.cff) (GitHub shows it as
"Cite this repository").

Please also cite the sources of the energy parameters you use, e.g. Turner
2004 (Mathews et al. 2004) for RNA. The default pseudoknot parameters come
from a preliminary training on the HotKnots data sets (Andronescu, Pop &
Condon 2010).

## License

MIT — see [LICENSE](LICENSE) for details.
