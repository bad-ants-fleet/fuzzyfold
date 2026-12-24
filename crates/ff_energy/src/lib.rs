//! Free energies of nucleic acid secondary structures in the nearest neighbor
//! model: one or more strands, linear or circular, and pseudoknots.
//!
//! Two models implement [`EnergyModel`]:
//! - [`ViennaRNA`]: the model of ViennaRNA 2.8 (as `RNAeval -d2`), kept as
//!   it is for comparisons. Structures without pseudoknots, of one or more
//!   strands, or one circular strand.
//! - [`Fuzzyfold`]: the model of fuzzyfold, preliminary and under
//!   development. The loops of ViennaRNA, and in addition pseudoknots
//!   ([`PKParams`](parameters::PKParams), not yet published), circular
//!   strands together with other strands or with pseudoknots, and its own
//!   cost for the open circle (the initiation of a hairpin loop of its
//!   ring; 3/2 RT ln(n) in ViennaRNA 2.8). `Fuzzyfold::default()` uses the
//!   extended RNA parameters, `ViennaRNA::default()` Turner 2004.
//!
//! ViennaRNA: R. Lorenz, S. H. Bernhart, C. Hoener zu Siederdissen, H. Tafer,
//! C. Flamm, P. F. Stadler and I. L. Hofacker (2011). ViennaRNA Package 2.0.
//! Algorithms Mol. Biol. 6:26. <https://doi.org/10.1186/1748-7188-6-26>
//!
//! ```
//! use ff_structure::MultiPairTable;
//! use ff_energy::{EnergyModel, Fuzzyfold, NucleotideVec, ViennaRNA};
//! use ff_energy::parameters::RNA_TURNER_2004;
//!
//! let seq = NucleotideVec::try_from_rna("GGGGAAACCCC").unwrap();
//! let hairpin = MultiPairTable::try_from("((((...))))").unwrap();
//!
//! // ViennaRNA 2.8, Turner 2004 at 37 C: -4.50 kcal/mol, as RNAeval -d2.
//! let vrna = ViennaRNA::default();
//! assert_eq!(vrna.energy_of_structure(&seq, &hairpin).unwrap(), -450);
//!
//! // Fuzzyfold, with the same parameters: the same loop energies.
//! let ff = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0);
//! assert_eq!(ff.energy_of_structure(&seq, &hairpin).unwrap(), -450);
//! ```
//!
//! # Pseudoknots
//!
//! The pseudoknot model of [`Fuzzyfold`] is preliminary: its parameters
//! ([`PKParams`](parameters::PKParams), which also explains the model) come
//! from a first training and are not yet published.
//!
//! A structure is split into units of evaluation ([`LoopDecomposition`],
//! implemented for `ff_structure::MultiPairTable`): loops traced along the
//! backbone ([`EvalUnit::Loop`](decomposition::EvalUnit::Loop)), and the
//! loops of pseudoknots
//! ([`EvalUnit::Pseudoknots`](decomposition::EvalUnit::Pseudoknots)). An
//! [`EnergyModel`] sums their energies and the duplex initiation of the
//! complexes. A pseudoknot is not a loop: it
//! is made of the pairs of the structure that lie on cycles of its loop
//! graph (a vertex per loop, an edge per pair), and the loops they join; of
//! their segments some are strained. Pseudoknots that share a loop are
//! evaluated together, as one [`Pseudoknots`](decomposition::Pseudoknots).
//!
//! ```
//! use ff_structure::MultiPairTable;
//! use ff_energy::{EnergyModel, NucleotideVec, Fuzzyfold, ViennaRNA};
//! use ff_energy::parameters::RNA_TURNER_2004;
//!
//! // An H-type: only Fuzzyfold evaluates it.
//! let model = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0);
//! let seq = NucleotideVec::try_from_rna("GCGAUUUCUGACCGCUUUUUUGUCAG").unwrap();
//! let pk = MultiPairTable::try_from("[[[....(((((]]]......)))))").unwrap();
//! assert_eq!(model.energy_of_structure(&seq, &pk).unwrap(), -320);
//! assert!(ViennaRNA::default().energy_of_structure(&seq, &pk).is_err());
//! ```
//!
//! # Units
//!
//! Energies are integers in units of 10 cal/mol: -320 is -3.20 kcal/mol.
//! Temperatures are in degrees Celsius.
//!
//! # Sequences
//!
//! A [`NucleotideVec`] holds the bases A, C, G, U, T, pseudouridine (`P`) and
//! inosine (`I`), strand breaks (`+` or `&`) and strand wraps (`^`, the strand
//! before it is circular). The end of a strand takes one position, as in the
//! structure, so that indices agree.
//!
//! # Parameter sets
//!
//! In [`parameters`]:
//! - `RNA_TURNER_2004`: RNA, Turner 2004.
//! - `RNA_EXTENDED`: Turner 2004 with special hairpins and modified bases.
//!   The default of `Fuzzyfold::default()`.
//! - `RNA_ANDRONESCU_2007`: RNA, fitted parameters, at 37 C only
//!   (`ViennaRNA::from_andronescu_params`,
//!   `Fuzzyfold::from_andronescu_params`).
//! - `DNA_MATHEWS_2004`: DNA.
//!
//! `Fuzzyfold::from_thermo_params(&set, celsius)` rescales a set to the
//! temperature. The pseudoknot parameters are the same for every set, given
//! at 37 C and not rescaled; using them at another temperature logs a warning.
//!
//! # Units and their parts
//!
//! [`EnergyModel::energy_of_unit`] evaluates one unit, as `ff-eval -v`
//! lists them; [`EnergyTerms::terms_of_unit`] also passes its parts to a
//! callback (`ff-eval -vv`): the initiations, mismatches and stacks of a
//! loop, the strained arcs of a pseudoknot. The parts sum to the unit, the
//! units and the duplex initiation to the structure.
//!
//! ```
//! use ff_structure::MultiPairTable;
//! use ff_energy::{EnergyModel, EnergyTerms, LoopDecomposition, NucleotideVec, Fuzzyfold};
//! use ff_energy::decomposition::EvalUnit;
//! use ff_energy::parameters::RNA_TURNER_2004;
//!
//! let model = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0);
//! let seq = NucleotideVec::try_from_rna("GCGAUUUCUGACCGCUUUUUUGUCAG").unwrap();
//! let pk = MultiPairTable::try_from("[[[....(((((]]]......)))))").unwrap();
//!
//! // The stacks of the stems, and the loops of the pseudoknot: the
//! // exterior loop is its pseudoloop.
//! let units = pk.units();
//! assert!(matches!(units.last(), Some(EvalUnit::Pseudoknots(_))));
//!
//! let mut total = 0;
//! for u in &units {
//!     let mut parts = Vec::new();
//!     let e = model.terms_of_unit(&seq, u, &mut |t, e| parts.push((t.to_string(), e))).unwrap();
//!     assert_eq!(parts.iter().map(|p| p.1).sum::<i32>(), e);
//!     total += e;
//! }
//! assert_eq!(total + model.energy_of_complex_initiations(&pk), -320);
//! ```
//!
//! # Errors
//!
//! Parsing a sequence returns a [`SequenceError`], evaluating a structure an
//! [`EnergyError`].

/// Parameter sets.
pub mod parameters;

mod nucleotides;
pub mod decomposition;
mod energy_model;
mod models;

pub use nucleotides::*;
pub use decomposition::LoopDecomposition;
pub use energy_model::*;
pub use models::*;

/// The example of the README, tested with the doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeExample;
