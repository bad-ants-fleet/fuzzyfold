//! The `EnergyModel` trait and its errors.

use std::fmt;

use ff_structure::DotBracket;
use ff_structure::DotBracketVec;

use crate::decomposition::Pseudoknots;
use crate::decomposition::EvalUnit;
use crate::decomposition::LoopDecomposition;
use crate::decomposition::Loop;
use crate::PairTypeRNA;
use crate::Base;

/// Errors of energy evaluation.
#[derive(Debug)]
pub enum EnergyError {
    /// A hairpin with fewer unpaired bases than the model allows.
    HairpinTooSmall { size: usize, min: usize },
    /// Two stacked pairs without parameters.
    UnsupportedStacking { outer: PairTypeRNA, inner: PairTypeRNA},
    /// A loop closed by bases that cannot pair.
    InvalidClosingPair,
    /// A circular strand together with other strands, in ViennaRNA.
    CircularStrand,
    /// A pseudoknot, in a model without pseudoknot parameters.
    UnsupportedPseudoknot,
    /// A pseudostem closed into a ring without a hinge: two circles wound
    /// around each other in one stacked helix.
    RigidRing,
    /// Sequence and structure differ in length.
    LengthMismatch { sequence: usize, structure: usize },
    /// Sequence and structure end a strand differently at this position.
    StrandMismatch(usize),
}

impl fmt::Display for EnergyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EnergyError::HairpinTooSmall { size, min } => {
                write!(f, "Hairpin too small: size {}, minimum allowed is {}", size, min)
            }
            EnergyError::UnsupportedStacking{ outer, inner } => {
                write!(f, "Stacking interaction [{}][{}] not supported by current energy model.", outer, inner)
            }
            EnergyError::InvalidClosingPair => {
                write!(f, "Invalid closing base pair")
            }
            EnergyError::CircularStrand => {
                write!(f, "ViennaRNA evaluates a circular strand only alone")
            }
            EnergyError::UnsupportedPseudoknot => {
                write!(f, "Pseudoknots are not supported by this energy model")
            }
            EnergyError::RigidRing => {
                write!(f, "A pseudostem closed into a ring needs a hinge")
            }
            EnergyError::LengthMismatch { sequence, structure } => {
                write!(f, "Sequence length ({}) and structure length ({}) do not match", sequence, structure)
            }
            EnergyError::StrandMismatch(i) => {
                write!(f, "Sequence and structure end a strand differently at position {}", i)
            }
        }
    }
}

impl std::error::Error for EnergyError {}

/// A part of an energy (see `EnergyTerms`): its description and energy.
pub type Note<'a> = dyn FnMut(fmt::Arguments, i32) + 'a;

/// A nearest neighbor energy model: the free energy of a structure is the
/// sum of the energies of its units of evaluation (see `LoopDecomposition`)
/// and the duplex initiation of its complexes.
///
/// Energies are integers in units of 10 cal/mol (100 = 1 kcal/mol). The
/// sequence must have the length of the structure, with its strand breaks
/// and strand wraps at the same positions. This is not checked during
/// evaluation; see [`check_sequence`] for input. `Send + Sync`, so that
/// simulations can share a model between threads.
pub trait EnergyModel: Send + Sync {
    /// True if the two bases can form a pair.
    fn can_pair(&self, b1: Base, b2: Base) -> bool;

    /// The smallest number of unpaired bases in a hairpin.
    fn min_hairpin_size(&self) -> usize;

    /// The temperature in degrees Celsius.
    fn temperature(&self) -> f64;

    /// The free energy of a loop.
    fn energy_of_loop(&self, sequence: &[Base], l: &Loop) -> Result<i32, EnergyError>;

    /// The free energy of the loops of pseudoknots, evaluated together.
    /// `EnergyError::UnsupportedPseudoknot` in a model without pseudoknots.
    fn energy_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots) -> Result<i32, EnergyError>;

    /// The duplex initiation of the complexes of a structure: one per strand
    /// that joins a complex. It belongs to no unit: two strands may be
    /// joined by the pairs of a pseudoknot alone, without a loop that passes
    /// from one to the other.
    fn energy_of_complex_initiations<T: LoopDecomposition>(&self, structure: &T) -> i32;

    /// The free energy of a unit of either kind.
    fn energy_of_unit(&self, sequence: &[Base], u: &EvalUnit) -> Result<i32, EnergyError> {
        match u {
            EvalUnit::Loop(l) => self.energy_of_loop(sequence, l),
            EvalUnit::Pseudoknots(p) => self.energy_of_pseudoknots(sequence, p),
        }
    }

    /// The free energy of a structure: its units and the duplex initiation
    /// of its complexes. The first unit that cannot be evaluated ends the
    /// evaluation with its error.
    fn energy_of_structure<T: LoopDecomposition>(&self,
        sequence: &[Base],
        structure: &T,
    ) -> Result<i32, EnergyError> {
        let mut total = Ok(0);
        structure.for_each_unit(|u| {
            let Ok(sum) = total else { return };
            total = self.energy_of_unit(sequence, u).map(|e| sum + e);
        });
        Ok(total? + self.energy_of_complex_initiations(structure))
    }
}

/// The parts of the energy of each unit, for output and training: each
/// part is passed to `note` with its energy, and they sum to the energy of
/// the unit. The same rules as `EnergyModel`, which evaluates without notes.
pub trait EnergyTerms: EnergyModel {
    /// The free energy of a loop, and its parts.
    fn terms_of_loop(&self, sequence: &[Base], l: &Loop, note: &mut Note) -> Result<i32, EnergyError>;

    /// The free energy of the loops of pseudoknots, and its parts.
    fn terms_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots, note: &mut Note) -> Result<i32, EnergyError>;

    /// The free energy of a unit of either kind, and its parts.
    fn terms_of_unit(&self, sequence: &[Base], u: &EvalUnit, note: &mut Note) -> Result<i32, EnergyError> {
        match u {
            EvalUnit::Loop(l) => self.terms_of_loop(sequence, l, note),
            EvalUnit::Pseudoknots(p) => self.terms_of_pseudoknots(sequence, p, note),
        }
    }
}

/// The parts of the energy of a structure, and its duplex initiation: for
/// tests, which compare them with the energy.
#[cfg(test)]
pub(crate) fn energy_terms<M: EnergyTerms, T: LoopDecomposition>(model: &M, sequence: &[Base], structure: &T,
) -> Result<Vec<(String, i32)>, EnergyError> {
    let mut terms = Vec::new();
    for u in structure.units() {
        model.terms_of_unit(sequence, &u, &mut |t, e| terms.push((t.to_string(), e)))?;
    }
    let initiations = model.energy_of_complex_initiations(structure);
    if initiations != 0 {
        terms.push((format!("Duplex initiation x {}", structure.complex_initiations()), initiations));
    }
    Ok(terms)
}

/// Checks that `structure` fits `sequence`: the same length, and strand
/// breaks and strand wraps at the same positions. Energy evaluation assumes
/// this without checking, so call this where both come from input.
pub fn check_sequence(sequence: &[Base], structure: &DotBracketVec) -> Result<(), EnergyError> {
    if sequence.len() != structure.len() {
        return Err(EnergyError::LengthMismatch {
            sequence: sequence.len(),
            structure: structure.len(),
        });
    }
    for (i, (&b, &d)) in sequence.iter().zip(structure.iter()).enumerate() {
        let fits = match b {
            Base::SB => d == DotBracket::STRAND_BREAK,
            Base::SW => d == DotBracket::STRAND_WRAP,
            _ => d != DotBracket::STRAND_BREAK && d != DotBracket::STRAND_WRAP,
        };
        if !fits {
            return Err(EnergyError::StrandMismatch(i));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::NucleotideVec;

    #[test]
    fn test_check_sequence() {
        let check = |seq: &str, db: &str| check_sequence(
            &NucleotideVec::try_from(seq).unwrap(),
            &DotBracketVec::try_from(db).unwrap(),
        );
        assert!(check("GGG+CCC", "(((+)))").is_ok());
        assert!(check("GGGAAACCC^", "(((...)))^").is_ok());
        assert!(matches!(check("GGGACCC", "(((.)))."), Err(EnergyError::LengthMismatch { .. })));
        assert!(matches!(check("GGG+CCC", "(((.)))"), Err(EnergyError::StrandMismatch(3))));
        assert!(matches!(check("GGG+CCC", "(((^)))"), Err(EnergyError::StrandMismatch(3))));
        assert!(matches!(check("GGGACCC", "(((+)))"), Err(EnergyError::StrandMismatch(3))));
    }

    #[test]
    fn terms_sum_to_the_energy() {
        use ff_structure::MultiPairTable;
        use crate::{Fuzzyfold, ViennaRNA};
        /// The energy, its terms, and the duplex initiations among them.
        fn check<M: EnergyTerms>(model: &M, seq: &str, db: &str, joins: usize) {
            let (s, p) = (NucleotideVec::try_from_rna(seq).unwrap(), MultiPairTable::try_from(db).unwrap());
            let terms = energy_terms(model, &s, &p).unwrap();
            assert_eq!(terms.iter().map(|t| t.1).sum::<i32>(), model.energy_of_structure(&s, &p).unwrap(), "{db}");
            let initiation = format!("Duplex initiation x {joins}");
            assert!(terms.iter().any(|t| t.0 == initiation), "{db}");
        }
        for (seq, db, joins) in [("GGGGAAA+UUUCCCC", "((((...+...))))", 1),
                                 ("GGGG+CCCCAAGGGG+CCCC", "((((+))))..((((+))))", 2)] {
            check(&Fuzzyfold::default(), seq, db, joins);
            check(&ViennaRNA::default(), seq, db, joins);
        }
        // Two hairpins joined by a kiss alone: one duplex initiation.
        check(&Fuzzyfold::default(), "GGGGAACCCCAACCCC+GGGGAAGGGGAACCCC", "((((..[[[[..))))+((((..]]]]..))))", 1);
    }
}
