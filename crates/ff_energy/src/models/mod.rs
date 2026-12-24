mod viennarna;
mod fuzzyfold;

pub use viennarna::*;
pub use fuzzyfold::*;

use crate::Base;
use crate::EnergyModel;
use crate::EnergyError;
use crate::EnergyTerms;
use crate::Note;
use crate::LoopDecomposition;
use crate::decomposition::Loop;
use crate::decomposition::Pseudoknots;

/// One of the two energy models, chosen at run time (e.g. on the command
/// line).
pub enum Model {
    Fuzzyfold(Fuzzyfold),
    ViennaRNA(ViennaRNA),
}

impl EnergyModel for Model {
    fn can_pair(&self, b1: Base, b2: Base) -> bool {
        match self {
            Model::Fuzzyfold(m) => m.can_pair(b1, b2),
            Model::ViennaRNA(m) => m.can_pair(b1, b2),
        }
    }

    fn min_hairpin_size(&self) -> usize {
        match self {
            Model::Fuzzyfold(m) => m.min_hairpin_size(),
            Model::ViennaRNA(m) => m.min_hairpin_size(),
        }
    }

    fn temperature(&self) -> f64 {
        match self {
            Model::Fuzzyfold(m) => m.temperature(),
            Model::ViennaRNA(m) => m.temperature(),
        }
    }

    fn energy_of_loop(&self, sequence: &[Base], l: &Loop) -> Result<i32, EnergyError> {
        match self {
            Model::Fuzzyfold(m) => m.energy_of_loop(sequence, l),
            Model::ViennaRNA(m) => m.energy_of_loop(sequence, l),
        }
    }

    fn energy_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots) -> Result<i32, EnergyError> {
        match self {
            Model::Fuzzyfold(m) => m.energy_of_pseudoknots(sequence, p),
            Model::ViennaRNA(m) => m.energy_of_pseudoknots(sequence, p),
        }
    }

    fn energy_of_complex_initiations<T: LoopDecomposition>(&self, structure: &T) -> i32 {
        match self {
            Model::Fuzzyfold(m) => m.energy_of_complex_initiations(structure),
            Model::ViennaRNA(m) => m.energy_of_complex_initiations(structure),
        }
    }
}

impl EnergyTerms for Model {
    fn terms_of_loop(&self, sequence: &[Base], l: &Loop, note: &mut Note) -> Result<i32, EnergyError> {
        match self {
            Model::Fuzzyfold(m) => m.terms_of_loop(sequence, l, note),
            Model::ViennaRNA(m) => m.terms_of_loop(sequence, l, note),
        }
    }

    fn terms_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots, note: &mut Note) -> Result<i32, EnergyError> {
        match self {
            Model::Fuzzyfold(m) => m.terms_of_pseudoknots(sequence, p, note),
            Model::ViennaRNA(m) => m.terms_of_pseudoknots(sequence, p, note),
        }
    }
}
