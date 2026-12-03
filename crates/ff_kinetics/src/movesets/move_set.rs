
use ff_structure::DotBracketVec;
use ff_energy::EnergyError;
use ff_energy::NucleotideVec;

use crate::Move;

/// Why a move set cannot be built for a structure.
#[derive(Debug)]
pub enum MoveSetError {
    /// Kinetics support one strand without pseudoknots, linear or circular
    /// (at full length).
    Unsupported,
    /// The energy model cannot evaluate a loop.
    Energy(EnergyError),
}

impl std::fmt::Display for MoveSetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Unsupported => write!(f, "Kinetics support a single strand without pseudoknots, a circular strand at full length."),
            Self::Energy(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for MoveSetError {}

/// The moves of a structure, and their changes as moves are applied: what a
/// stochastic simulation needs from a move set.
///
/// The moves are partitioned into groups (in `LoopNeighbors`, the moves of
/// one kind in one loop), with indices from 0; groups can be empty. A move
/// changes a few groups, so a simulation keeps the rates by group and
/// computes again only those of the changed groups. A move set finds the
/// parts of the structure a move changes from the move itself.
pub trait MoveSet {
    /// The current structure.
    fn current_structure(&self) -> DotBracketVec;

    fn current_energy(&self) -> i32;

    /// The sequence, with the edits made so far (see `MoveTypes::a_to_i`).
    fn current_sequence(&self) -> &NucleotideVec;

    /// All groups, in the order of their indices.
    fn move_groups(&self) -> impl Iterator<Item = &[(Move, i32)]> + '_;

    /// The moves of a group, with their energy changes. Every move is in
    /// exactly one group.
    fn move_group(&self, g: usize) -> &[(Move, i32)];

    /// All moves, with their energy changes, group by group.
    fn propose_moves(&self) -> impl Iterator<Item = (Move, i32)> + '_ {
        self.move_groups().flatten().copied()
    }

    /// Apply a move, and return the groups whose moves changed (they may
    /// be listed more than once). Groups that are not listed are unchanged.
    fn apply_move(&mut self, mv: &Move) -> Vec<usize>;
}

/// A move set on a strand that grows at its 3' end, one base at a time, as
/// during transcription.
pub trait Elongation: MoveSet {
    /// The length of the full sequence.
    fn sequence_length(&self) -> usize;

    /// The length of the current structure.
    fn current_structure_length(&self) -> usize;

    /// Extend the structure by one unpaired base at its 3' end, with the
    /// changed groups as for `MoveSet::apply_move`.
    fn apply_extension(&mut self) -> Vec<usize>;
}
