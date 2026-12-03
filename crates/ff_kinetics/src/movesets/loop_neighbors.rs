use std::fmt;
use std::sync::Arc;

use ff_energy::Base;
use ff_energy::EnergyModel;
use ff_energy::decomposition::Gap;
use ff_energy::NucleotideVec;
use ff_structure::DotBracketVec;
use ff_structure::MultiPairTable;

use crate::MoveSetError;
use crate::MoveSet;
use crate::Elongation;
use crate::Move;
use crate::Neighbors;
use crate::movesets::loop_table::LoopTable;
use crate::movesets::shifts::{three_way_shifts, four_way_shifts, four_way_loops};
use crate::MoveTypes;

/// The groups of a loop, one per kind of move: group `KINDS * l + kind` of
/// loop l.
const KINDS: usize = 5;
const ADD: usize = 0;
const DEL: usize = 1;
const THREE_WAY: usize = 2;
const FOUR_WAY: usize = 3;
const EDIT: usize = 4;

/// The moves of a loop: the pairs it can add, the deletes of its branches
/// (the pairs inside it), the shifts into its unpaired bases (three-way)
/// or of two of its pairs (four-way), and its A-to-I edit.
#[derive(Clone, Default)]
struct LoopMoves {
    add: Neighbors,
    del: Neighbors,
    three_way: Neighbors,
    four_way: Neighbors,
    edit: Option<(Move, i32)>,
}

impl LoopMoves {
    fn group(&self, kind: usize) -> &[(Move, i32)] {
        match kind {
            ADD => &self.add,
            DEL => &self.del,
            THREE_WAY => &self.three_way,
            FOUR_WAY => &self.four_way,
            EDIT => self.edit.as_slice(),
            _ => unreachable!("A loop has {KINDS} groups."),
        }
    }
}

/// The move set of a strand without pseudoknots: its loops (a
/// `LoopTable`) and the moves of each loop. A move changes a few loops;
/// only their moves, and the moves of the loops next to them that depend
/// on them, are computed again.
pub struct LoopNeighbors<E: EnergyModel> {
    loop_table: LoopTable<E>,
    /// The moves of each loop, by the loop index of the table (empty for
    /// stale loops).
    loops: Vec<LoopMoves>,
    types: MoveTypes,
}

impl<E: EnergyModel> LoopNeighbors<E> {
    pub fn loop_table(&self) -> &LoopTable<E> {
        &self.loop_table
    }

    /// The moves of a loop, from a new index on.
    fn moves_of(&mut self, idx: usize) -> &mut LoopMoves {
        if idx >= self.loops.len() {
            self.loops.resize_with(idx + 1, LoopMoves::default);
        }
        &mut self.loops[idx]
    }

    /// Activation energy -> for add moves it is delta-E
    /// We should be able to change this for alternative
    /// rate models, but do not break detailed balance.
    /// None if a new loop does not fit (see `LoopTable::fits`).
    fn get_add_activation_energy(&self,
        index: usize,
        i: usize,
        j: usize,
    ) -> Option<i32> {
        let ltab = &self.loop_table;
        let (combo, combo_energy) = ltab.get(index);
        let (outer, inner) = combo.split_loop(i, j);
        if !ltab.fits(&outer) || !ltab.fits(&inner) {
            return None;
        }
        let outer_energy = ltab.energy_of_loop(&outer);
        let inner_energy = ltab.energy_of_loop(&inner);
        Some((outer_energy + inner_energy) - combo_energy)
    }

    /// Returns how the free energy changes if the move is applied.
    fn get_del_activation_energy(&self,
        i: usize,
        j: usize,
    ) -> i32 {
        let (outer, outer_en) = self.loop_table.geti(i);
        let (inner, inner_en) = self.loop_table.geti(j);
        let combo = outer.join_loop(inner);
        let combo_energy = self.loop_table.energy_of_loop(&combo);
        combo_energy - (outer_en + inner_en)
    }

    /// The energy change of deleting the pair (i, j), i < j, stored with
    /// the loop that owns it: the loop outside of the pair.
    fn del_energy(&self, i: usize, j: usize) -> i32 {
        let del = Move::Del { i, j };
        self.loops[self.loop_table.loop_lookup(i)].del.iter()
            .find(|(mv, _)| *mv == del)
            .expect("A pair has a delete move.").1
    }

    /// The deletes of the branches of a loop (all pairs but the closing
    /// pair).
    fn del_of_loop(&self, index: usize) -> Neighbors {
        let (l, _) = self.loop_table.get(index);
        let pairs = l.index_pairs();
        let branches = &pairs[usize::from(l.closing().is_some())..];
        branches.iter().map(|&(i, j)| (Move::Del { i, j }, self.get_del_activation_energy(i, j))).collect()
    }

    fn add_of_loop(&self, index: usize) -> Neighbors {
        let (combo, _) = self.loop_table.get(index);
        let unpaired: Vec<usize> = combo.stretches().flat_map(|s| s.unpaired).collect();
        let mut neighbors = Vec::new();
        for (idx_i, &i) in unpaired.iter().enumerate() {
            for &j in &unpaired[idx_i + 1..] {
                if j <= i + self.loop_table.min_hairpin_size() {
                    continue;
                }
                if self.loop_table.can_pair(i, j)
                    && let Some(barrier) = self.get_add_activation_energy(index, i, j)
                {
                    neighbors.push((Move::Add { i, j }, barrier));
                }
            }
        }
        neighbors
    }

    /// The three-way and four-way shifts of a loop (none if they are off).
    fn shifts_of(&self, idx: usize) -> (Neighbors, Neighbors) {
        let three_way = if self.types.three_way { three_way_shifts(&self.loop_table, idx) } else { Vec::new() };
        let four_way = if self.types.four_way { four_way_shifts(&self.loop_table, idx) } else { Vec::new() };
        (three_way, four_way)
    }

    /// Compute all moves of a loop.
    fn compute_loop(&mut self, idx: usize) {
        let add = self.add_of_loop(idx);
        let del = self.del_of_loop(idx);
        let (three_way, four_way) = self.shifts_of(idx);
        let edit = if self.types.a_to_i { self.edit_of_loop(idx) } else { None };
        *self.moves_of(idx) = LoopMoves { add, del, three_way, four_way, edit };
    }

    /// The A-to-I edit of a loop, if it is a 1x1 interior loop with an A
    /// opposite a C, with its energy change (the I-C pair formed).
    fn edit_of_loop(&mut self, index: usize) -> Option<(Move, i32)> {
        let (l, l_en) = self.loop_table.get(index);
        if !matches!(l.gap(), Gap::None) || l.pairs().len() != 2 {
            return None;
        }
        let sides: Vec<_> = l.stretches().map(|s| s.unpaired).collect();
        let [a, b] = &sides[..] else { return None };
        if a.len() != 1 || b.len() != 1 {
            return None;
        }
        let (x, y) = (a.start, b.start);
        let seq = self.loop_table.sequence();
        let (i, j) = match (seq[x], seq[y]) {
            (Base::A, Base::C) => (x, y),
            (Base::C, Base::A) => (y, x),
            _ => return None,
        };
        let l_en = *l_en;
        let (outer, inner) = l.split_loop(x.min(y), x.max(y));
        self.loop_table.set_base(i, Base::IN);
        let paired = self.loop_table.energy_of_loop(&outer) + self.loop_table.energy_of_loop(&inner);
        self.loop_table.set_base(i, Base::A);
        Some((Move::Edit { i, j }, paired - l_en))
    }

    /// Compute the moves of changed loops again, after the loop table is
    /// updated, and return the changed groups. `loops` are new or replaced
    /// in place: all their moves change. `gone` loops are stale and have
    /// no moves. Of the loops next to them, the delete of the closing pair
    /// of a changed loop changes (the loop outside owns it), and the
    /// shifts, which depend on the loops on both sides of a pair.
    fn update_loops(&mut self, loops: &[usize], gone: &[usize]) -> Vec<usize> {
        let mut changed = Vec::new();
        for &l in gone {
            self.loops[l] = LoopMoves::default();
            changed.extend(KINDS * l..KINDS * (l + 1));
        }
        for &l in loops {
            self.compute_loop(l);
            changed.extend(KINDS * l..KINDS * (l + 1));
        }
        let mut next = Vec::new();
        for &l in loops {
            let (lp, _) = self.loop_table.get(l);
            // The loop outside of the closing pair owns its delete.
            if let Some((i, j)) = lp.closing() {
                let outer = self.loop_table.loop_lookup(i);
                if !loops.contains(&outer) {
                    let delta = self.get_del_activation_energy(i, j);
                    let del = Move::Del { i, j };
                    let entry = self.loops[outer].del.iter_mut()
                        .find(|(mv, _)| *mv == del)
                        .expect("The outer loop has the delete.");
                    entry.1 = delta;
                    changed.push(KINDS * outer + DEL);
                }
            }
            if !(self.types.three_way || self.types.four_way) {
                continue;
            }
            for (i, j) in lp.index_pairs() {
                for side in [self.loop_table.loop_lookup(i), self.loop_table.loop_lookup(j)] {
                    if !loops.contains(&side) && !next.contains(&side) {
                        next.push(side);
                    }
                }
            }
        }
        if self.types.three_way || self.types.four_way {
            for l in next {
                let (three_way, four_way) = self.shifts_of(l);
                self.loops[l].three_way = three_way;
                self.loops[l].four_way = four_way;
                changed.extend([KINDS * l + THREE_WAY, KINDS * l + FOUR_WAY]);
            }
        }
        changed
    }

    pub(crate) fn apply_ext_move(&mut self) -> Vec<usize> {
        let index = self.loop_table.loop_lookup(0);
        let (old, _) = self.loop_table.get(index);
        let new = old.extended();
        let new_en = self.loop_table.energy_of_loop(&new);
        let _ = self.loop_table.insert_loopentry(Some(index), (new, new_en));
        self.loop_table.extend_lookup(index);
        self.update_loops(&[index], &[])
    }

    pub(crate) fn apply_del_move(&mut self, i: usize, j: usize) -> Vec<usize> {
        let o_index = self.loop_table.loop_lookup(i);
        let i_index = self.loop_table.loop_lookup(j);
        let delta = self.del_energy(i, j);

        let (outer, o_en) = self.loop_table.get(o_index);
        let (inner, i_en) = self.loop_table.get(i_index);
        let combo = outer.join_loop(inner);
        let c_en = o_en + i_en + delta;
        debug_assert_eq!(c_en, self.loop_table.energy_of_loop(&combo));

        let c_index = self.loop_table.insert_loopentry(Some(o_index), (combo, c_en));
        self.loop_table.mark_stale(i_index);
        self.loop_table.update_lookup(c_index);
        if j != self.loop_table.delete_pair(i) {
            panic!("Inconsistent pair-list entry.");
        }
        self.update_loops(&[c_index], &[i_index])
    }

    pub(crate) fn apply_add_move(&mut self, i: usize, j: usize) -> Vec<usize> {
        let c_index = self.loop_table.loop_lookup(i);
        debug_assert_eq!(c_index, self.loop_table.loop_lookup(j),
            "Missing loop_lookup entry for j.");

        let (combo, _) = self.loop_table.get(c_index);
        let (outer, inner) = combo.split_loop(i, j);
        let o_en = self.loop_table.energy_of_loop(&outer);
        let i_en = self.loop_table.energy_of_loop(&inner);

        self.loop_table.insert_pair(i, j);
        let o_index = self.loop_table.insert_loopentry(Some(c_index), (outer, o_en));
        let i_index = self.loop_table.insert_loopentry(None, (inner, i_en));
        self.loop_table.update_lookup(o_index);
        self.loop_table.update_lookup(i_index);
        self.update_loops(&[o_index, i_index], &[])
    }

    /// Edit the A at i to I and add the pair (i, j).
    pub(crate) fn apply_edit_move(&mut self, i: usize, j: usize) -> Vec<usize> {
        self.loop_table.set_base(i, Base::IN);
        self.apply_add_move(i.min(j), i.max(j))
    }

    pub(crate) fn apply_three_way_shift_move(&mut self, mv: &Move) -> Vec<usize> {
        let (i, j) = mv.deleted_pair();
        let (p, q) = mv.added_pair();
        let o_index = self.loop_table.loop_lookup(i);
        let i_index = self.loop_table.loop_lookup(j);

        let (outer, _) = self.loop_table.get(o_index);
        let (inner, _) = self.loop_table.get(i_index);
        let (new_outer, new_inner) = outer.join_loop(inner).split_loop(p, q);
        let new_o_en = self.loop_table.energy_of_loop(&new_outer);
        let new_i_en = self.loop_table.energy_of_loop(&new_inner);

        let _ = self.loop_table.insert_loopentry(Some(o_index), (new_outer, new_o_en));
        let _ = self.loop_table.insert_loopentry(Some(i_index), (new_inner, new_i_en));
        self.loop_table.update_lookup(o_index);
        self.loop_table.update_lookup(i_index);
        if j != self.loop_table.delete_pair(i) {
            panic!("Inconsistent pair-list entry.");
        }
        self.loop_table.insert_pair(p, q);
        self.update_loops(&[o_index, i_index], &[])
    }

    pub(crate) fn apply_four_way_shift_move(&mut self, mv: &Move) -> Vec<usize> {
        let ((i, j), (k, l)) = mv.deleted_pairs();
        let ((p, q), (m, n)) = mv.added_pairs();
        let (center_idx, merge1_idx, merge2_idx, inside, outer1, outer2) =
            four_way_loops(&self.loop_table, mv);

        let inside_en = self.loop_table.energy_of_loop(&inside);
        let outer1_en = self.loop_table.energy_of_loop(&outer1);
        let outer2_en = self.loop_table.energy_of_loop(&outer2);
        let in_idx = self.loop_table.insert_loopentry(Some(center_idx), (inside, inside_en));
        let o1_idx = self.loop_table.insert_loopentry(Some(merge1_idx), (outer1, outer1_en));
        let o2_idx = self.loop_table.insert_loopentry(Some(merge2_idx), (outer2, outer2_en));
        self.loop_table.update_lookup(in_idx);
        self.loop_table.update_lookup(o1_idx);
        self.loop_table.update_lookup(o2_idx);
        if j != self.loop_table.delete_pair(i) {
            panic!("Inconsistent pair-list entry.");
        }
        if l != self.loop_table.delete_pair(k) {
            panic!("Inconsistent pair-list entry.");
        }
        self.loop_table.insert_pair(p, q);
        self.loop_table.insert_pair(m, n);
        self.update_loops(&[in_idx, o1_idx, o2_idx], &[])
    }
}

impl<E: EnergyModel> Clone for LoopNeighbors<E> {
    fn clone(&self) -> Self {
        Self {
            loop_table: self.loop_table.clone(),
            loops: self.loops.clone(),
            types: self.types,
        }
    }
}

impl<E: EnergyModel> fmt::Display for LoopNeighbors<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.loop_table)
    }
}

impl<E: EnergyModel> From<(LoopTable<E>, MoveTypes)> for LoopNeighbors<E> {
    fn from((loop_table, types): (LoopTable<E>, MoveTypes)) -> Self {
        let mut moves = LoopNeighbors { loop_table, loops: Vec::new(), types };
        for l in 0..moves.loop_table.loops_len() {
            moves.compute_loop(l);
        }
        moves
    }
}

impl<E: EnergyModel> TryFrom<(NucleotideVec, &MultiPairTable, Arc<E>, MoveTypes)>
for LoopNeighbors<E>
{
    type Error = MoveSetError;

    fn try_from((sequence, pairings, model, shifts):
        (NucleotideVec, &MultiPairTable, Arc<E>, MoveTypes)
    ) -> Result<Self, Self::Error> {
        let ltab = LoopTable::try_from((sequence, pairings, model))?;
        Ok(LoopNeighbors::from((ltab, shifts)))
    }
}

impl<E: EnergyModel> MoveSet for LoopNeighbors<E> {

    fn current_structure(&self) -> DotBracketVec {
        DotBracketVec::from(self.loop_table())
    }

    fn current_energy(&self) -> i32 {
        self.loop_table().energy()
    }

    fn current_sequence(&self) -> &NucleotideVec {
        self.loop_table().sequence()
    }

    fn move_groups(&self) -> impl Iterator<Item = &[(Move, i32)]> + '_ {
        self.loops.iter().flat_map(|m| (0..KINDS).map(|kind| m.group(kind)))
    }

    fn move_group(&self, g: usize) -> &[(Move, i32)] {
        self.loops[g / KINDS].group(g % KINDS)
    }

    fn apply_move(&mut self, mv: &Move) -> Vec<usize> {
        match *mv {
            Move::Add { i, j } => self.apply_add_move(i, j),
            Move::Del { i, j } => self.apply_del_move(i, j),
            Move::ShiftIK { .. } | Move::ShiftJK { .. } => self.apply_three_way_shift_move(mv),
            Move::ShiftIKLJ { .. } | Move::ShiftILJK { .. } => self.apply_four_way_shift_move(mv),
            Move::Edit { i, j } => self.apply_edit_move(i, j),
        }
    }
}

impl<E: EnergyModel> Elongation for LoopNeighbors<E> {
    fn sequence_length(&self) -> usize {
        self.loop_table().sequence_length()
    }

    fn current_structure_length(&self) -> usize {
        self.loop_table().lookup_len()
    }

    fn apply_extension(&mut self) -> Vec<usize> {
        self.apply_ext_move()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ff_structure::MultiPairTable;
    use ff_energy::Fuzzyfold;
    use ff_energy::NucleotideVec;
    use ff_energy::parameters::RNA_TURNER_2004;
    use std::collections::HashSet;
    use crate::MoveSet;
    use ff_energy::EnergyModel;

    use crate::movesets::loop_table::table;

    fn turner() -> Fuzzyfold {
        Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0)
    }

    #[test]
    fn test_add_then_del_roundtrip() {
        let ltab = table(turner(), "GCUAACAACGGUCA", "..(.......)...");
        let mut adm = LoopNeighbors::from((ltab, MoveTypes { three_way: true, four_way: false, a_to_i: false }));

        // Collect the moves first: applying them changes the move set.
        let neighbors: Vec<(Move, i32)> = adm.propose_moves().collect();

        for (mv, de) in neighbors {
            let en0 = adm.current_energy();
            let _ = adm.apply_move(&mv);
            // The delta of a shift move is its barrier, not the energy change.
            if matches!(mv, Move::Add { .. } | Move::Del { .. }) {
                assert_eq!(adm.current_energy(), en0 + de, "{mv:?}");
            }
            let _ = adm.apply_move(&mv.inverse());
            assert_eq!(adm.current_energy(), en0, "roundtrip energy mismatch");
        }
    }

    #[test]
    fn test_development_bug01() {
        let ltab = table(turner(), "GCAUAGCCCA", "..........");
        let exp_nb1: Vec<(Move, i32)> = 
            vec![(Move::Add { i: 0, j: 6 }, 380),
                 (Move::Add { i: 0, j: 7 }, 390),
                 (Move::Add { i: 0, j: 8 }, 360),
                 (Move::Add { i: 1, j: 5 }, 430),
                 (Move::Add { i: 3, j: 9 }, 560)];

        let mut adm = LoopNeighbors::from((ltab, MoveTypes { three_way: true, four_way: false, a_to_i: false }));
        let en1 = adm.current_energy();
        let nb1: Vec<_> = adm.propose_moves().collect();
        assert_eq!(exp_nb1, nb1);

        let _ = adm.apply_move(&Move::Add { i: 0, j: 7 });
        let _ = adm.apply_move(&Move::ShiftIK { i: 0, j: 7, k: 6 });
        let _ = adm.apply_move(&Move::Del { i: 0, j: 6 });
        assert_eq!(en1, adm.current_energy());
        assert_eq!(exp_nb1, adm.propose_moves().collect::<Vec<_>>());
    }

    #[test]
    fn test_development_bug02() {
        let ltab = table(turner(), "GUACACGUCG", "..........");
        let mut adm = LoopNeighbors::from((ltab, MoveTypes { three_way: true, four_way: false, a_to_i: false }));
        let en1 = adm.current_energy();
        let nb1: Vec<_> = adm.propose_moves().collect();

        let _ = adm.apply_move(&Move::Add { i: 0, j: 8 });
        let _ = adm.apply_move(&Move::ShiftIK { i: 0, j: 8, k: 5 });
        let _ = adm.apply_move(&Move::Del { i: 0, j: 5 });
        assert_eq!(en1, adm.current_energy());
        let mut after: Vec<_> = adm.propose_moves().collect();
        let mut before = nb1;
        after.sort_by_key(|&(mv, _)| format!("{mv:?}"));
        before.sort_by_key(|&(mv, _)| format!("{mv:?}"));
        assert_eq!(before, after);
    }


    #[test]
    fn test_development_bug03() {
        let model = Fuzzyfold::default();
        let sequence = NucleotideVec::try_from("GACGCUAUGU").unwrap();
        let pairings =       MultiPairTable::try_from("...(.....)").unwrap();
        let ltab = LoopTable::try_from((sequence, &pairings, Arc::new(model))).unwrap();
        let mut adm = LoopNeighbors::from((ltab, MoveTypes { three_way: true, four_way: false, a_to_i: false }));
        let nb1: Vec<_> = adm.propose_moves().collect();

        let pp1 = Move::Add { i: 4, j: 8 };
        let pp2 = Move::Del { i: 3, j: 9 };
        let pp3 = Move::ShiftIK { i: 3, j: 9, k: 7 };
        let pp4 = Move::ShiftJK { i: 3, j: 9, k: 0 };
        let pp5 = Move::ShiftJK { i: 3, j: 9, k: 1 };

        let ad1 = Move::Add { i: 1, j: 5 };
        let ad2 = Move::Add { i: 1, j: 7 };
        let ad3 = Move::Add { i: 2, j: 8 };
        let ad4 = Move::Add { i: 3, j: 7 };
        let ad5 = Move::ShiftJK { i: 0, j: 9, k: 1 };
        let ad6 = Move::ShiftJK { i: 0, j: 9, k: 3 };
        let ad7 = Move::ShiftIK { i: 0, j: 9, k: 4 };
        let ad8 = Move::ShiftIK { i: 0, j: 9, k: 5 };
        let ad9 = Move::ShiftIK { i: 0, j: 9, k: 7 };
        let ad0 = Move::Del { i: 0, j: 9 };

        let expected: HashSet<_> = [pp1, pp2, pp3, pp4, pp5].into_iter().collect();
        let actual: HashSet<_> = nb1.iter().map(|(mv, _)| mv).cloned().collect();
        assert_eq!(actual, expected);

        // The moves of "(........)".
        let _ = changed_groups(&mut adm, &Move::ShiftJK{ i: 3, j: 9, k: 0 });
        let expected: HashSet<_> = [pp1, ad1, ad2, ad3, ad4, ad5, ad6, ad7, ad8, ad9, ad0].into_iter().collect();
        let actual: HashSet<_> = adm.propose_moves().map(|(mv, _)| mv).collect();
        assert_eq!(actual, expected);
    }

    #[test]
    fn test_development_bug04() {
        let model = Fuzzyfold::default();
        let sequence = NucleotideVec::try_from_rna("AAAGCAAAAGCAAAAAAGAAAC").unwrap();
        let pairings =       MultiPairTable::try_from("...((....))......(...)").unwrap();
        let ltab = LoopTable::try_from((sequence, &pairings, Arc::new(model))).unwrap();
        let mut adm = LoopNeighbors::from((ltab, MoveTypes::SHIFTS));
        let nb1: Vec<_> = adm.propose_moves().collect();
        let pp1 = Move::Del { i: 4, j: 9 };
        let pp2 = Move::Del { i: 17, j: 21 };
        let pp3 = Move::Del { i: 3, j: 10 };
        let pp4 = Move::ShiftILJK { i: 3, j: 10, k: 17, l: 21 };

        let am1 = Move::Del { i: 3, j: 21 };
        let am2 = Move::Del { i: 10, j: 17 };
        let am3 = Move::ShiftIKLJ { i: 3, j: 21, k: 10, l: 17 };

        let expected: HashSet<_> = [pp1, pp2, pp3, pp4].into_iter().collect();
        let actual: HashSet<_> = nb1.iter().map(|(mv, _)| mv).cloned().collect();
        assert_eq!(actual, expected);

        let _ = changed_groups(&mut adm, &pp4);
        let expected: HashSet<_> = [pp1, am1, am2, am3].into_iter().collect();
        let actual: HashSet<_> = adm.propose_moves().map(|(mv, _)| mv).collect();
        assert_eq!(actual, expected);
    }

    /// Apply a move: groups that are not listed as changed have the same
    /// moves as before. Returns the changed groups.
    fn changed_groups<E: EnergyModel>(adm: &mut LoopNeighbors<E>, mv: &Move) -> Vec<usize> {
        let before: Vec<Vec<(Move, i32)>> = adm.move_groups().map(|group| group.to_vec()).collect();
        let changed = adm.apply_move(mv);
        for (g, moves) in before.iter().enumerate() {
            if !changed.contains(&g) {
                assert_eq!(adm.move_group(g), &moves[..], "group {g} after {mv:?}");
            }
        }
        for g in before.len()..adm.move_groups().count() {
            assert!(changed.contains(&g) || adm.move_group(g).is_empty(), "new group {g} after {mv:?}");
        }
        changed
    }

    /// After every move of a random walk, the groups that are not listed
    /// as changed are unchanged, and the moves are those built from scratch.
    #[test]
    fn unchanged_groups_after_moves() {
        use rand::{RngExt, SeedableRng};
        use rand::rngs::StdRng;
        let model = Arc::new(Fuzzyfold::default());
        let types = MoveTypes { a_to_i: true, ..MoveTypes::SHIFTS };
        let mut rng = StdRng::seed_from_u64(5);
        for (seq, db) in [
            ("GGGAGCUAAAGCUCCCAUCGGCAUUAGCCGAUGGGAAAGCAUCC", "((((((....))))))............................"),
            ("GCGACGCAAAAGCGCCGCAAGCGACGCAAAAGCGCCGC", "(((.(((....))).)))..(((.(((....))).)))"),
            ("GCGCAAAAGCGCAAAAAGCGCUUUUGCGC^", ".............................^"),
        ] {
            let pairs = MultiPairTable::try_from(db).unwrap();
            let sequence = NucleotideVec::try_from(seq).unwrap();
            let mut adm = LoopNeighbors::try_from((sequence, &pairs, model.clone(), types)).unwrap();
            for _ in 0..500 {
                let moves: Vec<_> = adm.propose_moves().collect();
                let (mv, _) = moves[rng.random_range(0..moves.len())];
                let _ = changed_groups(&mut adm, &mv);
                let pairs = MultiPairTable::try_from(&adm.current_structure()).unwrap();
                let fresh = LoopNeighbors::try_from((adm.current_sequence().clone(), &pairs, model.clone(), types)).unwrap();
                let a: HashSet<_> = adm.propose_moves().collect();
                let b: HashSet<_> = fresh.propose_moves().collect();
                assert_eq!(a, b, "{}", adm.current_structure());
            }
        }
    }

    #[test]
    fn a_to_i_edit_of_a_1x1_loop() {
        let model = Arc::new(Fuzzyfold::default());
        let seq = "GCGACGCAAAAGCGCCGC";
        let db = "(((.(((....))).)))";
        let pairs = MultiPairTable::try_from(db).unwrap();
        let sequence = NucleotideVec::try_from(seq).unwrap();
        let types = MoveTypes { a_to_i: true, ..MoveTypes::SHIFTS };

        // Proposed only with edits on, for the A at 3 opposite the C at 14.
        let none = LoopNeighbors::try_from((sequence.clone(), &pairs, model.clone(), MoveTypes::SHIFTS)).unwrap();
        assert!(none.propose_moves().all(|(mv, _)| !matches!(mv, Move::Edit { .. })));
        let mut moves = LoopNeighbors::try_from((sequence, &pairs, model.clone(), types)).unwrap();
        let edits: Vec<_> = moves.propose_moves().filter(|(mv, _)| matches!(mv, Move::Edit { .. })).collect();
        let [(edit, delta)] = edits[..] else { panic!("{edits:?}") };
        assert_eq!(edit, Move::Edit { i: 3, j: 14 });

        // The edit makes the I-C pair: energy and moves as built from scratch.
        let en0 = moves.current_energy();
        let _ = moves.apply_move(&edit);
        let edited = NucleotideVec::try_from("GCGICGCAAAAGCGCCGC").unwrap();
        let after = MultiPairTable::try_from("(((((((....)))))))").unwrap();
        assert_eq!(moves.loop_table().sequence(), &edited);
        assert_eq!(moves.current_structure().to_string(), "(((((((....)))))))");
        assert_eq!(moves.current_energy(), model.energy_of_structure(&edited, &after).unwrap());
        assert_eq!(moves.current_energy(), en0 + delta);
        let fresh = LoopNeighbors::try_from((edited, &after, model.clone(), types)).unwrap();
        let mut a: Vec<_> = moves.propose_moves().collect();
        let mut b: Vec<_> = fresh.propose_moves().collect();
        a.sort_by_key(|&(mv, _)| format!("{mv:?}"));
        b.sort_by_key(|&(mv, _)| format!("{mv:?}"));
        assert_eq!(a, b);
    }
}
