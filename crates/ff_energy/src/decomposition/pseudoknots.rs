//! Pseudoknots in the loop decomposition (see `loop_decomposition.rs`), in
//! five steps (`trace_pseudoknots`):
//!
//! 1. The loop graph: a vertex per loop, an edge per pair; the pairs on
//!    cycles form its blocks (`loop_graph.rs`).
//! 2. Blocks that share a strained segment of a loop form a pseudoknot: all
//!    blocks of a closed loop or a loop through a wrap, the blocks of an
//!    open loop whose spans overlap (`join_blocks`).
//! 3. Each loop, per pseudoknot with pairs on cycles there, is a
//!    pseudoloop (where cycles meet or close) or a link of a pseudostem (a
//!    cycle passes it) (`find_pseudoloops`).
//! 4. Pseudoknots that share a pseudoloop form one unit, a `Pseudoknots`
//!    (`join_pseudoknots`).
//! 5. Per unit, its pseudoloops (cut into arcs by the pseudostem ends), and
//!    the pseudostems of its pseudoknots: each walked from an end through its
//!    links to the other end, or around a ring (`build_units`,
//!    `walk_pseudostem`).

use std::fmt;

use ff_structure::MultiPairTable;
use ff_structure::MultiStruct;

use crate::decomposition::EvalUnit;
use crate::decomposition::Gap;
use crate::decomposition::Loop;
use crate::decomposition::disjoint_sets::DisjointSets;
use crate::decomposition::loop_graph::LoopGraph;

/// The loops of pseudoknots, evaluated together as one unit
/// (`EnergyModel::energy_of_pseudoknots`): the pseudoknots that share a
/// pseudoloop, with all of their pseudoloops and pseudostems. A pseudoknot is
/// made of blocks of the loop graph that share strained arcs (see
/// `join_blocks`); usually a unit holds one, but an open loop can hold
/// several side by side. The pseudoknots are numbered from 0 (`count`):
/// a pair of a pseudoloop names the pseudoknot whose pseudostem ends there
/// (`Pseudoloop::pseudoknot`), and a pseudostem end names its pseudoloop and
/// pair (`Pseudostem::at`). The links of the pseudostems are regular loops
/// (`EvalUnit::Loop`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Pseudoknots {
    /// Its pseudoloops, in the order of the loop graph.
    pub pseudoloops: Vec<Pseudoloop>,
    /// Its pseudostems, in the order of their first end; those of a ring last.
    pub pseudostems: Vec<Pseudostem>,
}

impl Pseudoknots {
    /// The number of its pseudoknots: one more than the highest label of
    /// its pseudoloops, or one for a ring.
    pub fn count(&self) -> usize {
        self.pseudoloops.iter().flat_map(|l| l.pseudoknot.iter().flatten()).max().map_or(1, |&k| k + 1)
    }

    /// The pseudoknot of pseudostem s: the label of the pair at its first end,
    /// or 0 for a ring (a unit of its own).
    pub fn pseudoknot_of(&self, s: &Pseudostem) -> usize {
        s.at[0].map_or(0, |(v, t)| self.pseudoloops[v].pseudoknot[t].expect("A pseudostem end is labelled."))
    }

    /// The pseudostems of pseudoknot k.
    pub fn pseudostems_of(&self, k: usize) -> impl Iterator<Item = &Pseudostem> + '_ {
        self.pseudostems.iter().filter(move |s| self.pseudoknot_of(s) == k)
    }

    /// The pseudoloops of pseudoknot k, as indices of `pseudoloops`.
    pub fn loops_of(&self, k: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.pseudoloops.len())
            .filter(move |&v| self.pseudoloops[v].pseudoknot.contains(&Some(k)))
    }
}

impl fmt::Display for Pseudoknots {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:<8} {} pseudoknots, {} loops, {} pseudostems", "Pseudoknots", self.count(),
            self.pseudoloops.len(), self.pseudostems.len())?;
        // With "{:#}", also list its loops.
        if f.alternate() {
            for l in &self.pseudoloops {
                write!(f, "\n  {}", l.traced)?;
            }
        }
        Ok(())
    }
}

/// A pseudoloop: a loop of a `Pseudoknots` that is not a link of a pseudostem.
/// Its pseudostem ends cut it into arcs (see [`Pseudoloop::arcs`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pseudoloop {
    pub traced: Loop,
    /// Per pair in loop order, the pseudoknot (numbered as in
    /// `Pseudoknots::count`) whose pseudostem ends there, or None: a branch,
    /// or a pair of another pseudoknot whose pseudostem passes through this
    /// loop (for that pseudoknot, the loop is a link). The second case
    /// occurs only in an open loop, with the other pseudoknot's span beside
    /// the spans of the pseudoknots that end here (see the test
    /// `link_of_another_pseudoknot`). The methods here only compare them.
    pub pseudoknot: Vec<Option<usize>>,
}

impl Pseudoloop {
    /// The arcs strained by pseudoknot k (as in `pseudoknot`): from each of
    /// its pseudostem ends to the next in loop order, as indices of pairs; in a
    /// closed loop (or the loop through a wrap) also from the last back to
    /// the first. An arc holds the segments after `from` up to `to`, and the
    /// branches between them.
    pub fn arcs(&self, k: usize) -> Vec<(usize, usize)> {
        let ends: Vec<usize> = (0..self.pseudoknot.len())
            .filter(|&t| self.pseudoknot[t] == Some(k))
            .collect();
        let mut arcs: Vec<_> = ends.windows(2).map(|w| (w[0], w[1])).collect();
        let closed = !matches!(self.traced.gap(), Gap::Open { .. });
        if closed && let (Some(&first), Some(&last)) = (ends.first(), ends.last()) {
            arcs.push((last, first));
        }
        arcs
    }

    /// Per segment (in the order of `Loop::segments`: the segment before
    /// each pair, and for an open loop the one after the last), true if it
    /// lies in a strained arc.
    pub fn strained(&self) -> Vec<bool> {
        let n = self.pseudoknot.len();
        let open = matches!(self.traced.gap(), Gap::Open { .. });
        let mut strained = vec![false; n + usize::from(open)];

        // The pseudoknots that end here, each once.
        let mut pseudoknots: Vec<usize> = self.pseudoknot.iter().flatten().copied().collect();
        pseudoknots.sort_unstable();
        pseudoknots.dedup();
        for (from, to) in pseudoknots.into_iter().flat_map(|k| self.arcs(k)) {
            // The segments before the pairs after `from`, up to `to`.
            let count = (to + n - from - 1) % n + 1;
            (1..=count).for_each(|d| strained[(from + d) % n] = true);
        }
        strained
    }
}

/// A pseudostem: a chain of pairs on a cycle of the loop graph, linked by
/// the loops that its cycle passes (see `find_pseudoloops`): stacks, bulges
/// and interior loops, and multiloops and open loops that only the cycle
/// of this pseudostem passes. Its ends lie in pseudoloops, or it has none:
/// a chain closed into a ring, where both strands are circles that close
/// through its links. Close to a band (Rastegari & Condon 2007), but it
/// passes strand breaks and wraps.
///
/// A link keeps the helix stacked (rigid) if it is a stack, a bulge of one
/// base, or an interior loop of at most two unpaired bases on each side;
/// the other links are hinges. The hinges cut the pseudostem into rigid
/// pieces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pseudostem {
    /// Its pairs (i, j), i < j, in order from `ends[0]` to `ends[1]`;
    /// around a ring from the pair where its walk starts.
    pub pairs: Vec<(usize, usize)>,
    /// Its end pairs (i, j), i < j; one pair is both ends of a stem of one
    /// pair. For a ring, its pairs with the lowest and the highest 5' base.
    pub ends: [(usize, usize); 2],
    /// Where its ends lie: the pseudoloop (an index of
    /// `Pseudoknots::pseudoloops`) and the index of the pair there, per end;
    /// None for a ring.
    pub at: [Option<(usize, usize)>; 2],
    /// Its links that are hinges, each as its two sides from one pair of the
    /// pseudostem to the other: (unpaired bases, pairs passed), None for the
    /// side through the strand ends of an open loop. Hinge i lies between
    /// pieces i and i + 1 (around a ring, the last one before piece 0).
    pub hinges: Vec<[Option<(usize, usize)>; 2]>,
    /// The length of each rigid piece in pairs, a rigid link counting as its
    /// shorter side (a 1 x 1 interior loop as one pair, a bulge of one base
    /// as none), in order from
    /// `ends[0]` to `ends[1]`: hinges + 1 pieces. Around a ring as many as
    /// hinges, from the pair after a hinge (none for a ring without
    /// hinges).
    pub pieces: Vec<usize>,
}

/// The units of a structure with crossing pairs (steps 1 to 5, see the
/// module doc). The loops that are no pseudoloop (on no cycle, or links of
/// pseudostems) go to `f` as `EvalUnit::Loop`, then the units of pseudoknots.
pub(super) fn trace_pseudoknots<F: FnMut(&EvalUnit)>(mpt: &MultiPairTable, f: &mut F) {
    let graph = LoopGraph::from(mpt);
    let (pk_of, pseudoknots) = graph.join_blocks();
    let pseudoloops = graph.find_pseudoloops(&pk_of, pseudoknots);
    for (l, of) in graph.loops.iter().zip(&pseudoloops) {
        if of.is_empty() {
            f(&EvalUnit::Loop(l.clone()));
        }
    }
    let (place, units) = join_pseudoknots(&pseudoloops, pseudoknots);
    for unit in graph.build_units(mpt, &pk_of, &pseudoloops, &place, units) {
        f(&EvalUnit::Pseudoknots(unit));
    }
}

impl LoopGraph {
    /// Step 2: the pseudoknot of each block, and their number. Blocks that
    /// share a strained segment of a loop form one (see `shared_blocks`).
    /// Which loops are pseudoloops does not matter here: a loop with the pairs
    /// of one block joins nothing.
    fn join_blocks(&self) -> (Vec<usize>, usize) {
        let mut joined = DisjointSets::new(self.blocks);
        for (v, l) in self.loops.iter().enumerate() {
            let blocks: Vec<Option<usize>> = (0..l.pairs().len()).map(|t| self.block_at(v, t)).collect();
            shared_blocks(l.gap(), &blocks).into_iter().for_each(|(a, b)| joined.union(a, b));
        }
        joined.labels()
    }
}

/// The blocks of a loop that share a strained segment, as pairs to join
/// into one pseudoknot. In a closed loop (or the loop through a wrap), all
/// of its blocks; in an open loop, the blocks whose spans (first to last
/// pair in loop order) overlap.
fn shared_blocks(gap: Gap, blocks: &[Option<usize>]) -> Vec<(usize, usize)> {
    if !matches!(gap, Gap::Open { .. }) {
        let mut present = blocks.iter().flatten();
        let Some(&a) = present.next() else { return Vec::new() };
        return present.filter(|&&b| b != a).map(|&b| (a, b)).collect();
    }
    // In loop order: `reach` is the last pair of the overlapping spans so
    // far, and one of their blocks.
    let mut shared = Vec::new();
    let mut reach: Option<(usize, usize)> = None;
    for (t, b) in blocks.iter().enumerate().filter_map(|(t, b)| b.map(|b| (t, b))) {
        if blocks[..t].contains(&Some(b)) {
            continue;
        }
        let last = blocks.iter().rposition(|&x| x == Some(b)).unwrap();
        reach = match reach {
            Some((end, a)) if t < end => {
                shared.push((a, b));
                Some((end.max(last), a))
            }
            _ => Some((last, b)),
        };
    }
    shared
}

impl LoopGraph {
    /// Step 3: per loop, the pseudoknots it is a pseudoloop of, by the number
    /// of their pairs on cycles there:
    ///
    /// - 3 or more: a pseudoloop, where cycles of the pseudoknot meet.
    /// - 2: a link of a pseudostem, if the pseudoknot has a junction (a loop
    ///   with 3 or more of its pairs) or the loop is a stack, bulge or interior
    ///   loop. Otherwise the pseudoknot is a lone cycle, and the loop is a
    ///   pseudoloop if it holds apart at least two strand ends (see
    ///   `holds_apart`): where the cycle closes. A lone cycle with no such loop
    ///   is a pseudostem closed into a ring.
    fn find_pseudoloops(&self, pk_of: &[usize], pseudoknots: usize) -> Vec<Vec<usize>> {
        // Per loop, its pseudoknots and the number of their pairs there.
        let on_cycles: Vec<Vec<(usize, usize)>> = self.loops.iter().enumerate().map(|(v, l)| {
            let mut c: Vec<(usize, usize)> = Vec::new();
            for k in (0..l.pairs().len()).filter_map(|t| self.block_at(v, t).map(|b| pk_of[b])) {
                match c.iter_mut().find(|e| e.0 == k) {
                    Some(e) => e.1 += 1,
                    None => c.push((k, 1)),
                }
            }
            c
        }).collect();
        let mut junction = vec![false; pseudoknots];
        on_cycles.iter().flatten().filter(|e| e.1 >= 3).for_each(|e| junction[e.0] = true);
        on_cycles.iter().enumerate().map(|(v, c)| {
            let l = &self.loops[v];
            let helix = matches!(l.gap(), Gap::None | Gap::Wrap { .. }) && l.pairs().len() == 2;
            c.iter().filter(|&&(k, n)| n > 2 || !(helix || junction[k] || self.holds_apart(v) < 2))
                .map(|(k, _)| *k).collect()
        }).collect()
    }
}

impl LoopGraph {
    /// What loop `v` holds apart: its strand end (if open), and each branch
    /// whose far side reaches a strand end. Where a lone cycle holds two of
    /// them apart, it is held in place: without the loop (or the branch), two
    /// strand ends would meet in one loop, and the cycle would open. Strand
    /// wraps do not count: which loop passes the wrap depends on where the
    /// circle is cut.
    fn holds_apart(&self, v: usize) -> usize {
        let holds = |u: usize| matches!(self.loops[u].gap(), Gap::Open { .. });
        let mut n = usize::from(holds(v));
        let mut adjacent = vec![Vec::new(); self.loops.len()];
        for (e, &[(a, _), (b, _)]) in self.half_edges.iter().enumerate() {
            adjacent[a].push((e, b));
            adjacent[b].push((e, a));
        }
        for &(e, far) in &adjacent[v] {
            if self.block[e].is_some() {
                continue;
            }
            // The far side of a bridge: the loops reached without it.
            let mut seen = vec![false; self.loops.len()];
            let mut stack = vec![far];
            seen[far] = true;
            let mut reaches = false;
            while let Some(u) = stack.pop() {
                reaches |= holds(u);
                for &(g, w) in &adjacent[u] {
                    if g != e && !seen[w] {
                        seen[w] = true;
                        stack.push(w);
                    }
                }
            }
            n += usize::from(reaches);
        }
        n
    }
}

/// Step 4: pseudoknots that share a pseudoloop are one unit. Per
/// pseudoknot, its unit and its number there (in the order of their index);
/// and the number of units.
fn join_pseudoknots(pseudoloops: &[Vec<usize>], pseudoknots: usize) -> (Vec<(usize, usize)>, usize) {
    let mut joined = DisjointSets::new(pseudoknots);
    for of in pseudoloops {
        if let Some((&first, rest)) = of.split_first() {
            rest.iter().for_each(|&k| joined.union(first, k));
        }
    }
    let (unit_of, units) = joined.labels();
    let mut count = vec![0; units];
    let place = unit_of.iter().map(|&u| {
        count[u] += 1;
        (u, count[u] - 1)
    }).collect();
    (place, units)
}

impl LoopGraph {
    /// Step 5: the units (see `join_pseudoknots` for `place`). Per unit, its
    /// pseudoloops (in the order of the loop graph), labelled with its
    /// pseudoknots, and its pseudostems: walked from each end not yet
    /// reached, in loop order (see `walk_pseudostem`). A pseudoknot without
    /// pseudoloops is a ring, walked from its first pair.
    fn build_units(&self, mpt: &MultiPairTable, pk_of: &[usize], pseudoloops: &[Vec<usize>],
        place: &[(usize, usize)], units: usize,
    ) -> Vec<Pseudoknots> {
        let mut out: Vec<Pseudoknots> = (0..units).map(|_| Pseudoknots::default()).collect();
        // The pseudoloops; the pseudostem end at each pair, if any.
        let pk_at = |v: usize, t: usize| self.block_at(v, t).map(|b| pk_of[b]);
        let end = |v: usize, t: usize| pk_at(v, t).filter(|k| pseudoloops[v].contains(k));
        // The index of each pseudoloop in its unit.
        let mut in_unit = vec![None; self.loops.len()];
        for (v, l) in self.loops.iter().enumerate() {
            let Some(&k) = pseudoloops[v].first() else { continue };
            let unit = &mut out[place[k].0];
            in_unit[v] = Some(unit.pseudoloops.len());
            let pseudoknot = (0..l.pairs().len()).map(|t| end(v, t).map(|k| place[k].1)).collect();
            unit.pseudoloops.push(Pseudoloop { traced: l.clone(), pseudoknot });
        }
        // The pseudostems with ends, then the rings.
        let mut reached: Vec<Vec<bool>> = self.loops.iter().map(|l| vec![false; l.pairs().len()]).collect();
        for v in (0..self.loops.len()).filter(|&v| in_unit[v].is_some()) {
            for t in 0..reached[v].len() {
                let Some(k) = end(v, t).filter(|_| !reached[v][t]) else { continue };
                let mut s = self.walk_pseudostem(mpt, pk_of, pseudoloops, k, (v, t));
                for &(w, u) in s.at.iter().flatten() {
                    reached[w][u] = true;
                }
                s.at = s.at.map(|e| e.map(|(w, u)| (in_unit[w].expect("A pseudostem ends in a pseudoloop."), u)));
                out[place[k].0].pseudostems.push(s);
            }
        }
        for (k, &(x, y)) in place.iter().enumerate() {
            if out[x].loops_of(y).next().is_some() {
                continue;
            }
            // All loops of a ring are links: start at its first pair.
            let start = (0..self.loops.len())
                .find_map(|v| (0..self.loops[v].pairs().len()).find(|&t| pk_at(v, t) == Some(k)).map(|t| (v, t)))
                .unwrap();
            out[x].pseudostems.push(self.walk_pseudostem(mpt, pk_of, pseudoloops, k, start));
        }
        debug_assert_eq!(out.iter().flat_map(|u| &u.pseudostems).map(|s| s.pairs.len()).sum::<usize>(),
            self.block.iter().flatten().count(), "Every pair on a cycle is in one pseudostem.");
        out
    }
}

/// The two sides of a link, from one of its pairs to the other and back
/// (see `Pseudostem::hinges`).
type Sides = [Option<(usize, usize)>; 2];

impl LoopGraph {
    /// The pseudostem of pseudoknot k through pair t of loop v (`start`),
    /// walked: cross the pair to its other half-edge (see `half_edges`); in
    /// a link of k, continue with its other pair; stop at a pseudoloop (the
    /// other end), or back at the start (a ring). Its ends `at` are (loop,
    /// pair) of the loop graph.
    fn walk_pseudostem(&self, mpt: &MultiPairTable, pk_of: &[usize], pseudoloops: &[Vec<usize>], k: usize,
        start: (usize, usize),
    ) -> Pseudostem {
        let (mut pairs, mut links) = (Vec::new(), Vec::new());
        let mut at = start;
        loop {
            let e = self.pair_at[at.0][at.1];
            pairs.push(self.pairs[e]);
            let [x, y] = self.half_edges[e];
            let (w, u) = if x == at { y } else { x };
            if pseudoloops[w].contains(&k) {
                let (pieces, hinges) = pieces(links, false);
                let ends = [pairs[0], pairs[pairs.len() - 1]];
                return Pseudostem { pairs, ends, at: [Some(start), Some((w, u))], hinges, pieces };
            }
            // A link of k: its two pairs of k, a < b.
            let mut of_k = (0..self.loops[w].pairs().len())
                .filter(|&t| self.block_at(w, t).map(|b| pk_of[b]) == Some(k));
            let (Some(a), Some(b)) = (of_k.next(), of_k.next()) else { unreachable!("A link has two pairs of k.") };
            links.push(link(mpt, &self.loops[w], a, b));
            let next = if u == a { b } else { a };
            if (w, next) == start {
                let (pieces, hinges) = pieces(links, true);
                let ends = [*pairs.iter().min().unwrap(), *pairs.iter().max().unwrap()];
                return Pseudostem { pairs, ends, at: [None; 2], hinges, pieces };
            }
            at = (w, next);
        }
    }
}

/// The unpaired bases that the walk passes after base `b`, up to the next
/// paired base or strand end.
fn unpaired_after(mpt: &MultiPairTable, b: usize) -> usize {
    let mut unpaired = 0;
    let mut c = b + 1;
    loop {
        match (c < mpt.len()).then(|| mpt.get(c)) {
            Some(MultiStruct::Unpaired) => {
                unpaired += 1;
                c += 1;
            }
            Some(MultiStruct::StrandWrap) => c = mpt.strand_start(c),
            _ => return unpaired,
        }
    }
}

/// A link between its pairs a < b of loop l: whether it is rigid, and its
/// sides from a to b and from b to a (see `Pseudostem::hinges`).
fn link(mpt: &MultiPairTable, l: &Loop, a: usize, b: usize) -> (bool, Sides) {
    let pairs = l.pairs();
    let closed = matches!(l.gap(), Gap::None | Gap::Wrap { .. });
    // As (unpaired bases, pairs passed); in an open loop, the side back
    // through the strand ends is None.
    let side = |from: usize, to: usize| (closed || from < to).then(|| {
        let count = (to + pairs.len() - from - 1) % pairs.len() + 1;
        ((0..count).map(|d| unpaired_after(mpt, pairs[(from + d) % pairs.len()].1)).sum::<usize>(), count - 1)
    });
    let sides = [side(a, b), side(b, a)];
    let rigid = match sides {
        [Some((x, _)), Some((y, _))] if closed && pairs.len() == 2 => {
            // A stack or a bulge of one base, or an interior loop of up to
            // 2 x 2 (see `Pseudostem`).
            matches!((x.min(y), x.max(y)), (0, 0..=1) | (1..=2, 1..=2))
        }
        _ => false,
    };
    (rigid, sides)
}

/// The rigid pieces of a pseudostem (see `Pseudostem::pieces`) and its
/// hinges, from its links in order (see `link`); around a ring, from the
/// link after its first hinge.
fn pieces(mut links: Vec<(bool, Sides)>, ring: bool) -> (Vec<usize>, Vec<Sides>) {
    if ring && let Some(h) = links.iter().position(|l| !l.0) {
        links.rotate_left(h + 1);
    }
    let (mut pieces, mut hinges, mut n) = (Vec::new(), Vec::new(), 1);
    for &(rigid, sides) in &links {
        if rigid {
            // A rigid link keeps the helix stacked: its shorter side takes
            // the place of pairs (a 1 x 1 interior loop of one), the bases of
            // the longer side beyond it bulge out (a bulge of one base adds
            // none).
            n += 1 + sides.iter().flatten().map(|side| side.0).min().unwrap_or(0);
        } else {
            pieces.push(n);
            hinges.push(sides);
            n = 1;
        }
    }
    if !ring {
        pieces.push(n);
    }
    (pieces, hinges)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::decomposition::LoopDecomposition;

    #[test]
    fn strained_segments() {
        let pseudoloop = |gap: Gap, pseudoknot: Vec<Option<usize>>| Pseudoloop {
            traced: Loop::new(&vec![(0, 0); pseudoknot.len()][..], gap),
            pseudoknot,
        };
        let (a, b) = (Some(0), Some(1));
        let open = Gap::Open { five: 0, three: 99 };
        // An H-type: strained between its first and its last pair.
        assert_eq!(pseudoloop(open, vec![a, a, a, a]).strained(), [false, true, true, true, false]);
        // Two pseudoknots side by side: the linker between them is not.
        assert_eq!(pseudoloop(open, vec![a, a, a, a, b, b, b, b]).strained(),
            [false, true, true, true, false, true, true, true, false]);
        // A branch within a span is in strained segments.
        assert_eq!(pseudoloop(open, vec![a, None, a]).strained(), [false, true, true, false]);
        // A closed loop: every segment.
        assert_eq!(pseudoloop(Gap::None, vec![a, None, a]).strained(), [true, true, true]);
    }

    #[test]
    fn arcs_of_pseudoloops() {
        let pseudoloop = |gap: Gap, pseudoknot: Vec<Option<usize>>| Pseudoloop {
            traced: Loop::new(&vec![(0, 0); pseudoknot.len()][..], gap),
            pseudoknot,
        };
        let (a, b) = (Some(0), Some(1));
        let open = Gap::Open { five: 0, three: 99 };
        // An H-type: three strained arcs; the one through the strand ends is
        // free.
        assert_eq!(pseudoloop(open, vec![a, a, a, a]).arcs(0), [(0, 1), (1, 2), (2, 3)]);
        // Two pseudoknots side by side: the linker between them is free, with
        // the branch in it.
        let l = pseudoloop(open, vec![a, a, None, b, b]);
        assert_eq!((l.arcs(0), l.arcs(1)), (vec![(0, 1)], vec![(3, 4)]));
        // A closed loop with a branch: two strained arcs, one holds it.
        assert_eq!(pseudoloop(Gap::None, vec![a, None, a]).arcs(0), [(0, 2), (2, 0)]);
    }

    /// The units of pseudoknots of a structure.
    fn all_units(db: &str) -> Vec<Pseudoknots> {
        MultiPairTable::try_from(db).unwrap().units().into_iter()
            .filter_map(|r| match r { EvalUnit::Pseudoknots(r) => Some(r), _ => None })
            .collect()
    }

    /// The one unit of pseudoknots of a structure.
    fn unit(db: &str) -> Pseudoknots {
        let [r] = &all_units(db)[..] else { panic!("{db}") };
        r.clone()
    }

    /// Per loop of a unit: its gap and which segments are strained.
    fn strained(r: &Pseudoknots) -> Vec<(Gap, Vec<bool>)> {
        r.pseudoloops.iter().map(|l| (l.traced.gap(), l.strained())).collect()
    }

    /// The pseudostems of a unit: their first pair and their number of pairs.
    fn pseudostems(db: &str) -> Vec<((usize, usize), usize)> {
        let r = unit(db);
        let mut stems: Vec<_> = r.pseudostems.iter()
            .map(|s| (s.ends[0].min(s.ends[1]), s.pairs.len())).collect();
        stems.sort();
        stems
    }

    /// The pseudoloops of the first pseudoknot of a unit.
    fn loops(r: &Pseudoknots) -> Vec<usize> {
        r.loops_of(0).collect()
    }

    /// The rigid pieces and the number of hinges of each pseudostem.
    fn shapes(r: &Pseudoknots) -> Vec<(Vec<usize>, usize)> {
        r.pseudostems.iter().map(|s| (s.pieces.clone(), s.hinges.len())).collect()
    }

    #[test]
    fn pseudostem_closed_into_a_ring() {
        // Two circles joined by one stem: A 5..9 with B 11..25 (a bulge
        // 13..22 on B); beyond the ends of the stem, both strands close
        // through their wraps. All loops on the cycle are links: the stem
        // has no ends, and the unit no pseudoloops.
        let r = unit(".....(((((^))..........)))^");
        assert!(r.pseudoloops.is_empty());
        assert_eq!(r.count(), 1);
        // Two hinges, each with its sides: the bulge of 5 through the wraps,
        // and the bulge of 10. Around the ring after the bulge of 10: (8, 12)
        // and (9, 11), the bulge of 5, then (5, 25) to (7, 23).
        let hinges = vec![[Some((0, 0)), Some((5, 0))], [Some((10, 0)), Some((0, 0))]];
        // The walk starts at the first pair.
        let pairs = vec![(5, 25), (6, 24), (7, 23), (8, 12), (9, 11)];
        let ring = Pseudostem { pairs, ends: [(5, 25), (9, 11)], at: [None; 2], hinges, pieces: vec![2, 3] };
        assert_eq!(r.pseudostems, [ring]);
    }

    #[test]
    fn pieces_along_a_pseudostem() {
        // S1: 3 pairs, an interior loop of 3 x 5 (a hinge), 5 pairs.
        let r = unit(".(((...(((((....[[[[))))).....)))...]]]].");
        let s1 = r.pseudostems.iter().find(|s| s.pairs.len() == 8).unwrap();
        let expected = if s1.ends[0] == (1, 32) { vec![3, 5] } else { vec![5, 3] };
        assert_eq!((&s1.pieces, &s1.hinges), (&expected, &vec![[Some((5, 0)), Some((3, 0))]]));
    }

    #[test]
    fn pseudostems_of_pseudoknots() {
        assert_eq!(pseudostems("[[[....(((((]]]......)))))"), [((0, 14), 3), ((7, 25), 5)]);
        // Kissing hairpins: the kiss, and the hairpin stems joined through
        // the open loop between them (it has two pairs on the cycle).
        assert_eq!(pseudostems("((((((..[[[[..))))))....((((((..]]]]..))))))"),
            [((5, 14), 12), ((8, 35), 4)]);
        // Three crossing stems.
        assert_eq!(pseudostems("((((..[[[[..{{{{..))))..]]]]..}}}}"),
            [((0, 21), 4), ((6, 27), 4), ((12, 33), 4)]);
        // A pseudostem of one pair: both its ends are the same pair, seen from
        // its two sides; the hairpin in the strained segment is a branch.
        let r = unit("(((..[..)))..[..]]");
        let pairs: Vec<_> = r.pseudostems.iter().map(|s| s.pairs.len()).collect();
        assert_eq!(pairs, [3, 1]);
        assert_eq!(r.pseudostems[1].ends, [(5, 17), (5, 17)]);
    }

    #[test]
    fn shared_blocks_of_a_loop() {
        let (a, b, c, d) = (Some(0), Some(1), Some(2), Some(3));
        let open = Gap::Open { five: 0, three: 99 };
        // Crossing spans (an H-type): one pseudoknot.
        assert_eq!(shared_blocks(open, &[a, b, a, b]), [(0, 1)]);
        // Two H-types side by side: two.
        assert_eq!(shared_blocks(open, &[a, b, a, b, c, d, c, d]), [(0, 1), (2, 3)]);
        // A span inside another: one. Spans that only touch: two.
        assert_eq!(shared_blocks(open, &[a, b, b, a]), [(0, 1)]);
        assert!(shared_blocks(open, &[a, a, b, b]).is_empty());
        // A closed loop: all of its blocks.
        assert_eq!(shared_blocks(Gap::None, &[a, None, b, a]), [(0, 1)]);
        assert!(shared_blocks(Gap::None, &[a, a]).is_empty());
    }

    #[test]
    fn h_type() {
        // One open loop: the tails lead to the strand ends.
        let r = unit("((([[[)))...]]]");
        assert_eq!(r.count(), 1);
        assert_eq!((shapes(&r), loops(&r)), (vec![(vec![3], 0); 2], vec![0]));
        assert_eq!(strained(&r), vec![
            (Gap::Open { five: 0, three: 14 }, vec![false, true, true, true, false])]);
        assert_eq!(r.pseudoloops[0].pseudoknot, [Some(0); 4]);
        // The open loop visits (0, 8), (5, 12), (2, 6), (3, 14): the ends of
        // S1 are its pairs 0 and 2, those of S2 its pairs 1 and 3.
        let at: Vec<_> = r.pseudostems.iter().map(|s| s.at).collect();
        assert_eq!(at, [[Some((0, 0)), Some((0, 2))], [Some((0, 1)), Some((0, 3))]]);
    }

    #[test]
    fn kissing_hairpins() {
        // One strand: the open loop has two pairs on the cycle of the hairpin
        // stems, which close in the pseudoloop of the kiss. It is a link: the
        // hairpin stems are one pseudostem, the kiss the other.
        let r = unit("((((..[[[[..))))((((..]]]]..))))");
        assert_eq!(r.count(), 1);
        assert_eq!((shapes(&r), loops(&r)), (vec![(vec![4], 0), (vec![4, 4], 1)], vec![0]));
        assert_eq!(strained(&r), vec![(Gap::None, vec![true; 4])]);

        // Enclosed by a pair: the enclosing loop is a link too (a multiloop
        // with the closing pair as a branch). The same pseudoknot.
        let r = unit("(.((((..[[[[..))))((((..]]]]..)))).)");
        assert_eq!(r.count(), 1);
        assert_eq!((shapes(&r), loops(&r)), (vec![(vec![4], 0), (vec![4, 4], 1)], vec![0]));
        assert!(r.pseudoloops.iter().all(|l| l.traced.closing() != Some((0, 35))));

        // A nick in the linker: the stems are bridges, only the kiss and the
        // pseudoloop remain.
        let r = unit("((((..[[[[..))))+((((..]]]]..))))");
        assert_eq!(r.count(), 1);
        assert_eq!(r.pseudostems.len(), 1);
        assert_eq!(strained(&r), vec![(Gap::None, vec![true; 4])]);
        assert_eq!(r.pseudoloops[0].pseudoknot, [Some(0), None, Some(0), None]);
    }

    #[test]
    fn links_by_cycle_degree() {
        // A multiloop in S1 of an H-type, with a hairpin branch: S1 passes
        // it; one pseudoloop with three strained arcs.
        let r = unit("((((...))(([[[))))....]]]");
        assert_eq!(r.count(), 1);
        assert_eq!((shapes(&r), loops(&r)), (vec![(vec![2, 2], 1), (vec![3], 0)], vec![0]));
        assert_eq!(r.pseudoloops[0].arcs(0).len(), 3);
        // A K-type, linear or circular: the stems of the hairpins are one
        // pseudostem through the exterior loop or the loop through the wrap;
        // the pseudoloop is closed, with four strained arcs.
        for db in ["[[[...{{{...]]](((...}}}...)))", "[[[...{{{...]]](((...}}}...)))^"] {
            let r = unit(db);
            assert_eq!(r.count(), 1);
            assert_eq!((r.pseudostems.len(), loops(&r)), (2, vec![0]), "{db}");
            assert_eq!(r.pseudoloops[0].arcs(0).len(), 4, "{db}");
        }
        // A strand break in L3 of an H-type: S1 is a bridge, and S2 a lone
        // cycle that closes in the open loop of the second strand. One
        // strained arc: L2 and L1 around S1, the hairpin loop of S1.
        let r = unit("..((([[[...{{{...]]])))..+.}}}.");
        assert_eq!(r.count(), 1);
        assert_eq!((r.pseudostems.len(), loops(&r)), (1, vec![0]));
        assert_eq!(r.pseudoloops[0].arcs(0), [(0, 2)]);
        // An H-type in the multiloop of S1 of another one, with no pair of
        // its own around it: the multiloop is a pseudoloop of both, S1 is
        // cut there, one pseudoknot.
        let r = unit("((<<<..{{{..>>>..}}}(([[[))))....]]]");
        assert_eq!(r.count(), 1);
        assert_eq!((r.pseudostems.len(), loops(&r)), (5, vec![0, 1]));
    }

    #[test]
    fn lone_cycles() {
        // A strand that binds the hairpin loop of S1, with a multiloop in
        // the stem S2 they form: a lone cycle. The open loop holds apart
        // the strand ends of both strands (its own, and those behind S1):
        // the cycle closes there. The multiloop holds apart nothing (a
        // hairpin behind its branch): S2 passes it.
        let lone = "..((([[[...{{.((...)).{{...]]])))..+.}}}}.";
        let r = unit(lone);
        assert_eq!(r.count(), 1);
        assert_eq!((shapes(&r), r.pseudostems[0].pairs.len(), loops(&r)), (vec![(vec![2, 2], 1)], 4, vec![0]));
        assert!(matches!(r.pseudoloops[0].traced.gap(), Gap::Open { .. }));
        // The same with an interior loop for the multiloop: the same
        // decomposition.
        let r = unit("..((([[[...{{.........{{...]]])))..+.}}.}}.");
        assert_eq!((shapes(&r), loops(&r)), (vec![(vec![2, 2], 1)], vec![0]));
        // A branch with a third strand holds one strand end apart: still
        // a link.
        let r = unit("..((([[[...{{.((...+...)).{{...]]])))..+.}}}}.");
        assert_eq!((r.pseudostems.len(), loops(&r)), (1, vec![0]));
        // Kissing hairpins of two strands with a multiloop in the kiss: the
        // loop of the hairpins closes the cycle, the kiss passes the multiloop.
        let r = unit("[[[...{{.((...)).{...]]]+(((...}}}...)))");
        assert_eq!((r.pseudostems.len(), loops(&r)), (1, vec![0]));
        // A linear strand along a circle: no strand ends to hold apart (a
        // wrap does not count, its loop depends on where the circle is cut).
        // A ring.
        let r = unit("((((+))))^");
        assert!(r.pseudoloops.is_empty());
        assert_eq!(r.pseudostems.len(), 1);
    }

    #[test]
    fn independent_pseudoknots_in_one_loop() {
        // An H-type next to the lone cycle above, in the open loop of the
        // second strand: a pseudoknot of its own, and the lone cycle is
        // decomposed as before.
        let r = unit("..((([[[...{{.((...)).{{...]]])))..+.}}}}..<<<..AAA..>>>..aaa.");
        assert_eq!((r.count(), r.pseudostems_of(0).count(), r.pseudostems_of(1).count()), (2, 1, 2));
        // A K-type next to an H-type in the exterior loop: the K-type passes
        // the exterior loop, which is the pseudoloop of the H-type; its pairs
        // there are not pseudostem ends.
        let units = all_units("[[[...{{{...]]](((...}}}...)))..<<<..AAA..>>>..aaa.");
        let pks: Vec<_> = units.iter().map(|r| (r.count(), r.pseudostems.len())).collect();
        assert_eq!(pks, [(1, 2), (1, 2)]);
        let exterior = units.iter().flat_map(|r| &r.pseudoloops).find(|l| matches!(l.traced.gap(), Gap::Open { .. })).unwrap();
        assert_eq!(exterior.pseudoknot.iter().filter(|k| k.is_some()).count(), 4);
    }

    #[test]
    fn stems_through_the_wrap() {
        // A circular H-type, cut inside a stem: the stack through the wrap
        // continues the stem, and the loop through the wrap is strained.
        let r = unit("((([[[)))...]]]^");
        assert_eq!(r.count(), 1);
        assert_eq!(r.pseudostems.len(), 2);
        let r = unit("(([[[))(...]]])^");
        assert_eq!(r.count(), 1);
        assert_eq!(r.pseudostems.len(), 2);
        // The stack through the wrap is a regular loop.
        let mpt = MultiPairTable::try_from("(([[[))(...]]])^").unwrap();
        assert!(mpt.units().iter().any(|r| matches!(r, EvalUnit::Loop(l) if matches!(l.gap(), Gap::Wrap { .. }) && l.pairs().len() == 2)));
        assert!(r.pseudoloops.iter().all(|l| l.strained().iter().all(|&s| s)));
        // A bulge and an interior loop in strained stems: links, not stem ends.
        // Both are rigid. The bulged base adds no length (a piece of 4); the
        // 1 x 1 interior loop sits in the helix like a pair (a piece of 5).
        assert_eq!(shapes(&unit("((.(([[[))))...]]]")), [(vec![4], 0), (vec![3], 0)]);
        assert_eq!(shapes(&unit("((.(([[[)).))...]]]")), [(vec![5], 0), (vec![3], 0)]);
    }

    #[test]
    fn stacks_through_the_wraps_of_two_circles() {
        // A stem of three pairs between two circles, drawn with consecutive
        // indices, and cut inside the stem in both circles: the backbone
        // passes both wraps between two of its pairs. Both are two stacks.
        for db in ["..........(........+.........[[[).....^...]]]............^",
                   "([..............((^))...............)^..........]........"] {
            let r = unit(db);
            assert_eq!(shapes(&r), [(vec![1], 0), (vec![3], 0)], "{db}");
        }
    }

    #[test]
    fn pseudoknots_of_one_unit() {
        // Two H-types side by side share the open loop, not its linker: two
        // pseudoknots in one unit, each with its own arcs.
        let r = unit("((([[[)))...]]]..((([[[)))...]]]");
        assert_eq!((r.count(), r.pseudostems_of(0).count(), r.pseudostems_of(1).count()), (2, 2, 2));
        assert_eq!((r.loops_of(0).collect::<Vec<_>>(), r.loops_of(1).collect::<Vec<_>>()), (vec![0], vec![0]));
        let [(_, segments)] = &strained(&r)[..] else { panic!() };
        assert_eq!(segments, &[false, true, true, true, false, true, true, true, false]);
        assert_eq!((r.pseudoloops[0].arcs(0), r.pseudoloops[0].arcs(1)),
            (vec![(0, 1), (1, 2), (2, 3)], vec![(4, 5), (5, 6), (6, 7)]));
        // An H-type in the pseudoloop of another one: one pseudoknot.
        let r = unit("((([[[)))..<<<{{{>>>}}}..]]]");
        assert_eq!((r.count(), r.pseudostems.len()), (1, 4));
        // An H-type in a stem that branches off the pseudoloop of another
        // one: the pairs of that stem are bridges, two units.
        let units = all_units("((([[[)))..((.{{{<<<}}}..>>>.))..]]]");
        assert_eq!(units.len(), 2);
        assert!(units.iter().all(|r| r.count() == 1 && r.pseudostems.len() == 2));
    }

    #[test]
    fn link_of_another_pseudoknot() {
        // An H-type beside kissing hairpins, both in the exterior loop. For
        // the H-type, the exterior loop is a pseudoloop (four pseudostem ends).
        // For the kissing hairpins, it is a link: the two hairpin stems pass
        // through it as one pseudostem, with a hinge there; their pseudoloop is
        // the loop of the kiss. The spans lie side by side: two pseudoknots,
        // two units.
        let units = all_units("((([[[)))...]]]..((((..{{{{..))))((((..}}}}..))))");
        let [h_type, kiss] = &units[..] else { panic!() };
        // In the exterior loop, the pairs of the kissing hairpins end no
        // pseudostem: None, like branches.
        let exterior = &h_type.pseudoloops[0];
        assert_eq!(exterior.traced.pairs()[4..], [(17, 32), (33, 48)]);
        assert_eq!(exterior.pseudoknot, [Some(0), Some(0), Some(0), Some(0), None, None]);
        // The hinge through the exterior loop: no unpaired base between the
        // hairpins, the other side through the strand ends.
        assert_eq!(kiss.count(), 1);
        assert_eq!(shapes(kiss), [(vec![4], 0), (vec![4, 4], 1)]);
        assert_eq!(kiss.pseudostems[1].hinges, [[Some((0, 0)), None]]);
        assert_eq!((kiss.pseudoloops.len(), kiss.pseudoloops[0].traced.gap()), (1, Gap::None));
    }
}
