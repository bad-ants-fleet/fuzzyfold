//! Pseudoknots in the loop decomposition (see `loop_decomposition.rs`), in
//! five steps (`trace_pk_loops`):
//!
//! 1. The loop graph: a vertex per loop, an edge per pair; the pairs on
//!    cycles form its blocks (`loop_graph.rs`).
//! 2. Blocks that share a strained segment of a loop form a pseudoknot: all
//!    blocks of a closed loop or a loop through a wrap, the blocks of an
//!    open loop whose spans overlap (`join_blocks`).
//! 3. Each loop, per pseudoknot with pairs on cycles there, is a
//!    pseudoloop (where cycles meet or close) or a link of a pkstem (a
//!    cycle passes it) (`classify_loops`).
//! 4. Pseudoknots that share a pseudoloop form one unit, a `PkLoops`
//!    (`join_pseudoknots`).
//! 5. Per unit, its pseudoloops (cut into arcs by the pkstem ends), and
//!    the pkstems of its pseudoknots: each walked from an end through its
//!    links to the other end, or around a ring (`build_units`,
//!    `walk_pkstem`).

use std::fmt;

use ff_structure::MultiPairTable;
use ff_structure::MultiStruct;

use crate::decomposition::EvalUnit;
use crate::decomposition::Gap;
use crate::decomposition::Loop;
use crate::decomposition::disjoint_sets::DisjointSets;
use crate::decomposition::loop_graph::LoopGraph;

/// The pseudoknot evaluation unit: may contain multiple pseudoknots and the
/// union of their pseudoloops. E.g., an exterior loop can contain multiple
/// separate pseudoknots. 
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PkLoops {
    pub pseudoloops: Vec<Pseudoloop>,
    pub pseudoknots: Vec<Pseudoknot>,
}

impl PkLoops {
    /// The pseudoloops of pseudoknot k (an index of `pseudoknots`), as
    /// indices of `pseudoloops`.
    pub fn loops_of(&self, k: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.pseudoloops.len())
            .filter(move |&v| self.pseudoloops[v].pseudoknot.contains(&Some(k)))
    }
}

impl fmt::Display for PkLoops {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:<8} {} pseudoknots, {} loops, {} pkstems", 
            "PK loops", 
            self.pseudoknots.len(),
            self.pseudoloops.len(), 
            self.pseudoknots.iter()
             .map(|pk| pk.pkstems.len())
             .sum::<usize>())?;
        // With "{:#}", also list its loops.
        if f.alternate() {
            for l in &self.pseudoloops {
                write!(f, "\n  {}", l.traced)?;
            }
        }
        Ok(())
    }
}


/// A pseudoloop: a loop of a `PkLoops` that is not a link of a pkstem.
/// Its pkstem ends cut it into arcs (see [`PkArc`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pseudoloop {
    pub traced: Loop,
    /// Per pair in loop order, the pseudoknot (index of `PkLoops::pseudoknots`) 
    /// whose pkstem it ends, or None: a branch (a pair on no cycle), 
    /// or an "internal link" pair of a different pseudoknot. 
    pub pseudoknot: Vec<Option<usize>>,
}

impl Pseudoloop {
    /// The arcs strained by pseudoknot k (as in `pseudoknot`): from each of
    /// its pkstem ends to the next in loop order, as indices of pairs; in a
    /// closed loop (or the loop through a wrap) also from the last back to
    /// the first. An arc holds the segments after `from` up to `to`, and the
    /// branches between them.
    pub fn arcs(&self, k: usize) -> Vec<(usize, usize)> {
        let ends: Vec<usize> = (0..self.pseudoknot.len())
            .filter(|&t| self.pseudoknot[t] == Some(k))
            .collect();
        let mut arcs: Vec<_> = ends.windows(2).map(|w| (w[0], w[1])).collect();
        if !matches!(self.traced.gap(), Gap::Open { .. }) && 
            let (Some(&first), Some(&last)) = (ends.first(), ends.last()
        ) {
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

/// A pkstem: a chain of pairs on a cycle of the loop graph, linked by the
/// loops that its cycle passes (see `classify_loops`): stacks, bulges and
/// interior loops, and multiloops and open loops that only the cycle of
/// this pkstem passes. Its ends lie in pseudoloops, or it has none: a chain
/// closed into a ring, where both strands are circles that close through
/// its links.
///
/// A link keeps the helix stacked (rigid) if it is a stack, a bulge of one
/// base, or an interior loop of at most two unpaired bases on each side;
/// the other links are hinges. The hinges cut the pkstem into rigid pieces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pkstem {
    /// The number of pairs.
    pub pairs: usize,
    /// Its end pairs (i, j), i < j; one pair is both ends of a stem of one
    /// pair. For a ring, its pairs with the lowest and the highest 5' base.
    pub ends: [(usize, usize); 2],
    /// Where its ends lie: the pseudoloop (an index of `PkLoops::loops`)
    /// and the index of the pair there, per end; None for a ring.
    pub at: [Option<(usize, usize)>; 2],
    /// Its links that are hinges, each as its two sides from one pair of
    /// the pkstem to the other: (unpaired bases, pairs passed), None for the
    /// side through the strand ends of an open loop. Hinge i lies between
    /// pieces i and i + 1 (around a ring, the last one before piece 0).
    pub hinges: Vec<[Option<(usize, usize)>; 2]>,
    /// The length of each rigid piece in pairs, a rigid link counting as its
    /// longer side (a 1 x 1 interior loop as one pair), in order from
    /// `ends[0]` to `ends[1]`:
    /// hinges + 1 pieces. Around a ring as many as hinges, from the pair
    /// after a hinge (one without hinges).
    pub pieces: Vec<usize>,
}

/// A pseudoknot: blocks of the loop graph (pairs on cycles, and the loops
/// they join) that share strained arcs. Blocks that meet in a closed loop
/// or in the loop through a wrap always do (all of its arcs are strained);
/// blocks that meet in an open loop do where their spans overlap, one
/// reaching around the other. The links of its pkstems are regular loops
/// (`EvalUnit::Loop`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Pseudoknot {
    /// Its pseudoloops: indices of `PkLoops::loops`. None for a pkstem
    /// closed into a ring.
    pub loops: Vec<usize>,
    /// Its pkstems, in the order of their first end.
    pub pkstems: Vec<Pkstem>,
    /// The number of independent cycles of the loop graph in its blocks
    /// (the dimension of their cycle space): pairs minus loops plus one, per
    /// block.
    pub cycles: usize,
}

const NONE: usize = usize::MAX;

/// The units of a structure with crossing pairs (steps 1 to 5, see the
/// module doc). The loops that are no pseudoloop (on no cycle, or links of
/// pkstems) go to `f` as `EvalUnit::Loop`, then the units of pseudoknots.
pub(super) fn trace_pk_loops<F: FnMut(&EvalUnit)>(mpt: &MultiPairTable, f: &mut F) {
    let graph = LoopGraph::from(mpt);
    // The block of each pair of each loop, in loop order.
    let block_at: Vec<Vec<Option<usize>>> = graph.pair_at.iter()
        .map(|at| at.iter().map(|&e| graph.block[e]).collect())
        .collect();
    let (pk_of, pseudoknots) = join_blocks(&graph, &block_at);
    let roles = classify_loops(&graph, &block_at, &pk_of, pseudoknots);
    for (l, roles) in graph.loops.iter().zip(&roles) {
        if !roles.iter().any(|r| r.1 == Role::Pseudoloop) {
            f(&EvalUnit::Loop(l.clone()));
        }
    }
    let (unit_of, units) = join_pseudoknots(&roles, pseudoknots);
    for unit in build_units(mpt, &graph, &block_at, &pk_of, &roles, &unit_of, units) {
        f(&EvalUnit::PkLoops(unit));
    }
}

/// Step 2: the pseudoknot of each block, and their number. Blocks that
/// share a strained segment of a loop form one (see `shared_blocks`).
/// Which loops are pseudoloops does not matter here: a loop with the pairs
/// of one block joins nothing.
fn join_blocks(graph: &LoopGraph, block_at: &[Vec<Option<usize>>]) -> (Vec<usize>, usize) {
    let mut joined = DisjointSets::new(graph.blocks);
    for (l, blocks) in graph.loops.iter().zip(block_at) {
        shared_blocks(l.gap(), blocks).into_iter().for_each(|(a, b)| joined.union(a, b));
    }
    joined.labels()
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
                if a != b {
                    shared.push((a, b));
                }
                Some((end.max(last), a))
            }
            _ => Some((last, b)),
        };
    }
    shared
}

/// What a loop is for a pseudoknot with pairs on cycles there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// Its pairs of the pseudoknot are pkstem ends.
    Pseudoloop,
    /// A link of a pkstem: the indices of its two pairs of the pseudoknot.
    Link(usize, usize),
}

/// Step 3: per loop, each pseudoknot with pairs on cycles there and what
/// the loop is for it, by the number of those pairs:
///
/// - 3 or more: a pseudoloop, where cycles of the pseudoknot meet.
/// - 2: a link, if the pseudoknot has a junction (a loop with 3 or more of
///   its pairs) or the loop is a stack, bulge or interior loop. Otherwise
///   the pseudoknot is a lone cycle, and the loop is a pseudoloop if it
///   holds apart at least two strand ends (see `holds_apart`): where the
///   cycle closes. A lone cycle with no such loop is a pkstem closed into a
///   ring.
fn classify_loops(graph: &LoopGraph, block_at: &[Vec<Option<usize>>], pk_of: &[usize], pseudoknots: usize,
) -> Vec<Vec<(usize, Role)>> {
    // Per loop, its pseudoknots and the indices of their pairs there.
    let on_cycles: Vec<Vec<(usize, Vec<usize>)>> = block_at.iter().map(|blocks| {
        let mut c: Vec<(usize, Vec<usize>)> = Vec::new();
        for (t, k) in blocks.iter().enumerate().filter_map(|(t, b)| b.map(|b| (t, pk_of[b]))) {
            match c.iter_mut().find(|e| e.0 == k) {
                Some(e) => e.1.push(t),
                None => c.push((k, vec![t])),
            }
        }
        c
    }).collect();
    let mut junction = vec![false; pseudoknots];
    on_cycles.iter().flatten().filter(|e| e.1.len() >= 3).for_each(|e| junction[e.0] = true);
    on_cycles.iter().enumerate().map(|(v, c)| {
        let l = &graph.loops[v];
        let helix = matches!(l.gap(), Gap::None | Gap::Wrap { .. }) && l.pairs().len() == 2;
        c.iter().map(|(k, at)| match at[..] {
            [a, b] if helix || junction[*k] || holds_apart(graph, v) < 2 => (*k, Role::Link(a, b)),
            _ => (*k, Role::Pseudoloop),
        }).collect()
    }).collect()
}

/// What loop `v` holds apart: its strand end (if open), and each branch
/// whose far side reaches a strand end. Where a lone cycle holds two of
/// them apart, it is held in place: without the loop (or the branch), two
/// strand ends would meet in one loop, and the cycle would open. Strand
/// wraps do not count: which loop passes the wrap depends on where the
/// circle is cut.
fn holds_apart(graph: &LoopGraph, v: usize) -> usize {
    let holds = |u: usize| matches!(graph.loops[u].gap(), Gap::Open { .. });
    let mut n = usize::from(holds(v));
    let mut adjacent = vec![Vec::new(); graph.loops.len()];
    for (e, &[(a, _), (b, _)]) in graph.half_edges.iter().enumerate() {
        adjacent[a].push((e, b));
        adjacent[b].push((e, a));
    }
    for &(e, far) in &adjacent[v] {
        if graph.block[e].is_some() {
            continue;
        }
        // The far side of a bridge: the loops reached without it.
        let mut seen = vec![false; graph.loops.len()];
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

/// Step 4: the unit of each pseudoknot, and their number: pseudoknots that
/// share a pseudoloop are one unit.
fn join_pseudoknots(roles: &[Vec<(usize, Role)>], pseudoknots: usize) -> (Vec<usize>, usize) {
    let mut joined = DisjointSets::new(pseudoknots);
    for roles in roles {
        let mut pks = roles.iter().filter(|r| r.1 == Role::Pseudoloop).map(|r| r.0);
        if let Some(first) = pks.next() {
            pks.for_each(|k| joined.union(first, k));
        }
    }
    joined.labels()
}

/// Step 5: the units. Per unit, its pseudoknots (in the order of their
/// index), its pseudoloops (in the order of the loop graph), the cycles of
/// each pseudoknot, and its pkstems: walked from each end not yet reached,
/// in loop order (see `walk_pkstem`). A pseudoknot without pseudoloops is
/// a ring, walked from its first link.
fn build_units(mpt: &MultiPairTable, graph: &LoopGraph, block_at: &[Vec<Option<usize>>], pk_of: &[usize],
    roles: &[Vec<(usize, Role)>], unit_of: &[usize], units: usize,
) -> Vec<PkLoops> {
    let mut out: Vec<PkLoops> = (0..units).map(|_| PkLoops::default()).collect();
    // Each pseudoknot: its unit, and its index there.
    let place: Vec<(usize, usize)> = unit_of.iter().map(|&u| {
        out[u].pseudoknots.push(Pseudoknot::default());
        (u, out[u].pseudoknots.len() - 1)
    }).collect();
    // The cycles of each block: its pairs minus the loops it visits, plus one.
    let mut pairs_of = vec![0; graph.blocks];
    graph.block.iter().flatten().for_each(|&b| pairs_of[b] += 1);
    let mut loops_of = vec![0; graph.blocks];
    for blocks in block_at {
        let mut visited: Vec<usize> = blocks.iter().flatten().copied().collect();
        visited.sort_unstable();
        visited.dedup();
        visited.into_iter().for_each(|b| loops_of[b] += 1);
    }
    for b in 0..graph.blocks {
        let (u, x) = place[pk_of[b]];
        out[u].pseudoknots[x].cycles += pairs_of[b] + 1 - loops_of[b];
    }
    // The pseudoloops; the pkstem end at each pair, if any.
    let end = |v: usize, t: usize| block_at[v][t].map(|b| pk_of[b]).filter(|&k| roles[v].contains(&(k, Role::Pseudoloop)));
    let mut in_unit = vec![NONE; graph.loops.len()];
    for (v, l) in graph.loops.iter().enumerate() {
        let Some(&(k, _)) = roles[v].iter().find(|r| r.1 == Role::Pseudoloop) else { continue };
        let unit = &mut out[place[k].0];
        in_unit[v] = unit.pseudoloops.len();
        for &(k, _) in roles[v].iter().filter(|r| r.1 == Role::Pseudoloop) {
            unit.pseudoknots[place[k].1].loops.push(in_unit[v]);
        }
        let pseudoknot = (0..l.pairs().len()).map(|t| end(v, t).map(|k| place[k].1)).collect();
        unit.pseudoloops.push(Pseudoloop { traced: l.clone(), pseudoknot });
    }
    // The pkstems with ends, then the rings.
    let mut reached: Vec<Vec<bool>> = graph.loops.iter().map(|l| vec![false; l.pairs().len()]).collect();
    for v in (0..graph.loops.len()).filter(|&v| in_unit[v] != NONE) {
        for t in 0..reached[v].len() {
            let Some(k) = end(v, t).filter(|_| !reached[v][t]) else { continue };
            let Walk { pairs, end: Some((w, u)), links } = walk_pkstem(mpt, graph, roles, k, (v, t)) else {
                unreachable!("A walk from a pseudoloop ends in one.")
            };
            (reached[v][t], reached[w][u]) = (true, true);
            let (pieces, hinges) = pieces(links, false);
            let ends = [pairs[0], pairs[pairs.len() - 1]];
            let at = [Some((in_unit[v], t)), Some((in_unit[w], u))];
            let (x, y) = place[k];
            out[x].pseudoknots[y].pkstems.push(Pkstem { pairs: pairs.len(), ends, at, hinges, pieces });
        }
    }
    for (k, &(x, y)) in place.iter().enumerate() {
        if !out[x].pseudoknots[y].loops.is_empty() {
            continue;
        }
        let start = (0..graph.loops.len()).find_map(|v| roles[v].iter().find_map(|&r| match r {
            (j, Role::Link(a, _)) if j == k => Some((v, a)),
            _ => None,
        })).unwrap();
        let Walk { pairs, links, .. } = walk_pkstem(mpt, graph, roles, k, start);
        let (pieces, hinges) = pieces(links, true);
        let ends = [*pairs.iter().min().unwrap(), *pairs.iter().max().unwrap()];
        out[x].pseudoknots[y].pkstems.push(Pkstem { pairs: pairs.len(), ends, at: [None; 2], hinges, pieces });
    }
    debug_assert_eq!(out.iter().flat_map(|u| &u.pseudoknots).flat_map(|pk| &pk.pkstems).map(|s| s.pairs).sum::<usize>(),
        pairs_of.iter().sum::<usize>(), "Every pair on a cycle is in one pkstem.");
    out
}

/// The two sides of a link (see `Pkstem::hinges`).
type Sides = [Option<(usize, usize)>; 2];

/// A link of a pkstem: whether it is rigid, and its sides.
type Link = (bool, Sides);

/// A walked pkstem: its pairs (i, j), i < j, in order, its other end
/// (loop, pair; None around a ring), and its links in order.
struct Walk {
    pairs: Vec<(usize, usize)>,
    end: Option<(usize, usize)>,
    links: Vec<Link>,
}

/// The walk of a pkstem of pseudoknot k from pair t of loop v (`start`):
/// cross the pair to its other half-edge (see `LoopGraph::half_edges`); in
/// a link of k, continue with its other pair; stop at a pseudoloop (the
/// other end), or back at the start (a ring).
fn walk_pkstem(mpt: &MultiPairTable, graph: &LoopGraph, roles: &[Vec<(usize, Role)>], k: usize,
    start: (usize, usize),
) -> Walk {
    let (mut pairs, mut links) = (Vec::new(), Vec::new());
    let mut at = start;
    loop {
        let e = graph.pair_at[at.0][at.1];
        pairs.push(graph.pairs[e]);
        let [x, y] = graph.half_edges[e];
        let (w, u) = if x == at { y } else { x };
        let link_of_k = roles[w].iter().find_map(|&r| match r {
            (j, Role::Link(a, b)) if j == k => Some((a, b)),
            _ => None,
        });
        let Some((a, b)) = link_of_k else {
            return Walk { pairs, end: Some((w, u)), links };
        };
        links.push(link(mpt, &graph.loops[w], a, b));
        let next = if u == a { b } else { a };
        if (w, next) == start {
            return Walk { pairs, end: None, links };
        }
        at = (w, next);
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
/// sides from a to b and from b to a (see `Pkstem::hinges`).
fn link(mpt: &MultiPairTable, l: &Loop, a: usize, b: usize) -> Link {
    let pairs = l.pairs();
    let closed = matches!(l.gap(), Gap::None | Gap::Wrap { .. });
    // As (unpaired bases, pairs passed); in an open loop, the side back
    // through the strand ends is None.
    let side = |from: usize, to: usize| (closed || from < to).then(|| {
        let count = (to + pairs.len() - from - 1) % pairs.len() + 1;
        ((0..count).map(|d| unpaired_after(mpt, pairs[(from + d) % pairs.len()].1)).sum(), count - 1)
    });
    let sides: Sides = [side(a, b), side(b, a)];
    // A stack, a bulge of one base, or an interior loop of at most two
    // unpaired bases per side (see `Pkstem`).
    let rigid = match sides {
        [Some((x, _)), Some((y, _))] if closed && pairs.len() == 2 => x.max(y) <= 2 && (x.min(y) > 0 || x.max(y) <= 1),
        _ => false,
    };
    (rigid, sides)
}

/// The rigid pieces of a pkstem (see `Pkstem::pieces`) and its hinges,
/// from its links in order; around a ring, from the link after its first
/// hinge.
fn pieces(mut links: Vec<Link>, ring: bool) -> (Vec<usize>, Vec<Sides>) {
    if ring && let Some(h) = links.iter().position(|l| !l.0) {
        links.rotate_left(h + 1);
    }
    let (mut pieces, mut hinges, mut n) = (Vec::new(), Vec::new(), 1);
    for &(rigid, sides) in &links {
        if rigid {
            // A rigid link keeps the helix: its longer side takes the place
            // of pairs (a 1 x 1 interior loop of one).
            n += 1 + sides.iter().flatten().map(|side| side.0).max().unwrap_or(0);
        } else {
            pieces.push(n);
            hinges.push(sides);
            n = 1;
        }
    }
    match (ring, hinges.is_empty()) {
        (false, _) => pieces.push(n),
        (true, true) => pieces.push(links.len()),
        (true, false) => (),
    }
    (pieces, hinges)
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::loops::Pairs;
    use crate::decomposition::LoopDecomposition;

    #[test]
    fn strained_segments() {
        let pseudoloop = |gap: Gap, pseudoknot: Vec<Option<usize>>| Pseudoloop {
            traced: Loop::new(Pairs::from(vec![(0, 0); pseudoknot.len()]), gap),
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

    //#[test]
    //fn arcs_of_pseudoloops() {
    //    let pseudoloop = |gap: Gap, pseudoknot: Vec<Option<usize>>| Pseudoloop {
    //        traced: Loop::new(Pairs::from(vec![(0, 0); pseudoknot.len()]), gap),
    //        pseudoknot,
    //    };
    //    let arc = |from, to, pseudoknot| PkArc { from, to, pseudoknot };
    //    let (a, b) = (Some(0), Some(1));
    //    let open = Gap::Open { five: 0, three: 99 };
    //    // An H-type: three strained arcs and the free one.
    //    assert_eq!(pseudoloop(open, vec![a, a, a, a]).arcs(),
    //        [arc(0, 1, a), arc(1, 2, a), arc(2, 3, a), arc(3, 0, None)]);
    //    // Two pseudoknots side by side: the linker is free, the branch
    //    // between them belongs to it.
    //    assert_eq!(pseudoloop(open, vec![a, a, None, b, b]).arcs(),
    //        [arc(0, 1, a), arc(1, 3, None), arc(3, 4, b), arc(4, 0, None)]);
    //    // A closed loop with a branch: two strained arcs, one holds it.
    //    assert_eq!(pseudoloop(Gap::None, vec![a, None, a]).arcs(), [arc(0, 2, a), arc(2, 0, a)]);
    //}

    /// The units of pseudoknots of a structure.
    fn all_pk_loops(db: &str) -> Vec<PkLoops> {
        MultiPairTable::try_from(db).unwrap().units().into_iter()
            .filter_map(|r| match r { EvalUnit::PkLoops(r) => Some(r), _ => None })
            .collect()
    }

    /// The one unit of pseudoknots of a structure.
    fn pk_loops(db: &str) -> PkLoops {
        let [r] = &all_pk_loops(db)[..] else { panic!("{db}") };
        r.clone()
    }

    /// Per loop of a unit: its gap and which segments are strained.
    fn strained(r: &PkLoops) -> Vec<(Gap, Vec<bool>)> {
        r.pseudoloops.iter().map(|l| (l.traced.gap(), l.strained())).collect()
    }

    /// The pkstems of a unit: their first pair and their number of pairs.
    fn pkstems(db: &str) -> Vec<((usize, usize), usize)> {
        let r = pk_loops(db);
        let mut stems: Vec<_> = r.pseudoknots.iter().flat_map(|pk| &pk.pkstems)
            .map(|s| (s.ends[0].min(s.ends[1]), s.pairs)).collect();
        stems.sort();
        stems
    }

    /// The rigid pieces and the number of hinges of each pkstem.
    fn shapes(pk: &Pseudoknot) -> Vec<(Vec<usize>, usize)> {
        pk.pkstems.iter().map(|s| (s.pieces.clone(), s.hinges.len())).collect()
    }

    #[test]
    fn pkstem_closed_into_a_ring() {
        // Two circles joined by one stem: A 5..9 with B 11..25 (a bulge
        // 13..22 on B); beyond the ends of the stem, both strands close
        // through their wraps. All loops on the cycle are links: the stem
        // has no ends, and the unit no pseudoloops.
        let r = pk_loops(".....(((((^))..........)))^");
        assert!(r.pseudoloops.is_empty());
        let [pk] = &r.pseudoknots[..] else { panic!() };
        // Two hinges, each with its sides: the bulge of 5 through the wraps,
        // and the bulge of 10. Around the ring after the bulge of 10: (8, 12)
        // and (9, 11), the bulge of 5, then (5, 25) to (7, 23).
        let hinges = vec![[Some((0, 0)), Some((5, 0))], [Some((10, 0)), Some((0, 0))]];
        assert_eq!(pk.pkstems, [Pkstem { pairs: 5, ends: [(5, 25), (9, 11)], at: [None; 2], hinges, pieces: vec![2, 3] }]);
        assert_eq!(pk.cycles, 1);
    }

    #[test]
    fn pieces_along_a_pkstem() {
        // S1: 3 pairs, an interior loop of 3 x 5 (a hinge), 5 pairs.
        let r = pk_loops(".(((...(((((....[[[[))))).....)))...]]]].");
        let s1 = r.pseudoknots[0].pkstems.iter().find(|s| s.pairs == 8).unwrap();
        let expected = if s1.ends[0] == (1, 32) { vec![3, 5] } else { vec![5, 3] };
        assert_eq!((&s1.pieces, &s1.hinges), (&expected, &vec![[Some((5, 0)), Some((3, 0))]]));
    }

    #[test]
    fn pkstems_of_pseudoknots() {
        assert_eq!(pkstems("[[[....(((((]]]......)))))"), [((0, 14), 3), ((7, 25), 5)]);
        // Kissing hairpins: the kiss, and the hairpin stems joined through
        // the open loop between them (it has two pairs on the cycle).
        assert_eq!(pkstems("((((((..[[[[..))))))....((((((..]]]]..))))))"),
            [((5, 14), 12), ((8, 35), 4)]);
        // Three crossing stems.
        assert_eq!(pkstems("((((..[[[[..{{{{..))))..]]]]..}}}}"),
            [((0, 21), 4), ((6, 27), 4), ((12, 33), 4)]);
        // A pkstem of one pair: both its ends are the same pair, seen from
        // its two sides; the hairpin in the strained segment is a branch.
        let r = pk_loops("(((..[..)))..[..]]");
        let pairs: Vec<_> = r.pseudoknots[0].pkstems.iter().map(|s| s.pairs).collect();
        assert_eq!(pairs, [3, 1]);
        assert_eq!(r.pseudoknots[0].pkstems[1].ends, [(5, 17), (5, 17)]);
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
        let r = pk_loops("((([[[)))...]]]");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!((shapes(pk), pk.cycles, &pk.loops[..]), (vec![(vec![3], 0); 2], 2, &[0][..]));
        assert_eq!(strained(&r), vec![
            (Gap::Open { five: 0, three: 14 }, vec![false, true, true, true, false])]);
        assert_eq!(r.pseudoloops[0].pseudoknot, [Some(0); 4]);
        // The open loop visits (0, 8), (5, 12), (2, 6), (3, 14): the ends of
        // S1 are its pairs 0 and 2, those of S2 its pairs 1 and 3.
        let at: Vec<_> = pk.pkstems.iter().map(|s| s.at).collect();
        assert_eq!(at, [[Some((0, 0)), Some((0, 2))], [Some((0, 1)), Some((0, 3))]]);
    }

    #[test]
    fn kissing_hairpins() {
        // One strand: the open loop has two pairs on the cycle of the hairpin
        // stems, which close in the pseudoloop of the kiss. It is a link: the
        // hairpin stems are one pkstem, the kiss the other.
        let r = pk_loops("((((..[[[[..))))((((..]]]]..))))");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!((shapes(pk), pk.cycles, pk.loops.len()), (vec![(vec![4], 0), (vec![4, 4], 1)], 2, 1));
        assert_eq!(strained(&r), vec![(Gap::None, vec![true; 4])]);

        // Enclosed by a pair: the enclosing loop is a link too (a multiloop
        // with the closing pair as a branch). The same pseudoknot.
        let r = pk_loops("(.((((..[[[[..))))((((..]]]]..)))).)");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!((shapes(pk), pk.cycles, pk.loops.len()), (vec![(vec![4], 0), (vec![4, 4], 1)], 2, 1));
        assert!(r.pseudoloops.iter().all(|l| l.traced.closing() != Some((0, 35))));

        // A nick in the linker: the stems are bridges, only the kiss and the
        // pseudoloop remain.
        let r = pk_loops("((((..[[[[..))))+((((..]]]]..))))");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!((pk.pkstems.len(), pk.cycles), (1, 1));
        assert_eq!(strained(&r), vec![(Gap::None, vec![true; 4])]);
        assert_eq!(r.pseudoloops[0].pseudoknot, [Some(0), None, Some(0), None]);
    }

    //#[test]
    //fn links_by_cycle_degree() {
    //    // A multiloop in S1 of an H-type, with a hairpin branch: S1 passes
    //    // it; one pseudoloop with three strained arcs.
    //    let r = pk_loops("((((...))(([[[))))....]]]");
    //    let [pk] = &r.pseudoknots[..] else { panic!() };
    //    assert_eq!((shapes(pk), pk.loops.len()), (vec![(vec![2, 2], 1), (vec![3], 0)], 1));
    //    assert_eq!(r.pseudoloops[0].arcs().iter().filter(|a| a.pseudoknot.is_some()).count(), 3);
    //    // A K-type, linear or circular: the stems of the hairpins are one
    //    // pkstem through the exterior loop or the loop through the wrap.
    //    for db in ["[[[...{{{...]]](((...}}}...)))", "[[[...{{{...]]](((...}}}...)))^"] {
    //        let r = pk_loops(db);
    //        let [pk] = &r.pseudoknots[..] else { panic!() };
    //        assert_eq!((pk.pkstems.len(), pk.cycles, pk.loops.len()), (2, 2, 1), "{db}");
    //        assert_eq!(r.pseudoloops[0].arcs().len(), 4, "{db}");
    //    }
    //    // A strand break in L3 of an H-type: S1 is a bridge, and S2 a lone
    //    // cycle that closes in the open loop of the second strand. One
    //    // strained arc: L2 and L1 around S1, the hairpin loop of S1.
    //    let r = pk_loops("..((([[[...{{{...]]])))..+.}}}.");
    //    let [pk] = &r.pseudoknots[..] else { panic!() };
    //    assert_eq!((pk.pkstems.len(), pk.cycles, pk.loops.len()), (1, 1, 1));
    //    assert_eq!(r.pseudoloops[0].arcs(), [
    //        PkArc { from: 0, to: 2, pseudoknot: Some(0) },
    //        PkArc { from: 2, to: 0, pseudoknot: None },
    //    ]);
    //    // An H-type in the multiloop of S1 of another one, with no pair of
    //    // its own around it: the multiloop is a pseudoloop of both, S1 is
    //    // cut there, one pseudoknot.
    //    let r = pk_loops("((<<<..{{{..>>>..}}}(([[[))))....]]]");
    //    let [pk] = &r.pseudoknots[..] else { panic!() };
    //    assert_eq!((pk.pkstems.len(), pk.cycles, pk.loops.len()), (5, 4, 2));
    //}

    #[test]
    fn lone_cycles() {
        // A strand that binds the hairpin loop of S1, with a multiloop in
        // the stem S2 they form: a lone cycle. The open loop holds apart
        // the strand ends of both strands (its own, and those behind S1):
        // the cycle closes there. The multiloop holds apart nothing (a
        // hairpin behind its branch): S2 passes it.
        let lone = "..((([[[...{{.((...)).{{...]]])))..+.}}}}.";
        let r = pk_loops(lone);
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!((shapes(pk), pk.pkstems[0].pairs, pk.loops.len()), (vec![(vec![2, 2], 1)], 4, 1));
        assert!(matches!(r.pseudoloops[0].traced.gap(), Gap::Open { .. }));
        // The same with an interior loop for the multiloop: the same
        // decomposition.
        let pk = &pk_loops("..((([[[...{{.........{{...]]])))..+.}}.}}.").pseudoknots[0];
        assert_eq!((shapes(pk), pk.loops.len()), (vec![(vec![2, 2], 1)], 1));
        // A branch with a third strand holds one strand end apart: still
        // a link.
        let pk = &pk_loops("..((([[[...{{.((...+...)).{{...]]])))..+.}}}}.").pseudoknots[0];
        assert_eq!((pk.pkstems.len(), pk.loops.len()), (1, 1));
        // Kissing hairpins of two strands with a multiloop in the kiss: the
        // loop of the hairpins closes the cycle, the kiss passes the multiloop.
        let pk = &pk_loops("[[[...{{.((...)).{...]]]+(((...}}}...)))").pseudoknots[0];
        assert_eq!((pk.pkstems.len(), pk.loops.len()), (1, 1));
        // A linear strand along a circle: no strand ends to hold apart (a
        // wrap does not count, its loop depends on where the circle is cut).
        // A ring.
        let r = pk_loops("((((+))))^");
        assert!(r.pseudoloops.is_empty());
        assert_eq!((r.pseudoknots[0].pkstems.len(), r.pseudoknots[0].cycles), (1, 1));
    }

    #[test]
    fn independent_pseudoknots_in_one_loop() {
        // An H-type next to the lone cycle above, in the open loop of the
        // second strand: a pseudoknot of its own, and the lone cycle is
        // decomposed as before.
        let r = pk_loops("..((([[[...{{.((...)).{{...]]])))..+.}}}}..<<<..AAA..>>>..aaa.");
        assert_eq!(r.pseudoknots.iter().map(|pk| pk.pkstems.len()).collect::<Vec<_>>(),
            [1, 2]);
        // A K-type next to an H-type in the exterior loop: the K-type passes
        // the exterior loop, which is the pseudoloop of the H-type; its pairs
        // there are not pkstem ends.
        let units = all_pk_loops("[[[...{{{...]]](((...}}}...)))..<<<..AAA..>>>..aaa.");
        let pks: Vec<_> = units.iter().flat_map(|r| &r.pseudoknots).map(|pk| pk.pkstems.len()).collect();
        assert_eq!(pks.len(), 2);
        assert_eq!(pks, [2, 2]);
        let exterior = units.iter().flat_map(|r| &r.pseudoloops).find(|l| matches!(l.traced.gap(), Gap::Open { .. })).unwrap();
        assert_eq!(exterior.pseudoknot.iter().filter(|k| k.is_some()).count(), 4);
    }

    #[test]
    fn stems_through_the_wrap() {
        // A circular H-type, cut inside a stem: the stack through the wrap
        // continues the stem, and the loop through the wrap is strained.
        let r = pk_loops("((([[[)))...]]]^");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!(pk.pkstems.len(), 2);
        let r = pk_loops("(([[[))(...]]])^");
        let [pk] = &r.pseudoknots[..] else { panic!() };
        assert_eq!(pk.pkstems.len(), 2);
        // The stack through the wrap is a regular loop.
        let mpt = MultiPairTable::try_from("(([[[))(...]]])^").unwrap();
        assert!(mpt.units().iter().any(|r| matches!(r, EvalUnit::Loop(l) if matches!(l.gap(), Gap::Wrap { .. }) && l.pairs().len() == 2)));
        assert!(r.pseudoloops.iter().all(|l| l.strained().iter().all(|&s| s)));
        // A bulge and an interior loop in strained stems: links, not stem ends.
        // Both are rigid: a piece of 5 pairs.
        let pk = &pk_loops("((.(([[[))))...]]]").pseudoknots[0];
        assert_eq!(shapes(pk), [(vec![5], 0), (vec![3], 0)]);
        let pk = &pk_loops("((.(([[[)).))...]]]").pseudoknots[0];
        assert_eq!(shapes(pk), [(vec![5], 0), (vec![3], 0)]);
    }

    #[test]
    fn stacks_through_the_wraps_of_two_circles() {
        // A stem of three pairs between two circles, drawn with consecutive
        // indices, and cut inside the stem in both circles: the backbone
        // passes both wraps between two of its pairs. Both are two stacks.
        for db in ["..........(........+.........[[[).....^...]]]............^",
                   "([..............((^))...............)^..........]........"] {
            let r = pk_loops(db);
            let pk = &r.pseudoknots[0];
            assert_eq!(shapes(pk), [(vec![1], 0), (vec![3], 0)], "{db}");
        }
    }

    //#[test]
    //fn pseudoknots_of_one_unit() {
    //    // Two H-types side by side share the open loop, not its linker: two
    //    // pseudoknots in one unit, each with its own span.
    //    let r = pk_loops("((([[[)))...]]]..((([[[)))...]]]");
    //    assert_eq!(r.pseudoknots.iter().map(|pk| pk.pkstems.len()).collect::<Vec<_>>(), [2, 2]);
    //    assert_eq!(r.pseudoknots.iter().map(|pk| pk.loops.clone()).collect::<Vec<_>>(), [vec![0], vec![0]]);
    //    let [(_, segments)] = &strained(&r)[..] else { panic!() };
    //    assert_eq!(segments, &[false, true, true, true, false, true, true, true, false]);
    //    assert_eq!((r.pseudoloops[0].span(0), r.pseudoloops[0].span(1)), (Some((0, 3)), Some((4, 7))));
    //    // An H-type in the pseudoloop of another one: one pseudoknot.
    //    let r = pk_loops("((([[[)))..<<<{{{>>>}}}..]]]");
    //    assert_eq!((r.pseudoknots.len(), r.pseudoknots[0].pkstems.len()), (1, 4));
    //    // An H-type in a stem that branches off the pseudoloop of another
    //    // one: the pairs of that stem are bridges, two units.
    //    let units = all_pk_loops("((([[[)))..((.{{{<<<}}}..>>>.))..]]]");
    //    assert_eq!(units.len(), 2);
    //    assert!(units.iter().all(|r| r.pseudoknots.len() == 1 && r.pseudoknots[0].pkstems.len() == 2));
    //}
}
