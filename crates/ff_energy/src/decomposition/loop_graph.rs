//! The loop graph of a structure: a vertex per loop, an edge per pair,
//! between the loops on its two sides. All loops are traced, also those that
//! meet their pairs out of order. Without pseudoknots the graph is a forest;
//! the pairs on its cycles form its blocks (biconnected components), which
//! make up the pseudoknots (see `pseudoknots.rs`).
//!
//! The loops are the closed loops of the double-line diagram of a structure
//! and its open loops, and the loop graph is the dual graph of that diagram
//! (backbone edges left out):
//!
//! - M. Bon, G. Vernizzi, H. Orland and A. Zee (2008). Topological
//!   classification of RNA structures. J. Mol. Biol. 379(4):900-911.
//!   <https://doi.org/10.1016/j.jmb.2008.04.033>
//!
//! For one linear strand with P pairs and L closed loops, their genus is
//! g = (P - L) / 2; the loop graph has L + 1 vertices, so its cycle rank
//! P - L is 2g: 0 without pseudoknots, 2 for an H-type or kissing hairpins.
//! Several and circular strands are an extension of fuzzyfold.

use ff_structure::MultiPairTable;
use ff_structure::MultiStruct;

use crate::decomposition::Gap;
use crate::decomposition::Loop;
use crate::decomposition::Pairs;

/// The loop graph of a structure.
#[derive(Debug)]
pub(crate) struct LoopGraph {
    /// The loops.
    pub(crate) loops: Vec<Loop>,
    /// The pairs (i, j), i < j, in the order of i.
    pub(crate) pairs: Vec<(usize, usize)>,
    /// Per pair, its two half-edges: the loop on each side (the one that
    /// arrives at i, then the one that arrives at j) and the index of the
    /// pair in that loop. A loop that passes a pair on both sides holds it
    /// twice.
    pub(crate) half_edges: Vec<[(usize, usize); 2]>,
    /// Per loop, per pair in loop order: its index in `pairs`.
    pub(crate) pair_at: Vec<Vec<usize>>,
    /// Per pair, its block if it lies on a cycle; None for a bridge (a pair
    /// that no cycle passes, such as every pair of a nested structure).
    pub(crate) block: Vec<Option<usize>>,
    /// The number of blocks.
    pub(crate) blocks: usize,
}

/// All loops of a structure: the open loops first, each walked from the 5'
/// end of its strand once the strand ends; then the loops through the wraps
/// that no open loop passes; then the closed loops.
impl From<&MultiPairTable> for LoopGraph {
    fn from(mpt: &MultiPairTable) -> Self {
        let n = mpt.len();
        // The paired bases and the wraps that a walk has reached.
        let mut reached = vec![false; n];
        let mut loops = Vec::new();
        let mut circles = Vec::new();
        // The first base of the current strand.
        let mut first = 0;
        for k in 0..n {
            match mpt.get(k) {
                MultiStruct::StrandBreak => loops.push(walk(mpt, first, &mut reached)),
                MultiStruct::StrandWrap => circles.push((first, k)),
                _ => continue,
            }
            first = k + 1;
        }
        if first < n {
            loops.push(walk(mpt, first, &mut reached));
        }
        for (first, w) in circles {
            if !reached[w] {
                reached[w] = true;
                loops.push(walk(mpt, first, &mut reached));
            }
        }
        for a in 0..n {
            if matches!(mpt.get(a), MultiStruct::Paired(_)) && !reached[a] {
                loops.push(walk(mpt, a, &mut reached));
            }
        }
        let pairs: Vec<(usize, usize)> = mpt.iter().enumerate()
            .filter_map(|(i, s)| match s {
                MultiStruct::Paired(j) if i < j => Some((i, j)),
                _ => None,
            })
            .collect();
        // A loop holds each pair as (the base it arrives at, its partner);
        // every pair lies in two loops, so both half-edges are set.
        let mut half_edges = vec![[(0, 0); 2]; pairs.len()];
        let mut pair_at = Vec::with_capacity(loops.len());
        for (v, l) in loops.iter().enumerate() {
            pair_at.push(l.pairs().iter().enumerate().map(|(t, &(c, q))| {
                let e = pairs.binary_search(&(c.min(q), c.max(q))).unwrap();
                half_edges[e][usize::from(c > q)] = (v, t);
                e
            }).collect());
        }
        let edges: Vec<(usize, usize)> = half_edges.iter().map(|h| (h[0].0, h[1].0)).collect();
        let (block, blocks) = blocks(loops.len(), &edges);
        LoopGraph { loops, pairs, half_edges, pair_at, block, blocks }
    }
}

impl LoopGraph {
    /// The block of the pair at index t of loop v, None for a bridge.
    pub(crate) fn block_at(&self, v: usize, t: usize) -> Option<usize> {
        self.block[self.pair_at[v][t]]
    }
}

/// Walk along the backbone from `start`: at a paired base, continue after
/// its partner; at a strand wrap, continue at the first base of the circle.
/// Marks the paired bases it arrives at and the wraps it passes as
/// `reached`. The walk ends at a strand end (an open loop) or where it
/// began: at a reached paired base (a closed loop) or at a reached wrap (the
/// loop through the wrap, marked before the walk starts at the first base of
/// the circle).
fn walk(mpt: &MultiPairTable, start: usize, reached: &mut [bool]) -> Loop {
    let n = mpt.len();
    let mut pairs = Pairs::None;
    let mut c = start;
    loop {
        // The end of the structure ends its last strand.
        match (c < n).then(|| mpt.get(c)) {
            None | Some(MultiStruct::StrandBreak) =>
                return Loop::new(pairs, Gap::Open { five: start, three: c - 1 }),
            Some(MultiStruct::Unpaired) => c += 1,
            Some(MultiStruct::StrandWrap) if reached[c] =>
                return Loop::new(pairs, Gap::Wrap { last: c - 1, first: start }),
            Some(MultiStruct::StrandWrap) => {
                reached[c] = true;
                c = mpt.strand_start(c);
            }
            Some(MultiStruct::Paired(_)) if reached[c] => {
                // Back at the start: the closing pair, the one seen from its
                // largest index, goes last (as in `loops_closed_by`).
                let last = pairs.as_slice().iter().enumerate().max_by_key(|(_, p)| p.0).unwrap().0;
                pairs.rotate_left(last + 1);
                return Loop::new(pairs, Gap::None);
            }
            Some(MultiStruct::Paired(q)) => {
                reached[c] = true;
                pairs.push((c, q));
                c = q + 1;
            }
        }
    }
}

/// The blocks (biconnected components, Hopcroft & Tarjan) of a multigraph
/// of `n` vertices: a block index for each edge that lies on a cycle, None
/// for bridges; and the number of blocks. The depth-first search keeps its
/// path on a stack.
fn blocks(n: usize, edges: &[(usize, usize)]) -> (Vec<Option<usize>>, usize) {
    let mut adjacent = vec![Vec::new(); n];
    for (e, &(u, v)) in edges.iter().enumerate() {
        adjacent[u].push((e, v));
        adjacent[v].push((e, u));
    }
    // When each vertex was found.
    let mut found: Vec<Option<usize>> = vec![None; n];
    let mut low = vec![0; n];
    let mut block = vec![None; edges.len()];
    let mut blocks = 0;
    // The edges of the blocks not yet closed.
    let mut stack = Vec::new();
    // The search path: each vertex, the edge it was reached by (None for
    // the start), and the index of its next adjacent edge.
    let mut path: Vec<(usize, Option<usize>, usize)> = Vec::new();
    let mut time = 0;
    for start in 0..n {
        if found[start].is_some() {
            continue;
        }
        found[start] = Some(time);
        low[start] = time;
        time += 1;
        path.push((start, None, 0));
        while let Some(&(u, by, next)) = path.last() {
            let Some(&(e, v)) = adjacent[u].get(next) else {
                // Back from u to its parent w.
                path.pop();
                if let Some(&(w, _, _)) = path.last() {
                    low[w] = low[w].min(low[u]);
                    if found[w].is_some_and(|f| low[u] >= f) {
                        // w separates the block that contains the edge to u,
                        // unless that edge is a bridge.
                        let at = stack.iter().rposition(|&f| Some(f) == by).unwrap();
                        let edges_of_block = stack.split_off(at);
                        if edges_of_block.len() > 1 {
                            edges_of_block.into_iter().for_each(|f| block[f] = Some(blocks));
                            blocks += 1;
                        }
                    }
                }
                continue;
            };
            path.last_mut().unwrap().2 += 1;
            if Some(e) == by {
                continue;
            }
            let Some(found_v) = found[v] else {
                stack.push(e);
                found[v] = Some(time);
                low[v] = time;
                time += 1;
                path.push((v, Some(e), 0));
                continue;
            };
            if v == u {
                // A self-loop is a block of its own (each one is seen twice).
                if block[e].is_none() {
                    block[e] = Some(blocks);
                    blocks += 1;
                }
            } else if found[u].is_some_and(|f| found_v < f) {
                stack.push(e);
                low[u] = low[u].min(found_v);
            }
        }
    }
    (block, blocks)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loop_graphs() {
        // An H-type: the open loop and the stacks of the two stems, one
        // cycle per stem through the open loop. Two blocks, which meet only
        // in the open loop (their spans there overlap: one pseudoknot).
        let g = LoopGraph::from(&MultiPairTable::try_from("((([[[)))...]]]").unwrap());
        assert_eq!(g.loops.len(), 5);
        assert_eq!(g.loops[0].gap(), Gap::Open { five: 0, three: 14 });
        assert_eq!(g.pairs, [(0, 8), (1, 7), (2, 6), (3, 14), (4, 13), (5, 12)]);
        let edges: Vec<_> = g.half_edges.iter().map(|h| (h[0].0, h[1].0)).collect();
        assert_eq!(edges, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]);
        // The open loop holds (0, 8), (12, 5), (6, 2), (3, 14); the stack
        // loop 1 holds (1, 7), (8, 0).
        assert_eq!(g.loops[0].pairs(), [(0, 8), (12, 5), (6, 2), (3, 14)]);
        assert_eq!(g.half_edges[0], [(0, 0), (1, 1)]);
        assert_eq!(g.pair_at[0], [0, 5, 2, 3]);
        assert_eq!((g.block, g.blocks), (vec![Some(0), Some(0), Some(0), Some(1), Some(1), Some(1)], 2));
        // The same, circular: the open loop becomes the loop through the wrap.
        let c = LoopGraph::from(&MultiPairTable::try_from("((([[[)))...]]]^").unwrap());
        assert_eq!(c.loops[0].gap(), Gap::Wrap { last: 14, first: 0 });
        assert_eq!(c.half_edges, g.half_edges);
        // A circle joined to a linear strand: two edges between the same two
        // loops, a cycle.
        let g = LoopGraph::from(&MultiPairTable::try_from("((..+..))^").unwrap());
        assert_eq!(g.loops.len(), 2);
        assert_eq!(g.loops[0].pairs(), [(0, 8), (7, 1)]);
        assert_eq!(g.half_edges, [[(0, 0), (1, 1)], [(1, 0), (0, 1)]]);
        // A nested structure: a tree, all pairs are bridges.
        let g = LoopGraph::from(&MultiPairTable::try_from("((..)(..))").unwrap());
        assert_eq!((g.block, g.blocks), (vec![None; 3], 0));
    }

    #[test]
    fn blocks_of_multigraphs() {
        // A triangle with a pendant edge, and a pair of parallel edges.
        let edges = [(0, 1), (1, 2), (2, 0), (2, 3), (4, 5), (5, 4)];
        let (block, blocks) = blocks(6, &edges);
        assert_eq!(blocks, 2);
        assert_eq!(block[0], block[1]);
        assert_eq!(block[1], block[2]);
        assert!(block[0].is_some());
        assert_eq!(block[3], None);
        assert_eq!(block[4], block[5]);
        assert!(block[4].is_some() && block[4] != block[0]);
        // A self-loop is on a cycle, a single edge is not.
        let (block, _) = super::blocks(2, &[(0, 0), (0, 1)]);
        assert_eq!(block, [Some(0), None]);
        // A long cycle, deeper than a recursive search could go.
        let n = 200_000;
        let ring: Vec<(usize, usize)> = (0..n).map(|u| (u, (u + 1) % n)).collect();
        assert!(super::blocks(n, &ring).0.iter().all(|&b| b == Some(0)));
    }
}
