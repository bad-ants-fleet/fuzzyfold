//! The configurations of a pseudoknot (see `PKParams`): rigid rods (helix
//! pieces, stacked across junctions) and flexible connectors (strained arcs and
//! the hinges of pseudostems) between nodes (pseudostem ends, junctions and the
//! ends of pieces at hinges). A configuration closes if every stretch of a rod
//! is spanned by the connectors and rods around it.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::Base;
use crate::EnergyError;
use crate::EnergyModel;
use crate::decomposition::Pseudoknots;
use crate::decomposition::Pseudostem;
use crate::parameters::*;
use super::Fuzzyfold;
use super::{bases, stretch_bases};

/// A configuration of a pseudoknot: its name and energy.
pub(super) type Configuration = (String, i32);

/// The checks of a configuration, as (note, penalty).
type Checks = Vec<(String, i32)>;

/// A choice of stacks: names, energy, and the runs that lack a base.
type Choice = (String, i32, Vec<usize>);

/// The most junction sets of a pseudoknot that are evaluated; with more,
/// only the configuration without stacks.
const MAX_JUNCTION_SETS: usize = 64;

/// Which neighbor of a junction a mismatch stack takes a base from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lacks {
    None,
    Before,
    After,
}

/// The shortest loop across a groove of n pairs, from its table
/// (MAJOR_GROOVE_MIN or MINOR_GROOVE_MIN); beyond RIGID_MAX_PAIRS one base
/// more per PAIRS_PER_BASE pairs.
fn shortest(groove: &[usize], n: usize) -> usize {
    match n {
        0..=2 => n,
        3..=RIGID_MAX_PAIRS => groove[n],
        _ => groove[RIGID_MAX_PAIRS] + (n - RIGID_MAX_PAIRS).div_ceil(PAIRS_PER_BASE),
    }
}

/// How far n stacked pairs reach along their axis, in bases.
fn reach(n: usize) -> usize {
    n.div_ceil(PAIRS_PER_BASE)
}

/// The length of a hinge as a connector: its shorter side (see `bases`; a
/// side through the strand ends does not count).
fn hinge_length(sides: &[Option<(usize, usize)>; 2]) -> usize {
    sides.iter().flatten().map(|&(u, b)| bases(u, b)).min().unwrap_or(0)
}

/// A run of a strained arc: from one anchor (a pseudostem end of the
/// pseudoknot, or a branch that stacks on one) to the next, as points, and
/// its bases (see `stretch_bases`).
#[derive(Debug, Clone, Copy)]
struct Run {
    from: usize,
    to: usize,
    bases: usize,
}

/// An edge of the routes: two nodes, its longest length, and its rod (None
/// for a connector).
#[derive(Debug, Clone, Copy)]
struct Edge {
    a: usize,
    b: usize,
    len: usize,
    rod: Option<usize>,
}

/// The points of pseudoknot k: the pairs of its pseudoloops, loop by loop (from
/// `offset`), with the pseudostem at each (a pseudostem end of k, an index of
/// `pseudostems`), and whether it is a branch.
struct Points<'a> {
    unit: &'a Pseudoknots,
    k: usize,
    pseudostems: Vec<&'a Pseudostem>,
    at: Vec<(usize, usize)>,
    offset: Vec<usize>,
    stem: Vec<Option<usize>>,
    branch: Vec<bool>,
}

impl<'a> Points<'a> {
    fn new(unit: &'a Pseudoknots, k: usize) -> Self {
        let (mut at, mut offset, mut branch) = (Vec::new(), vec![0; unit.pseudoloops.len()], Vec::new());
        for v in unit.loops_of(k) {
            offset[v] = at.len();
            let l = &unit.pseudoloops[v];
            at.extend((0..l.pseudoknot.len()).map(|t| (v, t)));
            branch.extend(l.pseudoknot.iter().map(Option::is_none));
        }
        let pseudostems: Vec<&Pseudostem> = unit.pseudostems_of(k).collect();
        let mut stem = vec![None; at.len()];
        for (s, pseudostem) in pseudostems.iter().enumerate() {
            for &(v, t) in pseudostem.at.iter().flatten() {
                stem[offset[v] + t] = Some(s);
            }
        }
        Points { unit, k, pseudostems, at, offset, stem, branch }
    }

    fn index(&self, (v, t): (usize, usize)) -> usize {
        self.offset[v] + t
    }

    /// The junctions it can have: the segment after point i, of at most one
    /// base, strained (by k: it ends at a pseudostem end of k), between two
    /// pseudostem ends of k or a pseudostem end and a branch.
    fn candidates(&self, segments: &[Vec<Cow<[Base]>>], strained: &[Vec<bool>]) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for i in 0..self.at.len() {
            let (v, t) = self.at[i];
            let n = self.unit.pseudoloops[v].traced.pairs().len();
            let (u, j) = ((t + 1) % n, self.index((v, (t + 1) % n)));
            if n < 2 || segments[v][u].len() > 3 || !strained[v][u] {
                continue;
            }
            let ends = match (self.stem[i], self.stem[j]) {
                (Some(a), Some(b)) => a != b,
                (Some(_), None) => self.branch[j],
                (None, Some(_)) => self.branch[i],
                (None, None) => false,
            };
            if ends {
                out.push((i, j));
            }
        }
        out
    }

    /// The runs of a configuration: the strained arcs of k, cut at the
    /// branches that are anchors.
    fn runs(&self, segments: &[Vec<Cow<[Base]>>], anchor: &[bool]) -> Vec<Run> {
        let mut runs = Vec::new();
        for v in self.unit.loops_of(self.k) {
            let n = self.unit.pseudoloops[v].traced.pairs().len();
            for (start, end) in self.unit.pseudoloops[v].arcs(self.k) {
                let mut from = start;
                for d in 1..=(end + n - start - 1) % n + 1 {
                    let to = (start + d) % n;
                    if to == end || anchor[self.index((v, to))] {
                        let bases = stretch_bases(&segments[v], n, from, to);
                        runs.push(Run { from: self.index((v, from)), to: self.index((v, to)), bases });
                        from = to;
                    }
                }
            }
        }
        runs
    }

}

/// The junction sets: no point in two junctions; at most MAX_JUNCTION_SETS,
/// the empty one first.
fn junction_sets(candidates: &[(usize, usize)], points: usize) -> Vec<Vec<(usize, usize)>> {
    fn grow(c: &[(usize, usize)], used: &mut Vec<bool>, set: &mut Vec<(usize, usize)>,
        out: &mut Vec<Vec<(usize, usize)>>) {
        if out.len() > MAX_JUNCTION_SETS {
            return;
        }
        let Some((&(i, j), rest)) = c.split_first() else {
            out.push(set.clone());
            return;
        };
        grow(rest, used, set, out);
        if !used[i] && !used[j] {
            (used[i], used[j]) = (true, true);
            set.push((i, j));
            grow(rest, used, set, out);
            set.pop();
            (used[i], used[j]) = (false, false);
        }
    }
    let mut out = Vec::new();
    grow(candidates, &mut vec![false; points], &mut Vec::new(), &mut out);
    if out.len() > MAX_JUNCTION_SETS {
        out.truncate(1);
    }
    out
}

/// The shortest route from node x to node y of rod `skip`: without its
/// stretches, the connectors between x and y, and its other nodes (a route
/// through them closes two rings, each checked on its own). None if there
/// is none.
fn shortest_route(nodes: usize, edges: &[Edge], skip: usize, on_rod: &[usize], x: usize, y: usize) -> Option<usize> {
    let mut best = vec![usize::MAX; nodes];
    let mut heap = BinaryHeap::from([Reverse((0, x))]);
    while let Some(Reverse((d, a))) = heap.pop() {
        if a == y {
            return Some(d);
        }
        if d > best[a] {
            continue;
        }
        for e in edges.iter().filter(|e| e.rod != Some(skip) && (e.a == a || e.b == a)) {
            let b = if e.a == a { e.b } else { e.a };
            if e.rod.is_none() && (a, b) == (x, y) || b != y && on_rod.contains(&b) {
                continue;
            }
            if d + e.len < best[b] {
                best[b] = d + e.len;
                heap.push(Reverse((d + e.len, b)));
            }
        }
    }
    None
}

/// The checks of a configuration (see `PKParams`), as (note, penalty). The
/// nodes are the points glued by the junctions, two per hinge (the ends of the
/// pieces beside it), and where a ring closes; the rods are the pieces of the
/// pseudostems, stacked across junctions. Per rod, between any two of its
/// nodes: each connector between them (a strained run, or a hinge) and the
/// shortest route without them span the pairs between them. None if the stacked
/// pieces close into a ring.
fn checks(p: &PKParams, points: &Points, runs: &[Run], junctions: &[(usize, usize)],
) -> Option<Checks> {
    let n = points.at.len();
    let mut node: Vec<usize> = (0..n).collect();
    for &(i, j) in junctions {
        node[j] = node[i];
    }
    // The pieces (two nodes, pairs, pseudostem) and hinges (connectors), in
    // order along each pseudostem from its first end.
    let mut nodes = n;
    let mut pieces: Vec<(usize, usize, usize, usize)> = Vec::new();
    let mut hinges: Vec<Edge> = Vec::new();
    let mut new = || {
        nodes += 1;
        nodes - 1
    };
    for (s, stem) in points.pseudostems.iter().enumerate() {
        // A ring ends where it starts, after its last hinge.
        let start = stem.at[0].map_or_else(&mut new, |e| node[points.index(e)]);
        let end = stem.at[1].map_or(start, |e| node[points.index(e)]);
        let mut from = start;
        for (h, &pairs) in stem.pieces.iter().enumerate() {
            let last = h + 1 == stem.pieces.len();
            let to = if last && stem.hinges.len() < stem.pieces.len() { end } else { new() };
            pieces.push((from, to, pairs, s));
            if let Some(sides) = stem.hinges.get(h) {
                from = if last { end } else { new() };
                hinges.push(Edge { a: to, b: from, len: hinge_length(sides), rod: None });
            }
        }
    }
    // The rods: pieces that meet at a node (across a junction; at most two
    // per node), in order along the rod, as (node, pairs so far, piece
    // before it).
    let mut at_node = vec![Vec::new(); nodes];
    for (q, &(a, b, ..)) in pieces.iter().enumerate() {
        at_node[a].push(q);
        at_node[b].push(q);
    }
    let other = |q: usize, x: usize| if pieces[q].0 == x { pieces[q].1 } else { pieces[q].0 };
    let mut seen = vec![false; pieces.len()];
    let mut rods: Vec<Vec<(usize, usize, Option<usize>)>> = Vec::new();
    for start in 0..pieces.len() {
        if seen[start] {
            continue;
        }
        // Walk back to an end of the rod, then along it.
        let (mut at, mut prev) = (pieces[start].0, start);
        while let Some(&q) = at_node[at].iter().find(|&&q| q != prev) {
            if q == start {
                return None;
            }
            (at, prev) = (other(q, at), q);
        }
        let (mut rod, mut pairs) = (vec![(at, 0, None)], 0);
        while let Some(&q) = at_node[at].iter().find(|&&q| !seen[q]) {
            seen[q] = true;
            at = other(q, at);
            pairs += pieces[q].2;
            rod.push((at, pairs, Some(q)));
        }
        rods.push(rod);
    }
    let strained: Vec<&Run> = runs.iter().filter(|r| !junctions.contains(&(r.from, r.to))).collect();
    let mut edges = hinges.clone();
    edges.extend(strained.iter().map(|r| Edge { a: node[r.from], b: node[r.to], len: r.bases, rod: None }));
    for (q, rod) in rods.iter().enumerate() {
        for (i, x) in rod.iter().enumerate() {
            for y in &rod[i + 1..] {
                edges.push(Edge { a: x.0, b: y.0, len: reach(y.1 - x.1), rod: Some(q) });
            }
        }
    }
    let mut out = Vec::new();
    for (q, rod) in rods.iter().enumerate() {
        let on_rod: Vec<usize> = rod.iter().map(|r| r.0).collect();
        for (i, &(x, px, _)) in rod.iter().enumerate() {
            for (w, &(y, py, piece)) in rod[i + 1..].iter().enumerate() {
                let pairs = py - px;
                // A single piece: a run that arrives at its pseudostem crosses
                // its major groove (the other end is a junction), else the
                // minor.
                let single = (w == 0).then_some(piece).flatten().map(|q| pieces[q].3);
                let name = match single.map(|s| points.pseudostems[s]) {
                    Some(s) if s.pieces.len() == 1 => format!("pseudostem {:?}, {pairs} pairs", s.ends[0]),
                    Some(s) => format!("pseudostem {:?}, piece of {pairs} pairs", s.ends[0]),
                    None => format!("rod of {pairs} pairs"),
                };
                for r in strained.iter().filter(|r| {
                    let (a, b) = (node[r.from], node[r.to]);
                    (a, b) == (x, y) || (a, b) == (y, x)
                }) {
                    let arrives = single
                        .is_some_and(|s| points.stem[r.to] == Some(s) && points.stem[r.from] != Some(s));
                    let m = shortest(if arrives { &MAJOR_GROOVE_MIN } else { &MINOR_GROOVE_MIN }, pairs);
                    out.push((format!("{name}, arc {} (min {m})", r.bases), p.too_short(r.bases, m)));
                }
                for e in hinges.iter().filter(|e| (e.a, e.b) == (x, y) || (e.a, e.b) == (y, x)) {
                    let m = shortest(&MINOR_GROOVE_MIN, pairs);
                    out.push((format!("{name}, hinge {} (min {m})", e.len), p.too_short(e.len, m)));
                }
                if let Some(d) = shortest_route(nodes, &edges, q, &on_rod, x, y) {
                    let m = shortest(&MINOR_GROOVE_MIN, pairs);
                    out.push((format!("{name}, shortest {m}, route {d}"), p.too_short(d, m)));
                }
            }
        }
    }
    Some(out)
}

impl Fuzzyfold {
    /// The stacks across a junction: the segment before pair `to` of a loop,
    /// of at most one base, between pairs `from` and `to`. Flush (no base),
    /// or across a mismatch of its base with the last base before `from` or
    /// the first after `to`, which that run then lacks. A mismatch that
    /// could pair would be a pair of the structure. With the terminal
    /// penalties (AU, GU) of both pairs, as in a helix end.
    fn stacks(&self, sequence: &[Base], pairs: &[(usize, usize)], segments: &[Cow<[Base]>],
        from: usize, to: usize,
    ) -> Result<Vec<(&'static str, i32, Lacks)>, EnergyError> {
        let vrna = &self.vrna;
        let bases = |t: usize| (sequence[pairs[t].0], sequence[pairs[t].1]);
        let (p, q) = (bases(from), bases(to));
        let penalties = vrna.helix_end(p, None, None, &vrna.mismatch_exterior, &mut |_, _| ())?
            + vrna.helix_end(q, None, None, &vrna.mismatch_exterior, &mut |_, _| ())?;
        let junction = &segments[to];
        if junction.len() == 2 {
            return Ok(vec![("flush", vrna.stack((p.1, p.0), q)? + penalties, Lacks::None)]);
        }
        let x = junction[1];
        let mut stacks = Vec::new();
        let before = &segments[from];
        if before.len() > 2 && !vrna.can_pair(before[before.len() - 2], x) {
            let e = vrna.dangles(p, Some(before[before.len() - 2]), Some(x), &vrna.mismatch_exterior);
            stacks.push(("mismatch before", e + COAXIAL_MISMATCH + penalties, Lacks::Before));
        }
        let after = &segments[(to + 1) % segments.len()];
        if after.len() > 2 && !vrna.can_pair(x, after[1]) {
            let e = vrna.dangles(q, Some(x), Some(after[1]), &vrna.mismatch_exterior);
            stacks.push(("mismatch after", e + COAXIAL_MISMATCH + penalties, Lacks::After));
        }
        Ok(stacks)
    }

    /// The configurations of pseudoknot k, the one without stacks (the
    /// general model) first, and the checks of that one as notes. With
    /// `coaxial_stacks`, in pseudoknots of at most two pseudostems, every set of
    /// junctions: a segment of at most one base between two pseudostem ends,
    /// or a pseudostem end and a branch, where they stack; each point stacks at
    /// most once. `segments`, `strained` (see `Pseudoloop::strained`) and
    /// `ends` (the helix end of each pair, see `helix_end_energy`) per loop.
    pub(super) fn configurations(&self, sequence: &[Base], unit: &Pseudoknots, k: usize,
        segments: &[Vec<Cow<[Base]>>], strained: &[Vec<bool>], ends: &[Vec<i32>],
    ) -> Result<(Vec<Configuration>, Checks), EnergyError> {
        let p = &self.pk_params;
        let points = Points::new(unit, k);
        let n = points.at.len();
        // Stacks in pseudoknots of at most two pseudostems, for now.
        let stacked = self.coaxial_stacks && points.pseudostems.len() <= 2;
        let candidates = if stacked { points.candidates(segments, strained) } else { Vec::new() };
        let mut configurations = Vec::new();
        let mut notes = Vec::new();
        for junctions in junction_sets(&candidates, n) {
            let mut anchor: Vec<bool> = points.stem.iter().map(Option::is_some).collect();
            for &(i, j) in &junctions {
                (anchor[i], anchor[j]) = (true, true);
            }
            let runs = points.runs(segments, &anchor);
            // The stacks of each junction, and every choice of them.
            let mut choices: Vec<Choice> = vec![(String::new(), 0, Vec::new())];
            for &(i, j) in &junctions {
                let ((v, from), (_, to)) = (points.at[i], points.at[j]);
                let pairs = unit.pseudoloops[v].traced.pairs();
                let pair = (pairs[from].0.min(pairs[from].1), pairs[from].0.max(pairs[from].1));
                let mut next = Vec::new();
                for (name, e, lacks) in self.stacks(sequence, pairs, &segments[v], from, to)? {
                    // The run that gives the base of a mismatch.
                    let lack = match lacks {
                        Lacks::None => None,
                        Lacks::Before => runs.iter().position(|r| r.to == i),
                        Lacks::After => runs.iter().position(|r| r.from == j),
                    };
                    for (names, sum, lacking) in &choices {
                        let names = format!("{names}{}{pair:?} {name}", if names.is_empty() { "" } else { ", " });
                        let lacking = lacking.iter().copied().chain(lack).collect();
                        next.push((names, sum + e - ends[v][from] - ends[v][to], lacking));
                    }
                }
                choices = next;
            }
            for (name, e, lacking) in choices {
                let mut runs = runs.clone();
                for r in lacking {
                    runs[r].bases = runs[r].bases.saturating_sub(1);
                }
                let Some(checks) = checks(p, &points, &runs, &junctions) else { continue };
                let penalty: i32 = checks.iter().map(|c| c.1).sum();
                if junctions.is_empty() {
                    configurations.push(("unstacked".to_string(), penalty));
                    notes = checks;
                } else if penalty == 0 {
                    // Stacks form only if every span is long enough.
                    configurations.push((name, e));
                }
            }
        }
        Ok((configurations, notes))
    }
}
