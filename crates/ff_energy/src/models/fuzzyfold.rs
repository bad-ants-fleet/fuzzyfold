//! The energy model of fuzzyfold: the loops of ViennaRNA, and pseudoknots
//! with the pseudoloop terms of `PKParams`.

use std::borrow::Cow;
use std::fmt;
use std::sync::atomic::{AtomicBool, Ordering};
use log::warn;

use crate::Base;
use crate::EnergyModel;
use crate::EnergyError;
use crate::parameters::*;
use crate::decomposition::Pseudoknots;
use crate::decomposition::Pseudostem;
use crate::decomposition::Pseudoloop;
use crate::decomposition::Gap;
use crate::decomposition::Loop;
use crate::EnergyTerms;
use crate::Note;
use crate::LoopDecomposition;
use super::viennarna::ViennaRNA;

mod configurations;

/// The energy model of fuzzyfold: the loops of [`ViennaRNA`], pseudoknots
/// with `PKParams`, and structures of several strands independent of the
/// order of the strands. The open circle costs the initiation of a hairpin
/// loop of its ring (3/2 RT ln(n) in ViennaRNA 2.8). This is the model
/// under development; `ViennaRNA` stays as it is.
///
/// ```
/// use ff_structure::MultiPairTable;
/// use ff_energy::{EnergyModel, Fuzzyfold, NucleotideVec};
///
/// // The extended RNA parameters (rna_extended) at 37 C.
/// let model = Fuzzyfold::default();
///
/// // Two strands (+ separates them): the energy includes the duplex
/// // initiation, and does not depend on the order of the strands.
/// let seq = NucleotideVec::try_from_rna("GGGGAAA+UUUCCCC").unwrap();
/// let duplex = MultiPairTable::try_from("((((...+...))))").unwrap();
/// let swapped_seq = NucleotideVec::try_from_rna("UUUCCCC+GGGGAAA").unwrap();
/// let swapped = MultiPairTable::try_from("...((((+))))...").unwrap();
/// let energy = model.energy_of_structure(&seq, &duplex).unwrap();
/// assert_eq!(energy, model.energy_of_structure(&swapped_seq, &swapped).unwrap());
/// println!("{:.2} kcal/mol", energy as f64 / 100.0);
/// ```
pub struct Fuzzyfold {
    /// The loop energies, shared with ViennaRNA until the models diverge.
    vrna: ViennaRNA,
    /// The pseudoknot parameters.
    pk_params: PKParams,
    /// Whether pseudoknots of at most two pseudostems are evaluated with
    /// coaxial stacks.
    coaxial_stacks: bool,
    /// Whether the configurations of a pseudoknot are summed as an ensemble
    /// (else the lowest counts, the default).
    assignment_sum: bool,
}

impl Default for Fuzzyfold {
    fn default() -> Self {
        Self::from_thermo_params(&RNA_EXTENDED, 37.0)
    }
}

impl Fuzzyfold {
    /// A model from fitted parameters, at 37 C only.
    pub fn from_andronescu_params(params: &'static AndronescuParams) -> Self {
        Self { vrna: ViennaRNA::from_andronescu_params(params), pk_params: PKParams::default(),
            coaxial_stacks: true, assignment_sum: false }
    }

    /// A model from thermodynamic parameters, rescaled to a temperature in
    /// Celsius. The pseudoknot parameters are not rescaled.
    pub fn from_thermo_params(params: &'static RNAThermoParams, celsius: f64) -> Self {
        Self { vrna: ViennaRNA::from_thermo_params(params, celsius), pk_params: PKParams::default(),
            coaxial_stacks: true, assignment_sum: false }
    }

    /// Replace the pseudoknot parameters (see [`PKParams`] for how they are
    /// applied). Every model starts with `PKParams::default()`.
    ///
    /// The parameters are given at 37 C only: they are not rescaled with
    /// the temperature of the model.
    ///
    /// ```rust
    /// use ff_energy::{Fuzzyfold, parameters::{RNA_TURNER_2004, PKParams}};
    /// let model = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0)
    ///     .with_pseudoknot_params(PKParams { arc: 250, ..PKParams::default() });
    /// ```
    pub fn with_pseudoknot_params(mut self, params: PKParams) -> Self {
        self.pk_params = params;
        self
    }

    /// Whether pseudoknots of at most two pseudostems (H-types, kissing
    /// hairpins) are evaluated with coaxial stacks (see [`PKParams`]); every
    /// model starts with it. Without it, all pseudoknots follow the general
    /// model, which has no stacks.
    ///
    /// ```rust
    /// use ff_energy::Fuzzyfold;
    /// let model = Fuzzyfold::default().with_coaxial_stacks(false);
    /// ```
    pub fn with_coaxial_stacks(mut self, on: bool) -> Self {
        self.coaxial_stacks = on;
        self
    }

    /// Whether the configurations of a pseudoknot with coaxial stacks (see
    /// [`PKParams`]) are summed as an ensemble, -RT ln(sum of exp(-G/RT)).
    /// Every model starts without it: the lowest one counts.
    ///
    /// ```rust
    /// use ff_energy::Fuzzyfold;
    /// let model = Fuzzyfold::default().with_assignment_sum(true);
    /// ```
    pub fn with_assignment_sum(mut self, on: bool) -> Self {
        self.assignment_sum = on;
        self
    }

    /// The energy of the loops of pseudoknots (see `PKParams`). Per
    /// pseudoknot, `arc` per strained arc, `stem_too_long` for long rigid
    /// pieces, and its configurations (see `configurations`).
    /// Per loop, the helix ends (see `helix_end_energy`).
    /// The duplex initiation is a term of the complexes (see
    /// `EnergyModel::energy_of_complex_initiations`). Its parts to `note`.
    fn pseudoknots_energy<N: FnMut(fmt::Arguments, i32) + ?Sized>(&self, sequence: &[Base], unit: &Pseudoknots,
        note: &mut N,
    ) -> Result<i32, EnergyError> {
        let (p, vrna) = (&self.pk_params, &self.vrna);
        if (vrna.temperature - T_REF_CELSIUS).abs() > 1e-6 {
            warn_unscaled_pseudoknots(vrna.temperature);
        }
        let mut en = 0;
        let mut add = |args: fmt::Arguments, e: i32| {
            note(args, e);
            en += e;
        };
        let segments: Vec<Vec<_>> = unit.pseudoloops.iter().map(|l| l.traced.segments(sequence).collect()).collect();
        let strained: Vec<Vec<bool>> = unit.pseudoloops.iter().map(Pseudoloop::strained).collect();
        // The helix end of each pair of each loop, in the general model.
        let ends = unit.pseudoloops.iter().zip(&segments).zip(&strained)
            .map(|((l, segments), strained)| (0..l.traced.pairs().len())
                .map(|t| self.helix_end_energy(sequence, l, segments, strained, t, &mut |_, _| ())).collect())
            .collect::<Result<Vec<Vec<i32>>, _>>()?;
        for k in 0..unit.count() {
            let pseudostems: Vec<&Pseudostem> = unit.pseudostems_of(k).collect();
            // The bases of each strained arc.
            let loops: Vec<usize> = unit.loops_of(k).collect();
            let arcs: Vec<usize> = if loops.is_empty() {
                // A ring: its hinges are its arcs, each with both sides
                // (without the side through the strand ends).
                if pseudostems.iter().any(|s| s.hinges.is_empty()) {
                    return Err(EnergyError::RigidRing);
                }
                pseudostems.iter().flat_map(|s| &s.hinges)
                    .map(|sides| sides.iter().flatten().map(|&(u, b)| bases(u, b)).sum()).collect()
            } else {
                let segments = &segments;
                loops.iter().flat_map(|&v| {
                    let n = unit.pseudoloops[v].traced.pairs().len();
                    unit.pseudoloops[v].arcs(k).into_iter()
                        .map(move |(from, to)| stretch_bases(&segments[v], n, from, to))
                }).collect()
            };
            add(format_args!("Pseudoknot {k}, {} pseudostems: strained arcs x {}, bases {arcs:?}", pseudostems.len(),
                arcs.len()), arcs.iter().map(|&u| p.arc(u)).sum());
            for s in &pseudostems {
                for &n in s.pieces.iter().filter(|&&n| n > RIGID_MAX_PAIRS) {
                    add(format_args!("Pseudoknot {k}: pseudostem {:?}, rigid piece of {n} pairs", s.ends[0]),
                        p.stem_too_long);
                }
            }
            let (configurations, checks) = self.configurations(sequence, unit, k, &segments, &strained, &ends)?;
            if configurations.len() == 1 {
                for (name, e) in checks {
                    add(format_args!("Pseudoknot {k}: {name}"), e);
                }
            } else {
                add(format_args!("Pseudoknot {k}: configurations: {}", list(&configurations)),
                    self.combine(&configurations));
            }
        }
        for ((l, segments), strained) in unit.pseudoloops.iter().zip(&segments).zip(&strained) {
            let open = matches!(l.traced.gap(), Gap::Open { .. });
            debug_assert!(!open || !strained[0] && !strained[l.traced.pairs().len()],
                "The segments to the strand ends are not strained.");
            for (t, &(a, b)) in l.traced.pairs().iter().enumerate() {
                self.helix_end_energy(sequence, l, segments, strained, t,
                    &mut |part, e| add(format_args!("helix end ({a}, {b}): {part}"), e))?;
            }
        }
        Ok(en)
    }

    /// The helix end of pair t of a pseudoloop in the general model:
    /// terminal penalty, and dangles (as in d2) only into segments that are
    /// not strained; its parts to `note`. A coaxial stack replaces it (see
    /// `configurations`).
    fn helix_end_energy<N: FnMut(fmt::Arguments, i32) + ?Sized>(&self, sequence: &[Base], l: &Pseudoloop,
        segments: &[Cow<[Base]>], strained: &[bool], t: usize, note: &mut N,
    ) -> Result<i32, EnergyError> {
        let vrna = &self.vrna;
        let (a, b) = l.traced.pairs()[t];
        let u = (t + 1) % segments.len();
        debug_assert!(l.pseudoknot[t].is_some() || strained[t] == strained[u],
            "Only a strained stem ends a strained segment.");
        let (f5, f3) = flanks(segments, t);
        vrna.helix_end((sequence[a], sequence[b]), f5.filter(|_| !strained[t]), f3.filter(|_| !strained[u]),
            &vrna.mismatch_exterior, note)
    }

    /// The configurations of a pseudoknot as one energy: their ensemble
    /// (-RT ln of the sum of exp(-G/RT)), or the lowest (see
    /// `with_assignment_sum`).
    fn combine(&self, configurations: &[configurations::Configuration]) -> i32 {
        let min = configurations.iter().map(|c| c.1).min().unwrap();
        if !self.assignment_sum {
            return min;
        }
        let kt = 100.0 * GAS_CONSTANT * (self.vrna.temperature + ZERO_CELSIUS_KELVIN);
        let sum: f64 = configurations.iter().map(|c| (-(c.1 - min) as f64 / kt).exp()).sum();
        (min as f64 - kt * sum.ln()).round() as i32
    }

    /// The open circle closes a ring of n bases: the initiation of a hairpin
    /// loop of the same ring, n - 2 unpaired bases closed by a pair.
    fn open_circle(&self, n: usize) -> Result<i32, EnergyError> {
        self.vrna.hairpin_initiation(n.saturating_sub(2))
    }

    /// The loops of ViennaRNA, but the open circle; its parts to `note`.
    fn loop_energy<N: FnMut(fmt::Arguments, i32) + ?Sized>(&self, sequence: &[Base], l: &Loop,
        note: &mut N,
    ) -> Result<i32, EnergyError> {
        match l.gap() {
            Gap::Wrap { last, first } if l.pairs().is_empty() => {
                let e = self.open_circle(last - first + 1)?;
                note(format_args!("open circle {}", last - first + 1), e);
                Ok(e)
            }
            _ => self.vrna.loop_energy(sequence, l, note),
        }
    }
}

impl EnergyModel for Fuzzyfold {
    fn temperature(&self) -> f64 {
        self.vrna.temperature()
    }

    fn can_pair(&self, b1: Base, b2: Base) -> bool {
        self.vrna.can_pair(b1, b2)
    }

    fn min_hairpin_size(&self) -> usize {
        self.vrna.min_hairpin_size()
    }

    fn energy_of_loop(&self, sequence: &[Base], l: &Loop) -> Result<i32, EnergyError> {
        self.loop_energy(sequence, l, &mut |_, _| ())
    }

    fn energy_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots) -> Result<i32, EnergyError> {
        self.pseudoknots_energy(sequence, p, &mut |_, _| ())
    }

    fn energy_of_complex_initiations<T: LoopDecomposition>(&self, structure: &T) -> i32 {
        self.vrna.energy_of_complex_initiations(structure)
    }
}

impl EnergyTerms for Fuzzyfold {
    fn terms_of_loop(&self, sequence: &[Base], l: &Loop, note: &mut Note) -> Result<i32, EnergyError> {
        self.loop_energy(sequence, l, note)
    }

    fn terms_of_pseudoknots(&self, sequence: &[Base], p: &Pseudoknots, note: &mut Note) -> Result<i32, EnergyError> {
        self.pseudoknots_energy(sequence, p, note)
    }
}

/// Pseudoknot parameters are given at 37 C only. Warn (once per process) 
/// when a pseudoknot is evaluated at another temperature.
fn warn_unscaled_pseudoknots(celsius: f64) {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if !WARNED.swap(true, Ordering::Relaxed) {
        warn!("Pseudoknot parameters are given at 37 C and are not rescaled to {} C.", celsius);
    }
}

/// Configurations as a list of names and energies in kcal/mol.
fn list(configurations: &[configurations::Configuration]) -> String {
    configurations.iter().map(|(name, e)| format!("{name} {:.2}", *e as f64 / 100.0)).collect::<Vec<_>>().join(", ")
}

/// The bases of a stretch of `unpaired` bases that passes `pairs` pairs
/// (branches): PAIR_REACH per pair.
fn bases(unpaired: usize, pairs: usize) -> usize {
    unpaired + PAIR_REACH * pairs
}

/// The bases of a loop of n pairs from pair `from` to pair `to` in loop
/// order (see `bases`): the unpaired bases of the segments after `from` up
/// to `to`, and the pairs between them.
fn stretch_bases(segments: &[Cow<[Base]>], n: usize, from: usize, to: usize) -> usize {
    let count = (to + n - from - 1) % n + 1;
    bases((1..=count).map(|d| segments[(from + d) % n].len() - 2).sum(), count - 1)
}

/// The flanks of pair t of a loop: the base before it in the segment before,
/// the base after it in the segment after (also if paired, as `-d2`).
fn flanks(segments: &[Cow<[Base]>], t: usize) -> (Option<Base>, Option<Base>) {
    let (before, after) = (&segments[t], &segments[(t + 1) % segments.len()]);
    (before.len().checked_sub(2).map(|d| before[d]), after.get(1).copied())
}

#[cfg(test)]
mod tests {
    use ff_structure::MultiPairTable;
    use crate::NucleotideVec;
    use super::*;
    use crate::decomposition::EvalUnit;

    /// The energy of a structure.
    fn energy(model: &Fuzzyfold, seq: &str, db: &str) -> Result<i32, EnergyError> {
        model.energy_of_structure(&NucleotideVec::try_from_rna(seq).unwrap(), &MultiPairTable::try_from(db).unwrap())
    }

    /// The loops of pseudoknots of a structure.
    fn unit_of(db: &str) -> Pseudoknots {
        MultiPairTable::try_from(db).unwrap().units().into_iter()
            .find_map(|r| match r { EvalUnit::Pseudoknots(r) => Some(r), _ => None }).unwrap()
    }

    /// Parameters with a different value for every term.
    const PK: PKParams = PKParams { arc: 311, arc_log: 0, span_too_short: 270, stem_too_long: 170 };

    /// Terminal penalty and the dangles d5 and d3 (if any) of a helix end
    /// (p5, p3); a mismatch from the multiloop table if both its segments are
    /// strained, else from the exterior loop.
    fn helix_end(model: &Fuzzyfold, seq: &[Base], (p5, p3): (usize, usize), d5: Option<usize>, d3: Option<usize>,
        strained: bool,
    ) -> i32 {
        let v = &model.vrna;
        let mismatch = if strained { &v.mismatch_multi } else { &v.mismatch_exterior };
        v.helix_end((seq[p5], seq[p3]), d5.map(|d| seq[d]), d3.map(|d| seq[d]), mismatch, &mut |_, _| ()).unwrap()
    }

    /// The terminal penalty of a helix end (p5, p3) without dangles.
    fn terminal(model: &Fuzzyfold, seq: &[Base], end: (usize, usize)) -> i32 {
        helix_end(model, seq, end, None, None, false)
    }

    #[test]
    fn pseudoknot_with_closing_pair() {
        // (.[[[....(((((]]]......)))))..): two crossing stems enclosed by a
        // pair. The pseudoknot's outside is a segment of its pseudoloop, the
        // closing pair a child; initiated as in the exterior. A cycle of two
        // stems in a closed pseudoloop: four strained arcs.
        let seq = NucleotideVec::try_from_rna("GAGCGAUUUCUGACCGCUUUUUUGUCAGAAC").unwrap();
        let unit = unit_of("(.[[[....(((((]]]......)))))..)");
        assert_eq!((unit.count(), unit.pseudostems.len()), (1, 2));
        // In a closed pseudoloop, every segment is strained.
        assert!(unit.pseudoloops.iter().all(|l| l.strained().iter().all(|&s| s)));
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let terms = crate::energy_terms(&model, &seq, &MultiPairTable::try_from("(.[[[....(((((]]]......)))))..)")
            .unwrap()).unwrap();
        let two = terms.iter().find(|t| t.0.contains(": configurations")).unwrap();
        // Helix ends, all in the pseudoloop and between strained segments:
        // two per stem, and the closing pair; no dangles.
        let ends = [(2, 16), (23, 13), (14, 4), (9, 27), (30, 0)]
            .iter().map(|&e| terminal(&model, &seq, e)).sum::<i32>();
        assert_eq!(model.energy_of_pseudoknots(&seq, &unit).unwrap(), 4 * PK.arc + ends + two.1);
    }

    /// The ensemble energy of configurations (in dcal/mol) at 37 C.
    fn ensemble(configurations: &[f64]) -> i32 {
        let kt = 100.0 * GAS_CONSTANT * (T_REF_CELSIUS + ZERO_CELSIUS_KELVIN);
        let sum: f64 = configurations.iter().map(|g| (-g / kt).exp()).sum();
        (-kt * sum.ln()).round() as i32
    }

    #[test]
    fn two_stems_flush() {
        // .(((.[[[[)))...]]]].: S1 of 3 pairs, S2 of 4; L1 (1 base), L2
        // (none), L3 (3 bases) and the outside (free). The outer ends dangle
        // into the tails; nothing dangles into strained linkers.
        let seq = NucleotideVec::try_from_rna("AGGGACCCCCCCAAAGGGGA").unwrap();
        let unit = unit_of(".(((.[[[[)))...]]]].");
        let model = Fuzzyfold::default().with_pseudoknot_params(PK).with_assignment_sum(true);
        let s1_outer = helix_end(&model, &seq, (1, 11), Some(0), None, false);
        let s2_outer = helix_end(&model, &seq, (5, 18), None, Some(19), false);
        let [s2_inner, s1_inner] = [(15, 8), (9, 3)].map(|e| terminal(&model, &seq, e));
        let ends = s1_outer + s2_outer + s2_inner + s1_inner;
        // Unstacked: S2 is spanned by L1 and L2 (1 base), not its minor
        // groove (at least 3): too short.
        let short = PK.span_too_short;
        // Across L2, S2 stacks on S1: L1 (1) crosses the major groove of S2
        // (at least 1), L3 (3) the minor groove of S1 (at least 2).
        let l2 = model.vrna.stack((seq[8], seq[15]), (seq[9], seq[3])).unwrap() - s2_inner - s1_inner;
        // Across L1, S1 stacks on S2: L2 (none) would cross the minor groove
        // of S2 (at least 3); the configuration cannot form.
        let expected = 3 * PK.arc + ends + ensemble(&[short as f64, l2 as f64]);
        assert_eq!(model.energy_of_pseudoknots(&seq, &unit).unwrap(), expected);
        // The lowest configuration only.
        let model = model.with_assignment_sum(false);
        assert_eq!(model.energy_of_pseudoknots(&seq, &unit).unwrap(), 3 * PK.arc + ends + short.min(l2));

        // A pseudoknot in a strained segment of another one is one
        // pseudoknot with it: ((([[[)))..<<<{{{>>>}}}..]]] has four stems and
        // one pseudoloop. (Counting crossing components instead depends on
        // the drawing, see pseudoknot_outside_is_a_segment.)
        let seq = NucleotideVec::try_from_rna("GGGCCCCCCAAGGGCCCCCCGGGAAGGG").unwrap();
        let unit = &unit_of("((([[[)))..<<<{{{>>>}}}..]]]");
        assert_eq!((unit.count(), unit.pseudostems.len()), (1, 4));
        // More than two pseudostems, no stacks (for now): no dangles into
        // strained segments, seven strained arcs. The inner H-type has no
        // bases in its linkers: its stems (3 pairs, at least 2) and the stem
        // of [[[ ]]] that holds it are spanned by no base.
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let ends = [(0, 8), (11, 19), (14, 22), (25, 5), (20, 16), (17, 13), (6, 2), (3, 27)]
            .iter().map(|&e| terminal(&model, &seq, e)).sum::<i32>();
        assert_eq!(model.energy_of_pseudoknots(&seq, unit).unwrap(), 7 * PK.arc + ends + 3 * PK.span_too_short);
    }

    /// The energy terms of a structure of G-C pairs and A, as (term, energy).
    fn terms(model: &Fuzzyfold, db: &str) -> Result<Vec<(String, i32)>, EnergyError> {
        let seq: String = db.chars().map(|c| match c {
            '(' | '[' | '{' => 'G', ')' | ']' | '}' => 'C', '+' | '^' => c, _ => 'A' }).collect();
        crate::energy_terms(model, &NucleotideVec::try_from_rna(&seq).unwrap(), &MultiPairTable::try_from(db).unwrap())
    }

    #[test]
    fn strained_arcs() {
        // Two per pseudostem, one free per open pseudoloop: 3 in an H-type, 4
        // in kissing hairpins (closed pseudoloop), also if a pair encloses them
        // (the enclosing loop is a link), 2 in kissing hairpins of two strands
        // (one pseudostem, the hairpin stems are branches).
        let arcs = |db: &str| terms(&Fuzzyfold::default(), db).unwrap().iter()
            .find_map(|t| t.0.split("strained arcs x ").nth(1).map(|n| n.split(',').next().unwrap().parse::<usize>().unwrap()))
            .unwrap();
        assert_eq!(arcs("((([[[)))...]]]"), 3);
        assert_eq!(arcs("((((..[[[[..))))((((..]]]]..))))"), 4);
        assert_eq!(arcs("(.((((..[[[[..))))((((..]]]]..)))).)"), 4);
        assert_eq!(arcs("((((..[[[[..))))+((((..]]]]..))))"), 2);
        // Two crossing stems of two strands, cut in the junction: a pseudostem
        // closed into a ring through two open loops (hinges), two arcs.
        assert_eq!(arcs("..(((..[[[+)))..]]].."), 2);
    }

    #[test]
    fn arc_lengths() {
        // An H-type traced from outside: L3 (3 bases), L2 (1), L1 (2); each
        // arc pays arc + arc_log * ln(1 + u). A hairpin in L3 counts as
        // PAIR_REACH bases.
        let model = Fuzzyfold::default().with_pseudoknot_params(PKParams { arc_log: 100, ..PK });
        let arcs = |db: &str| terms(&model, db).unwrap().into_iter().find(|t| t.0.contains("strained arcs")).unwrap();
        let ln = |u: f64| (100.0 * (1.0 + u).ln()).round() as i32;
        let (note, e) = arcs("..(((..[[[.)))...]]]..");
        assert!(note.ends_with("strained arcs x 3, bases [3, 1, 2]"), "{note}");
        assert_eq!(e, 3 * PK.arc + ln(3.0) + ln(1.0) + ln(2.0));
        let (note, _) = arcs("..(((..[[[.)))(((...)))]]]..");
        assert!(note.ends_with("bases [3, 1, 2]"), "{note}");
    }

    #[test]
    fn rings_need_a_hinge() {
        // Two circles in one helix: through the wraps a stack, or an
        // interior loop of at most 2 x 2 bases (rigid).
        let model = Fuzzyfold::default();
        assert!(matches!(terms(&model, "((((((^))))))^"), Err(EnergyError::RigidRing)));
        assert!(matches!(terms(&model, "((((((..^))))))..^"), Err(EnergyError::RigidRing)));
        // A bulge of three bases is a hinge.
        assert!(terms(&model, "((((((...^))))))^").is_ok());
    }

    #[test]
    fn rigid_pieces_too_long() {
        // Kissing hairpins with a kiss of 14 pairs: one rigid piece, two
        // pairs too long. The hairpin stems are one pseudostem through the
        // exterior loop (a hinge): pieces of 4 pairs.
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let kiss = format!("((((..{}..))))((((..{}..))))", "[".repeat(14), "]".repeat(14));
        let t = terms(&model, &kiss).unwrap();
        let long: Vec<_> = t.iter().filter(|t| t.0.contains("rigid piece")).collect();
        assert_eq!(long.len(), 1);
        assert!(long[0].0.ends_with("rigid piece of 14 pairs") && long[0].1 == PK.stem_too_long, "{long:?}");
        // A bulge of two bases in the kiss is a hinge: two pieces of 7.
        let kiss = format!("((((..{}..))))((((..{}..{}..))))", "[".repeat(14), "]".repeat(7), "]".repeat(7));
        assert!(!terms(&model, &kiss).unwrap().iter().any(|t| t.0.contains("rigid piece")));
    }

    #[test]
    fn general_spans() {
        // Two crossing stems in the general model (without stacks): each is
        // spanned across its minor groove by the shortest route around it.
        // S1 (3 pairs, at least 2): L2 and L3 (2 bases each), 4. S2 (5
        // pairs, at least 4): L1 and L2, 4.
        let model = Fuzzyfold::default().with_pseudoknot_params(PK).with_coaxial_stacks(false);
        let spans = |db: &str| terms(&model, db).unwrap().into_iter().filter(|t| t.0.contains(", route "))
            .map(|(t, e)| (t.split(": ").nth(1).unwrap().to_string(), e)).collect::<Vec<_>>();
        assert_eq!(spans("..(((..[[[[[..)))..]]]]].."), [
            ("pseudostem (2, 16), 3 pairs, shortest 2, route 4".to_string(), 0),
            ("pseudostem (11, 19), 5 pairs, shortest 4, route 4".to_string(), 0)]);
        // S1 of 12 pairs (at least 9): L2 and L3 (1 base), too short.
        let short = spans("..((((((((((((.[[[.))))))))))))]]]..");
        assert_eq!(short.iter().map(|t| t.1).collect::<Vec<_>>(), [PK.span_too_short, 0], "{short:?}");
        // A pseudostem with a hinge: each piece is spanned on its own. In the
        // kissing hairpins of one strand, the hairpin stems (pieces of 5
        // pairs, at least 4) are spanned through the hinge between them (9
        // bases); the kiss (6 pairs, at least 4) by 2 + 1 bases on either
        // hairpin: too short.
        let kiss = spans("(((((..[[[[[[.))))).........(((((..]]]]]].)))))");
        assert_eq!(kiss, [("pseudostem (12, 35), 6 pairs, shortest 4, route 3".to_string(), PK.span_too_short),
            ("pseudostem (4, 14), piece of 5 pairs, shortest 4, route 15".to_string(), 0),
            ("pseudostem (4, 14), piece of 5 pairs, shortest 4, route 15".to_string(), 0)]);
    }

    #[test]
    fn opposite_breaks() {
        // Two strands, each with one strand of both stems: a ring of S1 (3
        // pairs) and S2 (4 pairs), joined by the hinges L1 and L3. Each is
        // spanned across its minor groove by the other and the hinges.
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let ring = |db: &str| terms(&model, db).unwrap().into_iter().filter(|t| t.0.contains(": pseudostem"))
            .map(|t| (t.0.split(", piece of ").nth(1).unwrap().to_string(), t.1)).collect::<Vec<_>>();
        // Without bases in L1 and L3: S2 (at least 3) is spanned by S1 (3
        // pairs reach 2).
        assert_eq!(ring("..((([[[[+)))]]]].."), [("4 pairs, shortest 3, route 2".to_string(), PK.span_too_short),
            ("3 pairs, shortest 2, route 2".to_string(), 0)]);
        assert!(ring("..(((..[[[[+)))......]]]]..").iter().all(|t| t.1 == 0));
    }

    #[test]
    fn two_stems_mismatch() {
        // (((..[[[.)))...]]].: across the junction base A8, S2 stacks on S1
        // through a mismatch with A14 (last of L3, which then has 2 bases),
        // not with A3: the first of L1, which then has one base across the
        // major groove of S2 (at least 2).
        let seq = NucleotideVec::try_from_rna("GGGAACCCACCCAAAGGGA").unwrap();
        let mpt = MultiPairTable::try_from("(((..[[[.)))...]]].").unwrap();
        let model = Fuzzyfold::default();
        let terms = crate::energy_terms(&model, &seq, &mpt).unwrap();
        let two = terms.iter().find(|t| t.0.contains(": configurations")).unwrap();
        let seq: &[Base] = &seq;
        let v = &model.vrna;
        let [s1_outer, s2_inner, s1_inner] = [(0, 11), (15, 7), (9, 2)].map(|e| terminal(&model, seq, e));
        let mismatch_l3 = v.dangles((seq[15], seq[7]), Some(seq[14]), Some(seq[8]), &v.mismatch_exterior)
            + COAXIAL_MISMATCH - s2_inner - s1_inner;
        let f = |e: i32| e as f64 / 100.0;
        assert!(two.0.ends_with(&format!("configurations: unstacked 0.00, (7, 15) mismatch before {:.2}",
            f(mismatch_l3))), "{}", two.0);
        assert_eq!(two.1, 0.min(mismatch_l3));
        // The helix ends of the general model; S2 outer dangles into the tail.
        let s2_outer = helix_end(&model, seq, (5, 17), None, Some(18), false);
        let ends: i32 = terms.iter().filter(|t| t.0.starts_with("helix end")).map(|t| t.1).sum();
        assert_eq!(ends, s1_outer + s2_inner + s1_inner + s2_outer);
    }

    #[test]
    fn two_stems_branches() {
        // A hairpin in L3 can stack on S1 (0, 11) across no base, or on S2
        // across one; S2 on S1 across L2. On S1, the hairpin (as a point)
        // and the base before S2 and L2 span S1 (2 bases, at least 2); on S2,
        // L2 alone would (1 base): it cannot form.
        let seq = NucleotideVec::try_from_rna("GGGAACCCACCCGGGAAACCCAGGGA").unwrap();
        let mpt = MultiPairTable::try_from("(((..[[[.)))(((...))).]]].").unwrap();
        let terms = crate::energy_terms(&Fuzzyfold::default(), &seq, &mpt).unwrap();
        let note = &terms.iter().find(|t| t.0.contains(": configurations")).unwrap().0;
        assert!(["(7, 22) mismatch before", "(0, 11) flush"].iter().all(|c| note.contains(c)), "{note}");
        assert!(!note.contains("(12, 20)"), "{note}");
    }

    #[test]
    fn kissing_hairpins() {
        // One strand: the hairpin stems are one pseudostem through the exterior
        // loop (a hinge), the kiss of 6 pairs the other. Linkers of 1 base
        // (a0, a2) leave the kiss: across both, both stems stack on it, and
        // the linkers of 2 cross its major groove (at least 1). The hinge
        // (the linker between the hairpins) spans the rod of 16 pairs across
        // its minor groove: at least 11 bases.
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let note = |db: &str| terms(&model, db).unwrap().into_iter().find(|t| t.0.contains(": configurations"))
            .map(|t| t.0);
        let long = note("(((((..[[[[[[.))))).............(((((..]]]]]].)))))").unwrap();
        assert!(long.contains("(12, 39) mismatch before, (7, 44) mismatch before"), "{long}");
        // With one stack, the other hairpin spans the kiss across its minor
        // groove (at least 4) by 2 + 1 bases: too short. With 10 bases
        // between the hairpins, no stacks.
        assert_eq!(long.matches("mismatch").count(), 4, "{long}");
        assert_eq!(note("(((((..[[[[[[.))))).........(((((..]]]]]].)))))"), None);
        // A second hinge (an interior loop of 7 x 7) adds its shorter side:
        // 7 + 1 (the piece of 2 pairs) + 2 bases span the rod of 14 pairs (at
        // least 10); with 6 x 6, it is too short.
        let hinges = note("((.......(((..[[[[[[.))).......))..(((((..]]]]]].)))))").unwrap();
        assert!(hinges.contains("(19, 42) mismatch before, (14, 47) mismatch before"), "{hinges}");
        assert_eq!(note("((......(((..[[[[[[.)))......))..(((((..]]]]]].)))))"), None);

        // Two strands: the kiss is the only pseudostem, the hairpin stems are
        // branches; each can stack on it across the linker of one base, and
        // the other linker of its arc spans the major groove.
        let t = terms(&model, "(((((..[[[[[[.)))))+(((((..]]]]]].)))))").unwrap();
        let both = t.iter().find(|t| t.0.contains(": configurations")).unwrap();
        assert!(both.0.contains("(12, 27) mismatch before, (7, 32) mismatch before"), "{both:?}");
    }

    #[test]
    fn enclosed_strands() {
        // A strand of S2 (3 pairs) enclosed by the inner pair of S1, with
        // b bases before it and a after it: ( b [[[ a ). With a junction
        // after it, b crosses the major groove (at least 2); without stacks,
        // b + a span it (at least 2).
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let pk = |db: &str| terms(&model, db).unwrap().into_iter()
            .filter(|t| t.0.starts_with("Pseudoknot 0:")).collect::<Vec<_>>();
        // 1 + 0: too short in every configuration.
        let t = pk("((((.[[[))))...]]]");
        let short = |t: &(String, i32)| t.1 == PK.span_too_short
            && t.0.ends_with("pseudostem (7, 15), 3 pairs, shortest 2, route 1");
        assert!(t.iter().any(short), "{t:?}");
        assert!(!t.iter().any(|t| t.0.contains("configurations")), "{t:?}");
        // 1 + 1: closes without stacks.
        assert!(pk("((((.[[[.))))...]]]").iter().all(|t| t.1 == 0));
        // 2 + 0: closes, also with S2 stacked on S1.
        assert!(pk("((((..[[[))))...]]]").iter().any(|t| t.0.contains("unstacked 0.00, (8, 16) flush")));
        // Kissing hairpins with the kiss in a loop of 1 + 3 + 0 bases: the
        // other loop (7 + 3 + 0) does not help, the kiss is spanned by the
        // shortest route around it.
        let t = pk("((((((.......[[[)))))).((((.]]])))).");
        let short = |t: &(String, i32)| t.1 == PK.span_too_short
            && t.0.ends_with("pseudostem (15, 28), 3 pairs, shortest 2, route 1");
        assert!(t.iter().any(short), "{t:?}");
        assert!(!t.iter().any(|t| t.0.contains("configurations")), "{t:?}");
        // A hinge (an interior loop of 3 x 5) in S1: each piece is spanned on
        // its own, and S2 stacks on the inner piece.
        let t = pk("((((...((((..[[[[)))).....))))...]]]]");
        assert!(t.iter().any(|t| t.0.contains("configurations: unstacked 2.70, (16, 33) flush")), "{t:?}");
    }

    #[test]
    fn rigid_links_count_as_pairs() {
        // S1 of 11 pairs, and with its second pair open (a 1 x 1 interior
        // loop, rigid): as long, spanned by L3 (3 bases and a hairpin)
        // across its minor groove (at least 9) neither way.
        let seq = NucleotideVec::try_from_rna(
            "UUUAAACGGGUUUGCGGUGUAAGUGCAGCCCGUCUUACACCGUGCGGCACAGGCACUAGUACUGAUGUCGUCUACAGGGCUU").unwrap();
        for db in ["............(((((((((((...[[[[[[[)))))))))))((((((((.........))).)))))...]].]]]]].",
            "............(.(((((((((...[[[[[[[))))))))).)((((((((.........))).)))))...]].]]]]]."] {
            let mpt = MultiPairTable::try_from(db).unwrap();
            let terms = crate::energy_terms(&Fuzzyfold::default(), &seq, &mpt).unwrap();
            let check = "pseudostem (12, 43), 11 pairs, shortest 9, route 6";
            assert!(terms.iter().any(|t| t.0.ends_with(check)), "{terms:?}");
        }
    }

    #[test]
    fn rings_of_one_hinge() {
        // Two circles in one helix of 6 pairs with a bulge of three bases:
        // its shorter side (no base) cannot span the helix (at least 4).
        let model = Fuzzyfold::default().with_pseudoknot_params(PK);
        let t = terms(&model, "((((((...^))))))^").unwrap();
        let ring = t.iter().find(|t| t.0.contains(": pseudostem")).unwrap();
        assert!(ring.0.ends_with("6 pairs, hinge 0 (min 4)"), "{ring:?}");
        assert_eq!(ring.1, PK.span_too_short);
        // The hinge is the arc of the ring: its three bases.
        assert!(t.iter().any(|t| t.0.ends_with("strained arcs x 1, bases [3]")));
        // Two pieces of 3 pairs joined by interior loops of 3 x 3: each is
        // spanned by the other (reach 2) and the hinges (3 each).
        let t = terms(&model, "...(((...(((^)))...)))...^").unwrap();
        let rings: Vec<_> = t.iter().filter(|t| t.0.contains(": pseudostem")).collect();
        assert!(rings.len() == 2 && rings.iter().all(|t| t.0.ends_with("shortest 2, route 8") && t.1 == 0), "{t:?}");
    }

    #[test]
    fn pseudoknot_cut_invariance() {
        // Two strands, two parallel helices X and Y: a genuine H-type in both 
        // cuts. The overhangs end up in the outside in one cut and in the 
        // nicked segment in the other; the energy must not change.
        //   A = AAAA GGGC AAA CGGG AA,  B = A GCCC UUU CCCG
        let model = Fuzzyfold::default();
        let energy = |seq: &str, db: &str| energy(&model, seq, db).unwrap();
        assert_eq!(
            energy("AAAAGGGCAAACGGGAA+AGCCCUUUCCCG", "....((((...[[[[..+.))))...]]]]"),
            energy("AGCCCUUUCCCG+AAAAGGGCAAACGGGAA", ".((((...[[[[+....))))...]]]].."),
        );
    }

    #[test]
    fn pseudoknot_strand_order_invariance() {
        // Three strands, three helices: X = A5'.B5', Y = A3'.C5', Z = B3'.C3'.
        //   A = GGGC AAA CGGG,  B = GCCC AAA GCGC,  C = CCCG AAA GCGC
        // Y ends blunt at the A|C junction, so it is free in every drawing; 
        // what remains is the H-type X x Z.
        let model = Fuzzyfold::default();
        let energy = |seq: &str, db: &str| energy(&model, seq, db).unwrap();
        // Kissing hairpin, a band split by a nick, and the H-type with Y nested.
        let abc = energy("GGGCAAACGGG+GCCCAAAGCGC+CCCGAAAGCGC", "((((...[[[[+))))...((((+]]]]...))))");
        let cab = energy("CCCGAAAGCGC+GGGCAAACGGG+GCCCAAAGCGC", "[[[[...((((+((((...]]]]+))))...))))");
        let acb = energy("GGGCAAACGGG+CCCGAAAGCGC+GCCCAAAGCGC", "((((...((((+))))...[[[[+))))...]]]]");
        assert_eq!(abc, acb);
        assert_eq!(cab, acb);

        // Nested in one order, pseudoknotted in the others: a multiloop closed 
        // by B1-C6 with two branches, each of which hides a nick.
        let nested = energy("GUUGGG+CCCAAUAGGACAA+CCGGGUAU", ".(((((+))))...((....+))....).");
        assert_eq!(energy("CCCAAUAGGACAA+GUUGGG+CCGGGUAU", "((((...[[....+.{))))+]]....}."), nested);
        assert_eq!(energy("CCGGGUAU+CCCAAUAGGACAA+GUUGGG", "((....[.+{{{{...))....+.]}}}}"), nested);

        // A 3-way junction between H1, H2 and H3 is strained in every
        // drawing: H1 and H2 are two stems either way.
        let abc = energy("CUGUCUCUG+UUGAUUACACAGU+AACAGACGGCGCACAC", "((((.[[[[+.{{.....))))(+).]]]].......}}.");
        let acb = energy("CUGUCUCUG+AACAGACGGCGCACAC+UUGAUUACACAGU", "((((.((((+[.)))).......((.+.)).....))))]");
        assert_eq!(abc, acb);
    }

    #[test]
    fn pseudoknot_outside_is_a_segment() {
        // The outside of a pseudoknot is just another segment of its pseudoloop,
        // whichever face the drawing makes the outside.
        let model = Fuzzyfold::default();
        let energy = |seq: &str, db: &str| energy(&model, seq, db).unwrap();

        // The pseudoknot in the exterior, or enclosed by a multiloop (absorbed).
        assert_eq!(
            energy("GACAAGGCUAUGGAA+AUUGAAAUUCCUUG", ".([[[....((....+......)))..]]]"),
            energy("AUUGAAAUUCCUUG+GACAAGGCUAUGGAA", "......(((..[[[+.)]]]....))...."),
        );
        // One pseudoknot with four stems, or one in a segment of another (merged).
        assert_eq!(
            energy("AGACGACUCACCUUU+ACACAAGG+UGGACUGGAACACCAA+GUUACUGAA", 
                   "((.........(((.+[[..))).+....)).......((.+]]...)).."),
            energy("ACACAAGG+AGACGACUCACCUUU+UGGACUGGAACACCAA+GUUACUGAA", 
                   "((..(((.+[[.........))).+....]].......[[.+))...]].."),
        );
    }

    /// Whether a structure has configurations with stacks.
    fn is_stacked(model: &Fuzzyfold, seq: &str, db: &str) -> bool {
        crate::energy_terms(model, &NucleotideVec::try_from_rna(seq).unwrap(), &MultiPairTable::try_from(db).unwrap())
            .unwrap().iter().any(|(term, _)| term.contains(": configurations"))
    }

    #[test]
    fn general_model_only() {
        // Without the stacks, an H-type is as any pseudoknot: no dangles into
        // strained segments; its spans are not too short.
        let (seq, db) = ("AACGCAAAAGCGGCGAAAACGCAAA", "..(((....[[[)))....]]]...");
        let general = Fuzzyfold::default().with_coaxial_stacks(false);
        assert!(is_stacked(&Fuzzyfold::default(), seq, db) && !is_stacked(&general, seq, db));
        let seq = NucleotideVec::try_from_rna(seq).unwrap();
        let pk = unit_of(db);
        let ends = helix_end(&general, &seq, (2, 14), Some(1), None, false) + terminal(&general, &seq, (19, 11))
            + terminal(&general, &seq, (12, 4)) + helix_end(&general, &seq, (9, 21), None, Some(22), false);
        assert_eq!(general.energy_of_pseudoknots(&seq, &pk).unwrap(), 3 * PKParams::default().arc + ends);
    }

    #[test]
    fn h_types_side_by_side() {
        // Two pseudoknots in one ring: each pays for its own strained arcs,
        // and each is a cycle of two stems, the linker between them free.
        let (s, d) = ("AACGCAAAAGCGGCGAAAACGCAAA", "..(((....[[[)))....]]]...");
        let (seq, db) = (format!("{s}{s}"), format!("{d}{d}"));
        let (seq, db) = (seq.as_str(), db.as_str());
        let model = Fuzzyfold::default();
        let terms = crate::energy_terms(&model, &NucleotideVec::try_from_rna(seq).unwrap(),
            &MultiPairTable::try_from(db).unwrap()).unwrap();
        let count = |term: &str| terms.iter().filter(|t| t.0.contains(term)).count();
        assert_eq!((count("pseudostems: strained arcs x 3"), count(": configurations")), (2, 2));
        // The same as the two H-types on strands of their own, cut in the
        // linker (with or without the stacks).
        for model in [model, Fuzzyfold::default().with_coaxial_stacks(false)] {
            let e = |s: &str, d: &str| energy(&model, s, d).unwrap();
            assert_eq!(e(seq, db), e(&seq[..25], &db[..25]) + e(&seq[25..], &db[25..]));
        }
    }

    #[test]
    fn two_stem_shapes() {
        let model = Fuzzyfold::default();
        let two = |seq: &str, db: &str| is_stacked(&model, seq, db);
        // The H-type, enclosed by a pair, or on a circle; with a longer
        // junction, without stacks.
        assert!(two("AACGCAAAAGCGGCGAAAACGCAAA", "..(((....[[[)))....]]]..."));
        assert!(!two("AACGCAAAAGCGAAGCGAAAACGCAAA", "..(((....[[[..)))....]]]..."));
        assert!(two("CAAGCGAAAACGCCGCAAAAGCGAAAG", "(..(((....[[[)))....]]]...)"));
        assert!(two("AACGCAAAAGCGGCGAAAACGCAAA^", "..(((....[[[)))....]]]...^"));
        // A strand end in L1 as well: S1 is a hairpin, a branch of the loop
        // of S2 that stacks on it, in either order of the strands.
        assert!(two("AACGCAA+AAGCGGCGAAAACGCAAA", "..(((..+..[[[)))....]]]..."));
        assert!(two("AAGCGGCGAAAACGCAAA+AACGCAA", "..((([[[....)))...+..]]].."));
    }

    #[test]
    fn two_stems_strand_order_invariance() {
        let model = Fuzzyfold::default();
        // An H-type with a helix to a second strand in L3: in the other
        // order of the strands, that helix closes the pseudoloop.
        let one = ("CGCAAAAGCGGCGAACGCAA+AAGCGAACGCAAA", "(((....[[[)))..(((..+..)))..]]]...");
        let two = ("AAGCGAACGCAAA+CGCAAAAGCGGCGAACGCAA", "..(((..(((...+[[[....)))]]]..)))..");
        assert!(is_stacked(&model, one.0, one.1) && is_stacked(&model, two.0, two.1));
        assert_eq!(energy(&model, one.0, one.1).unwrap(), energy(&model, two.0, two.1).unwrap());
        // Two crossing stems with a helix to a second strand between them,
        // enclosed by a pair.
        let one = ("CAAGCGAACGCAAGCGA+ACGCAACGCAAGCGAAG", "(..(((..[[[..(((.+.)))..)))..]]]..)");
        let two = ("ACGCAACGCAAGCGAAG+CAAGCGAACGCAAGCGA", ".(((..(((..[[[..(+)..)))..]]]..))).");
        assert_eq!(energy(&model, one.0, one.1).unwrap(), energy(&model, two.0, two.1).unwrap());
    }

    #[test]
    fn circular_rotation_invariance() {
        // The strand wrap may lie in any loop: every rotation of a circle has
        // the same energy. Three hairpins: the exterior loop is a multiloop.
        let seq = "AAUGCUAAGACAUUUCCCUUCAGGGGGGGCUCCCCCGC";
        let db  = "((((......)))).(((....)))((((...))))..";
        let n = seq.len();
        let mut partner = vec![None; n];
        let mut stack = Vec::new();
        for (k, c) in db.chars().enumerate() {
            match c {
                '(' => stack.push(k),
                ')' => { let i = stack.pop().unwrap(); partner[i] = Some(k); partner[k] = Some(i); }
                _ => (),
            }
        }
        let model = Fuzzyfold::default();
        let energy = |r: usize| {
            let rseq: String = seq[r..].chars().chain(seq[..r].chars()).chain(['^']).collect();
            let rdb: String = (0..n).map(|k| match partner[(k + r) % n] {
                Some(p) if (p + n - r) % n > k => '(',
                Some(_) => ')',
                None => '.',
            }).chain(['^']).collect();
            model.energy_of_structure(&NucleotideVec::try_from_rna(&rseq).unwrap(),
                &MultiPairTable::try_from(rdb.as_str()).unwrap()).unwrap()
        };
        let e0 = energy(0);
        for r in 1..n {
            assert_eq!(energy(r), e0, "rotation {r}");
        }
    }

    #[test]
    fn open_circle_energy() {
        // The initiation of a hairpin loop with n - 2 unpaired bases (Turner
        // 2004: 7.10 kcal/mol for 18, 7.70 + 1.07856 ln(98 / 30) for 98).
        let model = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0);
        let energy = |n: usize| {
            let seq = format!("{}^", "A".repeat(n));
            let db = format!("{}^", ".".repeat(n));
            model.energy_of_structure(&NucleotideVec::try_from_rna(&seq).unwrap(),
                &MultiPairTable::try_from(db.as_str()).unwrap())
        };
        assert_eq!(energy(20).unwrap(), 710);
        assert_eq!(energy(100).unwrap(), 897);
        assert_eq!(energy(5).unwrap(), 540);
        assert!(matches!(energy(4), Err(EnergyError::HairpinTooSmall { size: 2, min: 3 })));
        // ViennaRNA 2.8: 3/2 RT ln(n).
        let vrna = ViennaRNA::default();
        assert_eq!(vrna.energy_of_structure(&NucleotideVec::try_from_rna("AAAAAAAAAA^").unwrap(),
            &MultiPairTable::try_from("..........^").unwrap()).unwrap(), 213);
    }

    #[test]
    fn circular_pseudoknots() {
        let model = Fuzzyfold::default();
        let energy = |seq: &str, db: &str| energy(&model, seq, db);
        // An H-type in the loop through the wrap, cut anywhere.
        let seq = "GCGAUUUCUGACCGCUUUUUUGUCAG";
        let db = "[[[....(((((]]]......)))))";
        let e0 = energy(&format!("{seq}^"), &format!("{db}^")).unwrap();
        assert_eq!(energy(&format!("{}{}^", &seq[1..], &seq[..1]), "((....[[[[[))(......]]]]])^").unwrap(), e0);
        // A pseudoknot enclosed by a pair: the circle is a hairpin around it.
        let seq = "AAGGAGGACAGGGAAGUCCAACAGCAACCCAGCUGAACCAA";
        let db  = "..((.((((.[[[..))))..((((..]]].))))..))..";
        let linear = energy(seq, db).unwrap();
        let circular = energy(&format!("{seq}^"), &format!("{db}^")).unwrap();
        let bases = NucleotideVec::try_from_rna(seq).unwrap();
        let exterior = model.vrna.exterior([&bases[0..=2], &bases[38..=40]], &mut |_, _| ()).unwrap();
        // The loop through the wrap: C38 A39 A40 | A0 A1 G2.
        let hairpin = model.vrna.hairpin(&NucleotideVec::try_from_rna("CAAAAG").unwrap(), &mut |_, _| ()).unwrap();
        assert_eq!(circular, linear - exterior + hairpin);
    }
}
