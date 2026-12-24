//! Energy parameters for pseudoknots, see [`PKParams`].

/// Energy parameters for pseudoknots: a preliminary model, not yet
/// published, used by [`Fuzzyfold`](crate::Fuzzyfold).
///
/// All energies are in units of 10 cal/mol (100 = 1 kcal/mol), as in the
/// rest of `ff_energy`. They are given at 37 C and are not rescaled with
/// temperature.
///
/// What is strained is decided by the loop graph (a vertex per loop, an edge
/// per pair), independent of the order of the strands (see
/// [`Pseudoknots`](crate::decomposition::Pseudoknots)): a stem is strained if
/// its pairs lie on a cycle (a pseudostem). A pseudostem continues through the
/// loops that its cycle only passes (its links: stacks, bulges, interior loops,
/// and multiloops and open loops between cycles that close elsewhere). The
/// loops where cycles meet or close are the pseudoloops; the pseudostem ends
/// cut them into arcs, strained or free (see
/// [`Pseudoloop::arcs`](crate::decomposition::Pseudoloop::arcs)). A segment is
/// the part of a loop from one pair to the next, both paired bases included: a
/// segment of n bases has n - 2 unpaired bases.
///
/// The principle: along a cycle, rigid helices alternate with flexible
/// single strands and hinges, and the cycle closes only if they reach
/// across the helices. Helices that meet across at most one base can stack
/// coaxially into one straight rod; each choice of stacks fixes what the
/// strands around it span. The general model has no stacks; pseudoknots of
/// at most two pseudostems list their stacks (below).
///
/// # General model
///
/// ```text
/// E = per strained arc of u bases: arc + arc_log * ln(1 + u)
///   + per span that is too short (see below): span_too_short
///   + per rigid piece of more than RIGID_MAX_PAIRS pairs: stem_too_long
///   + helix ends: terminal penalty, and dangles (d2) only into segments
///     that are not strained
/// ```
///
/// A classic H-type has three strained arcs (L1, L2 and L3), and the arcs
/// of a pseudoknot are two per pseudostem, one of them free per open
/// pseudoloop. The bases u of an arc are its unpaired bases and
/// PAIR_REACH per pair inside it (a branch): a long arc loses more
/// entropy when it is held between the pseudostem ends.
///
/// Rigid pieces: a link keeps the helix stacked if it is a stack, a bulge of
/// one base, or an interior loop of at most two unpaired bases on each side;
/// the other links are hinges, and cut a pseudostem into rigid pieces (see
/// [`Pseudostem`](crate::decomposition::Pseudostem)). The length of a rigid
/// piece is its pairs and the shorter side of each of its rigid links (a 1 x 1
/// interior loop sits in the helix like a pair; the bases of the longer side
/// beyond it bulge out, so a bulge of one base adds none). A rigid piece
/// winds about once per RIGID_MAX_PAIRS pairs; a longer piece pays
/// `stem_too_long`.
///
/// Spans: a pseudoknot is a graph of rods and connectors. The rods are the
/// rigid pieces (and pieces stacked across junctions, below); a rod of n
/// pairs reaches n / PAIRS_PER_BASE bases along its axis (rounded up). The
/// connectors are flexible: each strained arc, of its unpaired bases and
/// PAIR_REACH per pair inside it (a branch), and each hinge, of its shorter
/// side (a side through the strand ends does not count). Their ends are the
/// nodes: the pseudostem ends, and the ends of the pieces at the hinges. Each
/// stretch of a rod between two of its nodes, of n pairs, must be spanned
/// by each connector between them and by the shortest route around it
/// (connectors at their length, other rods at their reach, through no
/// other node of the rod), each at least the shortest loop across its
/// minor groove: minor(n), from the tables below (S. Cao and S.-J. Chen
/// (2006). Predicting RNA pseudoknot folding thermodynamics. Nucleic Acids
/// Res. 34(9):2634-2652. <https://doi.org/10.1093/nar/gkl346>), n for fewer
/// than 3 pairs, and beyond RIGID_MAX_PAIRS one base more per
/// PAIRS_PER_BASE pairs. Each span that is too short pays `span_too_short`.
/// The cycles of a pseudoknot are checked one by one: this is necessary for
/// them to close, and sufficient where they share no part.
///
/// Rings: a pseudostem closed into a ring has no pseudoloop. Its hinges are its
/// strained arcs (their sides without strand ends); without a hinge it is
/// not allowed (`EnergyError::RigidRing`): both strands would be circles
/// wound around each other. Each piece is spanned by the other pieces
/// (their reach) and the hinges around the ring.
///
/// # Coaxial stacks
///
/// A pseudoknot lists its configurations: without stacks (the general
/// model), and each set of junctions. The lowest configuration counts, or
/// all are summed as an ensemble, -RT ln(sum of exp(-G/RT))
/// (`Fuzzyfold::with_assignment_sum`). Stacks are listed for pseudoknots
/// of at most two pseudostems, for now. A model can be built without stacks
/// (`Fuzzyfold::with_coaxial_stacks`): all pseudoknots then follow the
/// general model.
///
/// A junction is a segment of at most one unpaired base between two
/// pseudostem ends, or a pseudostem end and a branch; each end stacks at most
/// once. The helices it joins stack, flush (no base) or across a mismatch
/// of its base with the last base before it or the first after it, which
/// that arc then lacks. A stack replaces the dangles of the two helix ends
/// it joins; their terminal AU/GU penalties stay (as in Turner 2004). The
/// other helix ends follow the general model.
///
/// A junction joins its two ends into one node, and the pieces at it into one
/// straight rod, which must not close into a ring. An arc between the two ends
/// of a piece stacked at one of them crosses a known groove: the major one
/// (major(n)) if it arrives at the pseudostem of that piece, the minor one if
/// it leaves it. In the classic H-type, L2 is the junction: L1 crosses the
/// major groove of S2, L3 the minor groove of S1. A configuration with stacks
/// forms only if no span is too short.
///
/// That a loop is too short at all counts most: known H-types with a loop
/// one to three bases below the minimum exist, and the minima of long
/// stems are less certain.
///
/// # Parameters
///
/// `arc`, `arc_log`, `span_too_short` and `stem_too_long`, fitted on the
/// training data (ff_training): each known structure there is compared
/// with decoys of the same sequence, a known pseudoknot with nested
/// decoys, a known nested structure with pseudoknotted ones; a known
/// structure is beaten if a decoy has a lower energy. `arc` 4.90 (Round
/// 11) beats the fewest references; 4.00 fits the measured H-types (their
/// wild types within 0.3 kcal/mol, about 2.9 too unstable at 4.90).
/// `arc_log` made every fit worse and is off; `span_too_short` and
/// `stem_too_long` are 3.00, the same order as a missing stack.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PKParams {
    /// Per strained arc of a pseudoloop (per hinge of a pseudostem closed into
    /// a ring).
    pub arc: i32,
    /// Per strained arc, times ln(1 + u) of its u bases.
    pub arc_log: i32,
    /// Per span that is too short, in the configuration without stacks.
    pub span_too_short: i32,
    /// Per rigid piece of more than `RIGID_MAX_PAIRS` pairs.
    pub stem_too_long: i32,
}

/// The discontinuous backbone of a coaxial stack across a mismatch, added
/// to the terminal mismatch of the helix that the mismatch continues: Turner
/// 2004 (NNDB). Mismatches that could pair are not considered.
pub const COAXIAL_MISMATCH: i32 = -210;

/// The shortest loop across the major (deep) groove of a stem of n pairs
/// (index n), in coaxially stacked H-types: Cao & Chen 2006, Table 2 (L1).
/// Entries below 3 pairs are not used (see [`PKParams`]).
pub const MAJOR_GROOVE_MIN: [usize; 13] = [4, 4, 4, 2, 1, 1, 1, 1, 2, 2, 2, 5, 5];

/// The shortest loop across the minor (shallow) groove of a stem of n pairs
/// (index n), as `MAJOR_GROOVE_MIN`: Cao & Chen 2006, Table 2 (L2,
/// our L3).
pub const MINOR_GROOVE_MIN: [usize; 13] = [4, 4, 4, 2, 3, 4, 4, 5, 5, 6, 6, 9, 9];

impl PKParams {
    /// A span of u bases where the shortest is m (see [`PKParams`]).
    pub(crate) fn too_short(&self, u: usize, m: usize) -> i32 {
        if u < m { self.span_too_short } else { 0 }
    }

    /// A strained arc of u bases (see [`PKParams`]).
    pub(crate) fn arc(&self, u: usize) -> i32 {
        self.arc + (self.arc_log as f64 * (1.0 + u as f64).ln()).round() as i32
    }
}

/// The bases that a pair inside an arc or a side of a hinge (a branch) adds
/// to it: about the diameter of a helix. Pseudostem ends add nothing: the
/// minima across the grooves are measured between them.
pub const PAIR_REACH: usize = 3;

/// The pairs of stacked helices that one base of a linker spans along
/// them: the rise of an A-form helix per pair (about 2.8 A) against the
/// reach of a stretched nucleotide (about 6 A); an estimate, not fitted.
pub const PAIRS_PER_BASE: usize = 2;

/// The longest rigid piece of a pseudostem without `stem_too_long`: about one
/// turn of an A-form helix, the end of the tables of shortest loops.
pub const RIGID_MAX_PAIRS: usize = 12;

impl Default for PKParams {
    fn default() -> Self {
        PKParams {
            arc: 490,                  //  4.90 kcal/mol
            arc_log: 0,                //  0.00 kcal/mol
            span_too_short: 300,       //  3.00 kcal/mol
            stem_too_long: 300,        //  3.00 kcal/mol
        }
    }
}
