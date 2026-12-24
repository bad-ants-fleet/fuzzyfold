use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

use ff_structure::DotBracketVec;
use ff_structure::MultiPairTable;
use ff_energy::NucleotideVec;
use ff_energy::check_sequence;
use ff_energy::EnergyError;
use ff_energy::Base;
use ff_energy::EnergyModel;
use ff_energy::EnergyTerms;
use ff_energy::decomposition::Gap;
use ff_energy::decomposition::EvalUnit;
use ff_energy::decomposition::Loop;
use ff_energy::LoopDecomposition;
use ff_energy::parameters::RNAThermoParams;
use ff_energy::parameters::RNA_EXTENDED;
use ff_energy::parameters::RNA_TURNER_2004;
use ff_energy::parameters::DNA_MATHEWS_2004;

/// The energy model of fuzzyfold: ViennaRNA loops and pseudoknots.
#[pyclass]
pub struct Fuzzyfold {
    model: ff_energy::Fuzzyfold,
    is_rna: bool,
}

#[pymethods]
impl Fuzzyfold {

    #[new]
    #[pyo3(signature = (
        params = "rna_extended",
        celsius = 37.0,
        coaxial_stacks = true,
        assignment_sum = false,
    ))]
    fn new(params: &str, celsius: f64, coaxial_stacks: bool, assignment_sum: bool) -> PyResult<Self> {
        let (thermo, is_rna) = thermo_params(params)?;
        if celsius != 37.0 {
            Python::attach(|py| PyErr::warn(py, &py.get_type::<pyo3::exceptions::PyUserWarning>(),
                c"Pseudoknot parameters are given at 37 C and are not rescaled with temperature.", 1))?;
        }
        let model = ff_energy::Fuzzyfold::from_thermo_params(thermo, celsius).with_coaxial_stacks(coaxial_stacks)
            .with_assignment_sum(assignment_sum);
        Ok(Self { model, is_rna })
    }

    fn energy_of_structure(&self, sequence: &str, structure: &str) -> PyResult<f64> {
        let (sequence, pairings) = inputs(self.is_rna, sequence, structure)?;
        kcal(self.model.energy_of_structure(&sequence, &pairings))
    }

    /// The terms of the energy, in the order of evaluation, as
    /// `(description, energy in kcal/mol)`: each unit of evaluation (a loop,
    /// or the loops of pseudoknots), or with `parts=True` the parts of each
    /// unit; then the duplex initiation. They sum to the energy of the
    /// structure. Same content as `ff-eval -v` (`-vv` with parts).
    #[pyo3(signature = (sequence, structure, parts=false))]
    fn energy_terms(&self, sequence: &str, structure: &str, parts: bool) -> PyResult<Vec<(String, f64)>> {
        let (sequence, pairings) = inputs(self.is_rna, sequence, structure)?;
        terms_kcal(energy_terms(&self.model, &sequence, &pairings, parts))
    }
}

/// The energy model of ViennaRNA 2.6 (dangles on both sides), without
/// pseudoknots. Default parameters: Turner 2004.
#[pyclass]
pub struct ViennaRNA {
    model: ff_energy::ViennaRNA,
    is_rna: bool,
}

#[pymethods]
impl ViennaRNA {

    #[new]
    #[pyo3(signature = (
        params = "rna_turner_2004",
        celsius = 37.0,
    ))]
    fn new(params: &str, celsius: f64) -> PyResult<Self> {
        let (thermo, is_rna) = thermo_params(params)?;
        Ok(Self { model: ff_energy::ViennaRNA::from_thermo_params(thermo, celsius), is_rna })
    }

    fn energy_of_structure(&self, sequence: &str, structure: &str) -> PyResult<f64> {
        let (sequence, pairings) = inputs(self.is_rna, sequence, structure)?;
        warn_circular(&sequence)?;
        kcal(self.model.energy_of_structure(&sequence, &pairings))
    }

    /// The terms of the energy, in the order of evaluation, as
    /// `(description, energy in kcal/mol)`: each loop, or with `parts=True`
    /// the parts of each loop; then the duplex initiation. They sum to the
    /// energy of the structure.
    #[pyo3(signature = (sequence, structure, parts=false))]
    fn energy_terms(&self, sequence: &str, structure: &str, parts: bool) -> PyResult<Vec<(String, f64)>> {
        let (sequence, pairings) = inputs(self.is_rna, sequence, structure)?;
        warn_circular(&sequence)?;
        terms_kcal(energy_terms(&self.model, &sequence, &pairings, parts))
    }
}

/// The ViennaRNA model scores the open circle as 0, but charges the closure
/// of every loop of a structured circle, relative to the open chain.
fn warn_circular(sequence: &NucleotideVec) -> PyResult<()> {
    if sequence.has_circular_strand() {
        Python::attach(|py| PyErr::warn(py, &py.get_type::<pyo3::exceptions::PyUserWarning>(),
            c"ViennaRNA scores the open circle as 0, which is not the reference state of the structured circles (relative to the open chain); use Fuzzyfold.", 1))?;
    }
    Ok(())
}

/// A parameter set by name, and whether it is for RNA.
pub(crate) fn thermo_params(params: &str) -> PyResult<(&'static RNAThermoParams, bool)> {
    match params {
        "rna_turner_2004" => Ok((&RNA_TURNER_2004, true)),
        "rna_extended" => Ok((&RNA_EXTENDED, true)),
        "dna" => Ok((&DNA_MATHEWS_2004, false)),
        _ => Err(PyValueError::new_err(format!(
            "Unknown parameter set '{}'. Valid options are: 'rna_turner_2004', 'rna_extended', 'dna'.",
            params
        ))),
    }
}

/// The parsed sequence and structure, checked against each other.
fn inputs(is_rna: bool, sequence: &str, structure: &str) -> PyResult<(NucleotideVec, MultiPairTable)> {
    let sequence = match is_rna {
        true => NucleotideVec::try_from_rna(sequence),
        false => NucleotideVec::try_from_dna(sequence),
    }.map_err(|e| PyValueError::new_err(e.to_string()))?;
    let db = DotBracketVec::try_from(structure)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    check_sequence(&sequence, &db).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let pairings = MultiPairTable::try_from(&db)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((sequence, pairings))
}

fn evaluation_error(e: EnergyError) -> PyErr {
    PyValueError::new_err(format!("Energy evaluation errored: {}", e))
}

fn kcal(energy: Result<i32, EnergyError>) -> PyResult<f64> {
    energy.map(|e| e as f64 / 100.0).map_err(evaluation_error)
}

/// The terms of the energy of a structure (see `energy_terms` of the
/// models).
fn energy_terms<M: EnergyTerms>(model: &M, sequence: &[Base], structure: &MultiPairTable, parts: bool,
) -> Result<Vec<(String, i32)>, EnergyError> {
    let mut terms = Vec::new();
    for u in structure.units() {
        if parts {
            model.terms_of_unit(sequence, &u, &mut |t, e| terms.push((t.to_string(), e)))?;
        } else {
            terms.push((u.to_string(), model.energy_of_unit(sequence, &u)?));
        }
    }
    let initiations = model.energy_of_complex_initiations(structure);
    if initiations != 0 {
        terms.push((format!("Duplex initiation x {}", structure.complex_initiations()), initiations));
    }
    Ok(terms)
}

fn terms_kcal(terms: Result<Vec<(String, i32)>, EnergyError>) -> PyResult<Vec<(String, f64)>> {
    let terms = terms.map_err(evaluation_error)?;
    Ok(terms.into_iter().map(|(t, e)| (t, e as f64 / 100.0)).collect())
}

fn structure_of(structure: &str) -> PyResult<MultiPairTable> {
    MultiPairTable::try_from(structure).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// A traced loop: its pairs in loop order (each as seen from the loop:
/// the walk arrives at the first base and continues after the second),
/// "closed", "open" or "wrap", and for a pseudoloop which of its segments
/// are strained (empty for a regular loop).
type TracedLoop = (Vec<(usize, usize)>, &'static str, Vec<bool>);

fn traced(l: &Loop, strained: Vec<bool>) -> TracedLoop {
    let gap = match l.gap() {
        Gap::None => "closed",
        Gap::Open { .. } => "open",
        Gap::Wrap { .. } => "wrap",
    };
    (l.pairs().to_vec(), gap, strained)
}

/// The loop decomposition of a structure, as the energy evaluation sees it:
/// per unit of evaluation, "loop" (a regular loop, also a link of a
/// pseudostem: a loop that the cycle of a pseudostem passes) or
/// "pseudoknots" (the pseudoloops of pseudoknots that share loops), and its
/// traced loops.
/// Every traced loop is in exactly one unit; the loop graph has a vertex per
/// loop and an edge per pair, between the two loops that visit it. Indices
/// count strand ends as positions, like the structure string.
#[pyfunction]
pub fn units(structure: &str) -> PyResult<Vec<(&'static str, Vec<TracedLoop>)>> {
    let mpt = structure_of(structure)?;
    Ok(mpt.units().iter().map(|u| match u {
        EvalUnit::Loop(l) => ("loop", vec![traced(l, Vec::new())]),
        EvalUnit::Pseudoknots(p) => ("pseudoknots", p.pseudoloops.iter()
            .map(|l| traced(&l.traced, l.strained()))
            .collect()),
    }).collect())
}

/// A pseudostem: its number of pairs and its end pairs (i, j), i < j.
type Pseudostem = (usize, [(usize, usize); 2]);

/// The pseudostems of all pseudoknots of a structure: `(pairs, ends)`. A ring
/// (a stem closed through circles) has no ends: its pairs with the lowest
/// and the highest 5' base. Indices count strand ends as positions, like
/// the structure string.
#[pyfunction]
pub fn pseudostems(structure: &str) -> PyResult<Vec<Pseudostem>> {
    let mpt = structure_of(structure)?;
    Ok(mpt.units().iter().flat_map(|r| match r {
        EvalUnit::Pseudoknots(r) => r.pseudostems.iter().map(|s| (s.pairs, s.ends)).collect(),
        EvalUnit::Loop(_) => Vec::new(),
    }).collect())
}

/// A stem: its pairs, and "pseudostem" or "branch".
type Stem = (Vec<(usize, usize)>, &'static str);

/// The stems of the pseudoknots of a structure, as the energy evaluation
/// sees them: `(pairs, kind)` per stem, pairs sorted by their 5' index,
/// stems by their first pair. A stem continues through stacks, bulges and
/// interior loops (loops of two pairs, also through a wrap): a pseudostem that
/// passes a multiloop or an open loop is listed as its helices, and a helix
/// between two such loops is not listed. A "pseudostem" is strained: its pairs
/// lie on a cycle of the loop graph. A "branch" is a
/// helix that ends in a strained segment of a pseudoloop without lying on a
/// cycle (a nested helix, or a helix that crosses a pair only in this
/// drawing). Other stems are not listed. Indices count strand ends as
/// positions, like the structure string.
#[pyfunction]
pub fn stems(structure: &str) -> PyResult<Vec<Stem>> {
    let mpt = structure_of(structure)?;
    let norm = |(a, b): (usize, usize)| (a.min(b), a.max(b));
    // The pairs of each stem: a union-find over pairs, by their 5' index.
    let mut parent: Vec<usize> = (0..mpt.len()).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut kind: Vec<Option<&'static str>> = vec![None; mpt.len()];
    for r in mpt.units() {
        match &r {
            EvalUnit::Loop(l) => if let (Gap::None | Gap::Wrap { .. }, [p, q]) = (l.gap(), l.pairs()) {
                let (a, b) = (root(&mut parent, norm(*p).0), root(&mut parent, norm(*q).0));
                parent[a] = b;
            },
            EvalUnit::Pseudoknots(r) => {
                for l in &r.pseudoloops {
                    let strained = l.strained();
                    let k = strained.len();
                    for (t, (&p, pk)) in l.traced.pairs().iter().zip(&l.pseudoknot).enumerate() {
                        if pk.is_some() {
                            kind[norm(p).0] = Some("pseudostem");
                        } else if strained[t] && strained[(t + 1) % k] {
                            kind[norm(p).0] = Some("branch");
                        }
                    }
                }
            }
        }
    }
    // The pairs and the kind of each stem, at the index of its root.
    let mut pairs_of: Vec<Vec<(usize, usize)>> = vec![Vec::new(); mpt.len()];
    let mut kind_of: Vec<Option<&'static str>> = vec![None; mpt.len()];
    for (i, &k) in kind.iter().enumerate() {
        if let ff_structure::MultiStruct::Paired(j) = mpt.get(i) && i < j {
            let r = root(&mut parent, i);
            pairs_of[r].push((i, j));
            kind_of[r] = kind_of[r].or(k);
        }
    }
    let mut result: Vec<Stem> = pairs_of.into_iter().zip(kind_of)
        .filter_map(|(pairs, kind)| kind.map(|k| (pairs, k)))
        .collect();
    result.sort();
    Ok(result)
}


