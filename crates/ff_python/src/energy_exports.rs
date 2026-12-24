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

/// The energy model of ViennaRNA 2.8 (dangles on both sides), without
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
        kcal(self.model.energy_of_structure(&sequence, &pairings))
    }

    /// The terms of the energy, in the order of evaluation, as
    /// `(description, energy in kcal/mol)`: each loop, or with `parts=True`
    /// the parts of each loop; then the duplex initiation. They sum to the
    /// energy of the structure.
    #[pyo3(signature = (sequence, structure, parts=false))]
    fn energy_terms(&self, sequence: &str, structure: &str, parts: bool) -> PyResult<Vec<(String, f64)>> {
        let (sequence, pairings) = inputs(self.is_rna, sequence, structure)?;
        terms_kcal(energy_terms(&self.model, &sequence, &pairings, parts))
    }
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

/// A traced loop: its pairs in loop order (each as seen from the loop: the
/// walk arrives at the first base and continues after the second), "closed",
/// "open" or "wrap", and for a pseudoloop its strained arcs.
type TracedLoop = (Vec<(usize, usize)>, &'static str, Vec<Arc>);

/// A strained arc of a pseudoloop: the pseudoknot that strains it (numbered
/// within its unit), and the indices of its first and last pair in the loop.
/// It holds the segments after the first pair up to the last pair, and the
/// branches between them.
type Arc = (usize, usize, usize);

/// A pseudostem: its pairs (i, j), i < j, from one end to the other, its
/// pseudoknot (numbered within its unit), its rigid pieces (in pairs) and
/// its hinges (per side: unpaired bases and pairs passed, or None).
type Pseudostem = (Vec<(usize, usize)>, usize, Vec<usize>, Vec<[Option<(usize, usize)>; 2]>);

/// A unit of evaluation (see `units`).
type Unit = (&'static str, Vec<TracedLoop>, Vec<Pseudostem>);

fn traced(l: &Loop, arcs: Vec<Arc>) -> TracedLoop {
    let gap = match l.gap() {
        Gap::None => "closed",
        Gap::Open { .. } => "open",
        Gap::Wrap { .. } => "wrap",
    };
    (l.pairs().to_vec(), gap, arcs)
}

/// The loop decomposition of a structure, as the energy evaluation sees it:
/// per unit of evaluation, `(kind, loops, pseudostems)`. A unit is a
/// "loop" (a regular loop, also a link of a pseudostem: a loop that the
/// cycle of a pseudostem passes) or "pseudoknots" (its pseudoloops and its
/// pseudostems). Every traced loop is in exactly one unit; the loop graph
/// has a vertex per loop and an edge per pair, between the two loops that
/// visit it. Indices count strand ends as positions, like the structure
/// string.
#[pyfunction]
pub fn units(structure: &str) -> PyResult<Vec<Unit>> {
    let mpt = structure_of(structure)?;
    Ok(mpt.units().iter().map(|u| match u {
        EvalUnit::Loop(l) => ("loop", vec![traced(l, Vec::new())], Vec::new()),
        EvalUnit::Pseudoknots(p) => {
            let loops = p.pseudoloops.iter().map(|l| {
                let arcs = (0..p.count()).flat_map(|k| l.arcs(k).into_iter().map(move |(a, b)| (k, a, b)));
                traced(&l.traced, arcs.collect())
            }).collect();
            let stems = p.pseudostems.iter()
                .map(|s| (s.pairs.clone(), p.pseudoknot_of(s), s.pieces.clone(), s.hinges.clone()))
                .collect();
            ("pseudoknots", loops, stems)
        }
    }).collect())
}


