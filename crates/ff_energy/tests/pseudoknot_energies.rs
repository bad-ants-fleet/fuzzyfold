//! Regression test: the energies of the pseudoknotted benchmark sets
//! (lengths 50, 100, 500 and 1000) at the default parameters, as one strand,
//! four strands, circular, and four strands with the third circular, as
//! recorded by `benchmarks/reference_energies_fuzzyfold.py`
//! (`benchmarks/data/*_fuzzyfold.txt`). Outside a full clone of the
//! repository, the tests pass without checking anything.
//! The energies of circular strands with pseudoknots must not depend on
//! where the circle is cut (lengths 50 and 100).

use ff_structure::{MultiPairTable, MultiStruct};
use ff_energy::{EnergyModel, EnergyTerms, Fuzzyfold, LoopDecomposition, NucleotideVec};

mod common;
use common::data;

const LENGTHS: [&str; 4] = ["0050", "0100", "0500", "1000"];

/// The variants of the sets: one strand, four strands, circular, four
/// strands with the third circular.
const VARIANTS: [&str; 4] = ["", "_four", "_circ", "_four_circ"];

/// A record: its sequence and structure in each variant, and the recorded
/// energies.
type Record = ([(String, String); 4], Vec<i32>);

/// The records of the pseudoknotted sets of the given lengths, None outside
/// a full clone of the repository.
fn records(lengths: &[&str]) -> Option<Vec<Record>> {
    let mut out = Vec::new();
    for len in lengths {
        let mut variants = Vec::new();
        for v in VARIANTS {
            variants.push(data(&format!("random_pseudoknots_len_{len}{v}.na"))?);
        }
        let energies = data(&format!("random_pseudoknots_len_{len}_fuzzyfold.txt"))?;
        let variants: Vec<Vec<&str>> = variants.iter().map(|v| v.lines().collect()).collect();
        let energies: Vec<&str> = energies.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(variants.iter().all(|v| v.len() == 3 * energies.len()));
        for (k, line) in energies.into_iter().enumerate() {
            let structures = std::array::from_fn(|v| {
                (variants[v][3 * k + 1].to_string(), variants[v][3 * k + 2].to_string())
            });
            let expected = line.split_whitespace().map(|e| e.parse().unwrap()).collect();
            out.push((structures, expected));
        }
    }
    Some(out)
}

#[test]
fn pseudoknot_energies_as_recorded() {
    let model = Fuzzyfold::default();
    let Some(records) = records(&LENGTHS) else { return };
    assert_eq!(records.len(), 400);
    for (structures, expected) in records {
        let found: Vec<i32> = structures.iter().map(|(s, d)| {
            model.energy_of_structure(&NucleotideVec::try_from(s.as_str()).unwrap(),
                &MultiPairTable::try_from(d.as_str()).unwrap()).unwrap()
        }).collect();
        let (seq, db) = &structures[0];
        assert_eq!(found, expected, "one four circ four_circ\n{seq}\n{db}");
    }
}

/// The parts of every unit (`EnergyTerms`) sum to its energy (`EnergyModel`),
/// in every variant.
#[test]
fn parts_sum_to_units() {
    let model = Fuzzyfold::default();
    let Some(records) = records(&LENGTHS) else { return };
    for (structures, _) in records {
        for (s, d) in structures {
            let (s, mpt) = (NucleotideVec::try_from(s.as_str()).unwrap(),
                MultiPairTable::try_from(d.as_str()).unwrap());
            for u in mpt.units() {
                let mut sum = 0;
                let e = model.terms_of_unit(&s, &u, &mut |_, e| sum += e).unwrap();
                assert_eq!((sum, e), (e, model.energy_of_unit(&s, &u).unwrap()), "{u}\n{d}");
            }
        }
    }
}

/// The circle cut r bases later: sequence and pair table.
fn rotated(seq: &str, mpt: &MultiPairTable, r: usize) -> (String, MultiPairTable) {
    let m = mpt.len() - 1;
    let bases: Vec<char> = seq.chars().take(m).collect();
    let rseq: String = (0..m).map(|k| bases[(k + r) % m]).chain(['^']).collect();
    let mut rmpt = MultiPairTable::try_from(format!("{}^", ".".repeat(m)).as_str()).unwrap();
    for k in 0..m {
        if let MultiStruct::Paired(p) = mpt.get(k) {
            rmpt.set((k + m - r) % m, MultiStruct::Paired((p + m - r) % m));
        }
    }
    (rseq, rmpt)
}

#[test]
fn circular_pseudoknots_under_rotation() {
    let model = Fuzzyfold::default();
    let energy = |seq: &str, mpt: &MultiPairTable| model.energy_of_structure(
        &NucleotideVec::try_from(seq).unwrap(), mpt).map_err(|e| format!("{e:?}"));
    // Every cut of every circle: only the short sets (50 and 100).
    let Some(records) = records(&LENGTHS[..2]) else { return };
    for (structures, _) in records {
        let (seq, db) = &structures[2];
        let mpt = MultiPairTable::try_from(db.as_str()).unwrap();
        let e0 = energy(seq, &mpt);
        assert!(e0.is_ok(), "{seq}\n{db}");
        for r in 1..mpt.len() - 1 {
            let (rseq, rmpt) = rotated(seq, &mpt, r);
            assert_eq!(energy(&rseq, &rmpt), e0, "{seq}\n{db} rotated by {r}");
        }
    }
}
