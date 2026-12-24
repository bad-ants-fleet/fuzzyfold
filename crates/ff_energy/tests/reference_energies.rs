//! The ViennaRNA model against ViennaRNA itself: the energies of the nested
//! benchmark sets (lengths 50, 100, 500 and 1000) with the parameter sets
//! Turner 2004, Andronescu 2007 and Mathews 2004 (DNA), at 37 C, as recorded
//! by `benchmarks/reference_energies_viennarna.py`
//! (`benchmarks/data/*_viennarna.txt`). Outside a full clone of the
//! repository, the tests pass without checking anything.

use ff_structure::MultiPairTable;
use ff_energy::{EnergyModel, EnergyTerms, LoopDecomposition, NucleotideVec, ViennaRNA};
use ff_energy::parameters::{DNA_MATHEWS_2004, RNA_ANDRONESCU_2007, RNA_TURNER_2004};

mod common;
use common::data;

const LENGTHS: [&str; 4] = ["0050", "0100", "0500", "1000"];

/// The sequence, structure and recorded energies of each record of the
/// nested sets, None outside a full clone of the repository.
fn records() -> Option<Vec<(String, String, Vec<i32>)>> {
    let mut out = Vec::new();
    for len in LENGTHS {
        let set = data(&format!("random_structures_len_{len}.na"))?;
        let energies = data(&format!("random_structures_len_{len}_viennarna.txt"))?;
        let lines: Vec<&str> = set.lines().collect();
        let energies: Vec<&str> = energies.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 3 * energies.len());
        for (record, line) in lines.chunks(3).zip(energies) {
            let expected = line.split_whitespace().map(|e| e.parse().unwrap()).collect();
            out.push((record[1].to_string(), record[2].to_string(), expected));
        }
    }
    Some(out)
}

#[test]
fn energies_as_viennarna() {
    let turner = ViennaRNA::from_thermo_params(&RNA_TURNER_2004, 37.0);
    let andronescu = ViennaRNA::from_andronescu_params(&RNA_ANDRONESCU_2007);
    let mathews = ViennaRNA::from_thermo_params(&DNA_MATHEWS_2004, 37.0);
    let Some(records) = records() else { return };
    assert_eq!(records.len(), 400);
    for (seq, db, expected) in records {
        let mpt = MultiPairTable::try_from(db.as_str()).unwrap();
        let rna = NucleotideVec::try_from_rna(&seq).unwrap();
        let dna = NucleotideVec::try_from_dna(&seq.replace('U', "T")).unwrap();
        let found = [
            turner.energy_of_structure(&rna, &mpt).unwrap(),
            andronescu.energy_of_structure(&rna, &mpt).unwrap(),
            mathews.energy_of_structure(&dna, &mpt).unwrap(),
        ];
        assert_eq!(found[..], expected[..], "turner2004 andronescu2007 mathews2004\n{seq}\n{db}");
    }
}

/// The parts of every loop (`EnergyTerms`) sum to its energy
/// (`EnergyModel`), with each parameter set.
#[test]
fn parts_sum_to_loops() {
    let turner = ViennaRNA::from_thermo_params(&RNA_TURNER_2004, 37.0);
    let andronescu = ViennaRNA::from_andronescu_params(&RNA_ANDRONESCU_2007);
    let mathews = ViennaRNA::from_thermo_params(&DNA_MATHEWS_2004, 37.0);
    let Some(records) = records() else { return };
    for (seq, db, _) in records {
        let mpt = MultiPairTable::try_from(db.as_str()).unwrap();
        let rna = NucleotideVec::try_from_rna(&seq).unwrap();
        let dna = NucleotideVec::try_from_dna(&seq.replace('U', "T")).unwrap();
        for (model, s) in [(&turner, &rna), (&andronescu, &rna), (&mathews, &dna)] {
            for u in mpt.units() {
                let mut sum = 0;
                let e = model.terms_of_unit(s, &u, &mut |_, e| sum += e).unwrap();
                assert_eq!((sum, e), (e, model.energy_of_unit(s, &u).unwrap()), "{u}\n{seq}\n{db}");
            }
        }
    }
}
