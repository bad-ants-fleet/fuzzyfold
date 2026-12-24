//! Inputs shared by the benchmarks.

use std::io::BufRead;
use ff_structure::MultiPairTable;
use ff_energy::NucleotideVec;

/// The path of a file in benchmarks/data (of a full clone of the repository).
pub fn data(file: &str) -> String {
    format!("{}/../../benchmarks/data/{}", env!("CARGO_MANIFEST_DIR"), file)
}

/// The sequences and structures of random_structures_len_{len:04}.na.
pub fn load_inputs(len: usize) -> Vec<(NucleotideVec, MultiPairTable)> {
    let path = data(&format!("random_structures_len_{len:04}.na"));
    let file = std::fs::File::open(&path)
        .unwrap_or_else(|e| panic!("{path}: {e} (needs a full clone of the repository)"));
    let lines: Vec<String> = std::io::BufReader::new(file).lines()
        .map(|l| l.unwrap())
        .collect();
    lines.chunks(3).map(|c| {
        assert!(c[0].starts_with('>'), "Malformed benchmarking input.");
        (NucleotideVec::try_from(c[1].as_str()).unwrap(),
         MultiPairTable::try_from(c[2].as_str()).unwrap())
    }).collect()
}
