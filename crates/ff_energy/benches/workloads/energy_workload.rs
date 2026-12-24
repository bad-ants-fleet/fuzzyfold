//! A fixed workload for instruction counts: evaluate a benchmark set of
//! length 1000 in one variant, 20 times, and print the sum of the energies
//! (identical results are part of every comparison).
//!
//! cargo build --release -p ff_energy --example energy_workload
//! valgrind --tool=callgrind target/release/examples/energy_workload structures one
//!
//! Sets: structures, pseudoknots. Variants: one, four, circ, four_circ (four
//! strands, the third circular).

use ff_structure::MultiPairTable;
use ff_energy::{EnergyModel, Fuzzyfold, NucleotideVec};

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../benchmarks/data");

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let [_, set, variant] = &args[..] else {
        panic!("Usage: energy_workload <structures|pseudoknots> <one|four|circ|four_circ>");
    };
    let suffix = if variant == "one" { String::new() } else { format!("_{variant}") };
    let path = format!("{DATA}/random_{set}_len_1000{suffix}.na");
    let input = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{path}: {e} (needs a full clone of the repository)"));
    let lines: Vec<&str> = input.lines().collect();
    let inputs: Vec<(NucleotideVec, MultiPairTable)> = lines.chunks(3).map(|c| {
        (NucleotideVec::try_from(c[1]).unwrap(), MultiPairTable::try_from(c[2]).unwrap())
    }).collect();
    let model = Fuzzyfold::default();
    let mut sum: i64 = 0;
    for _ in 0..20 {
        for (seq, mpt) in &inputs {
            sum += model.energy_of_structure(seq, mpt).unwrap() as i64;
        }
    }
    println!("{set} {variant} {sum}");
}
