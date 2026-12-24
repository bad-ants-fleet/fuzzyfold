//! A fixed workload for instruction counts: seeded simulations on the
//! benchmark structures, without shift moves (no-shifts: 100 nt, to time
//! 10, mostly building move sets; steps: 500 nt, 3000 steps each) or with
//! three- and four-way shifts (shifts: 500 nt, 3000 steps each). Prints a
//! sum of the energies and steps (identical results are part of every
//! comparison).
//!
//! cargo build --release -p ff_kinetics --example kinetics_workload
//! valgrind --tool=callgrind target/release/examples/kinetics_workload shifts

use std::sync::Arc;
use rand::SeedableRng;
use rand::rngs::StdRng;
use ff_structure::MultiPairTable;
use ff_energy::{EnergyModel, Fuzzyfold, NucleotideVec};
use ff_kinetics::{Arrhenius, LoopNeighbors, MoveSet, SSA};

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../benchmarks/data");

fn run(shifts: bool, len: usize, count: usize, t_max: f64, steps: i64) -> i64 {
    let model = Arc::new(Fuzzyfold::default());
    let k = if shifts { 1.0 } else { 0.0 };
    let rates = Arrhenius::new(model.temperature(), 1.0).with_three_way(k).with_four_way(k);
    let mut rng = StdRng::seed_from_u64(42);
    let path = format!("{DATA}/random_structures_len_{len:04}.na");
    let input = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{path}: {e} (needs a full clone of the repository)"));
    let lines: Vec<&str> = input.lines().collect();
    let mut sum = 0;
    for c in lines.chunks(3).take(count) {
        let seq = NucleotideVec::try_from(c[1]).unwrap();
        let start = MultiPairTable::try_from(c[2]).unwrap();
        let moves = LoopNeighbors::try_from((seq, &start, model.clone(), rates.move_types())).unwrap();
        let mut ssa = SSA::from((moves, rates));
        let mut n = 0i64;
        ssa.simulate(&mut rng, t_max, |_, _, _, w| { n += 1; sum += w.current_energy() as i64; n < steps });
        sum += n;
    }
    sum
}

fn main() {
    let what = std::env::args().nth(1).expect("Usage: kinetics_workload <no-shifts|steps|shifts>");
    let sum = match what.as_str() {
        "no-shifts" => run(false, 100, 100, 10.0, i64::MAX),
        "steps" => run(false, 500, 20, 1e6, 3000),
        "shifts" => run(true, 500, 20, 1e6, 3000),
        _ => panic!("Usage: kinetics_workload <no-shifts|steps|shifts>"),
    };
    println!("{what} {sum}");
}
