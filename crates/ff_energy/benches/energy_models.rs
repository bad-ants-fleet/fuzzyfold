use std::fs::File;
use std::io::BufRead;
use std::io::BufReader;
use std::hint::black_box;
use criterion::BatchSize;
use criterion::Criterion;
use criterion::criterion_main;
use criterion::criterion_group;

use ff_structure::MultiPairTable;
use ff_energy::EnergyModel;
use ff_energy::Fuzzyfold;
use ff_energy::NucleotideVec;

const LENGTHS: [usize; 4] = [50, 100, 500, 1000];

/// The benchmark name of a sequence length, e.g. "len_0100".
fn name(len: usize) -> String {
    format!("len_{len:04}")
}

/// The variants of the benchmark sets: one strand, four strands, circular,
/// and four strands with the third circular.
const VARIANTS: [&str; 4] = ["one", "four", "circ", "four_circ"];

/// The records of random_{set}_len_{len}[_{variant}].na in benchmarks/data.
fn load_inputs(set: &str, len: usize, variant: &str) -> Vec<(NucleotideVec, MultiPairTable)> {
    let suffix = if variant == "one" { String::new() } else { format!("_{variant}") };
    let path = format!("{}/../../benchmarks/data/random_{set}_{}{suffix}.na",
        env!("CARGO_MANIFEST_DIR"), name(len));
    let file = File::open(&path)
        .unwrap_or_else(|e| panic!("{path}: {e} (needs a full clone of the repository)"));
    let lines: Vec<String> = BufReader::new(file).lines().map(|l| l.unwrap()).collect();
    lines.chunks(3).map(|c| {
        assert!(c[0].starts_with('>'), "Malformed benchmarking input.");
        (NucleotideVec::try_from(c[1].as_str()).unwrap(), MultiPairTable::try_from(c[2].as_str()).unwrap())
    }).collect()
}

fn bench_model_init(c: &mut Criterion) {
    c.bench_function("Fuzzyfold::default()", |b| {
        b.iter(|| {
            let model = Fuzzyfold::default();
            black_box(model);
        })
    });
}

/// The evaluation of a set in each of its variants: the nested structures
/// in one and four strands, the pseudoknotted ones in all variants.
fn bench_set(c: &mut Criterion, set: &str, variants: &[&str]) {
    let emodel = Fuzzyfold::default();
    let mut group = c.benchmark_group(format!("Evaluation of {set}"));
    for len in LENGTHS {
        for &name in variants {
            let inputs = load_inputs(set, len, name);
            group.bench_function(format!("{name}_{}", self::name(len)), |b| {
                b.iter_batched(
                    || &inputs,
                    |inputs| {
                        let mut sum = 0i32;
                        for (seq, pt) in inputs {
                            sum += emodel.energy_of_structure(black_box(seq), black_box(pt)).unwrap();
                        }
                        black_box(sum);
                    },
                    BatchSize::LargeInput,
                )
            });
        }
    }
    group.finish();
}

fn bench_structures(c: &mut Criterion) {
    bench_set(c, "structures", &VARIANTS[..2]);
}

fn bench_pseudoknots(c: &mut Criterion) {
    bench_set(c, "pseudoknots", &VARIANTS);
}

criterion_group!(
    benches,
    bench_model_init,
    bench_structures,
    bench_pseudoknots,
);
criterion_main!(benches);
