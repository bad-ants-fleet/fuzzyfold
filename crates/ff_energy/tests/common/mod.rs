//! Helpers shared by the tests (each uses only part of them).
#![allow(dead_code)]

use std::path::Path;

/// The contents of a file of `benchmarks/data`, or None outside a full clone
/// of the repository (the published package has no `benchmarks/`): the tests
/// that need it then pass without checking anything. Within the repository,
/// a missing file panics.
pub fn data(name: &str) -> Option<String> {
    let benchmarks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks");
    if !benchmarks.is_dir() {
        eprintln!("Skipped: {name} is in benchmarks/data of a full clone of the repository.");
        return None;
    }
    let path = benchmarks.join("data").join(name);
    Some(std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())))
}

/// A tiny deterministic generator, to keep the tests free of dependencies.
pub struct Lcg(pub u64);
impl Lcg {
    pub fn below(&mut self, m: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) as usize) % m
    }
}

/// All orders of n items.
pub fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 1 { return vec![vec![0]]; }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for k in 0..n {
            let mut q = p.clone();
            q.insert(k, n - 1);
            out.push(q);
        }
    }
    out
}
