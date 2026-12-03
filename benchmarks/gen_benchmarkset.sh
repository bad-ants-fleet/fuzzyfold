#!/usr/bin/env bash
# The nested benchmark sets for the given lengths: random sequences
# (ff-randseq) and one structure of each, sampled from its Boltzmann
# ensemble (RNAsubopt -p 1), as benchmark_random_structures_len<L>.vrna in
# crates/ff_energy/benches/data. Existing sets are kept (the tests compare
# with the energies of lengths 50 and 100); -f writes them again.
#
#     benchmarks/gen_benchmarkset.sh [-f] [-n count] length...
#
# Needs ff-randseq and RNAsubopt (ViennaRNA) in the PATH. Afterwards,
# benchmarks/pseudoknot_benchmark_set.py makes the pseudoknotted sets of
# the same lengths.
set -euo pipefail

DATA="$(cd "$(dirname "$0")/.." && pwd)/crates/ff_energy/benches/data"
N=100
FORCE=0
while getopts "fn:" opt; do
    case $opt in
        f) FORCE=1 ;;
        n) N=$OPTARG ;;
        *) echo "Usage: $0 [-f] [-n count] length..." >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))
if [[ $# -eq 0 ]]; then
    echo "Usage: $0 [-f] [-n count] length..." >&2
    exit 1
fi

for L in "$@"; do
    out="$DATA/benchmark_random_structures_len${L}.vrna"
    if [[ -e $out && $FORCE -eq 0 ]]; then
        echo "Kept $out (exists; -f to write it again)"
        continue
    fi
    tmp="$out.part"
    : > "$tmp"
    for i in $(seq 1 "$N"); do
        echo ">random_str_$i" >> "$tmp"
        ff-randseq --length "$L" --num 1 | RNAsubopt -p 1 >> "$tmp"
    done
    mv "$tmp" "$out"
    echo "Wrote $N structures of length $L to $out"
done
