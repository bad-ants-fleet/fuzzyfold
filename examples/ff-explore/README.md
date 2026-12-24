# Enumerate the structures around a starting structure

Note: To reproduce the analysis below exactly, also provide the following energy
model specifications to commandline calls: `--model viennarna`.

## Example

The file `dld1_lm3.na` provides a sequence and a starting structure in the following format:

```fasta
>lm3 (dld1)
UCAGUCUUCGCUGCGCUGUAUCGAUUCGGUUUCAGUUUUUAUUGC
.((((....)))).((((........))))...............
```

Use this file as input to enumerate the neighborhood using base-pair moves. The following
command returns all reachable structures with energy smaller or equal E(s) + 2.80 kcal/mol:

```bash
cat dld1_lm3.na | ff-explore --delta 2.8 --sorted
```


```
>lm3 (dld1) (delta = 2.80)
UCAGUCUUCGCUGCGCUGUAUCGAUUCGGUUUCAGUUUUUAUUGC
.((((....)))).((((........))))............... -3.90
.(((......))).((((........))))............... -2.60
.((((....))))..(((........)))................ -2.40
.((((....)))).((((.(.....)))))............... -1.90
..(((....)))..((((........))))............... -1.60
.(((......)))..(((........)))................ -1.10
.((((....)))).((((.(....).))))............... -1.10
.(((.(...)))).((((........))))............... -1.10
```


---

Be careful, the energy delta is relative to the starting structure. If it is
too high, then many more low-energy structures will be enumerated. Use `--help`
to familiarize yourself with the other parameters, such as maximum base-pair
distances.

```bash
ff-explore --help
```


