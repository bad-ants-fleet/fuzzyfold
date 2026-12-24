# ff_energy

Nearest neighbor free energies of nucleic acid secondary structures for
[fuzzyfold](https://github.com/bad-ants-fleet/fuzzyfold), with the
parameter sets Turner 2004, Andronescu 2007, Mathews 2004 (DNA) and an
extended RNA set. Two models:

- `ViennaRNA`: the model of ViennaRNA 2.8 (as `RNAeval -d2`), for
  structures without pseudoknots, of one or more strands, or one circular
  strand.
- `Fuzzyfold`: the model of fuzzyfold, preliminary and under development.
  The loops of `ViennaRNA`, and in addition: pseudoknots (with parameters
  that are not yet published), circular strands together with other
  strands or with pseudoknots, and its own cost for the open circle (the
  initiation of a hairpin loop of its ring; 3/2 RT ln(n) in ViennaRNA 2.8).
  `Fuzzyfold::default()` uses the extended RNA parameters, `ViennaRNA`
  Turner 2004.

ViennaRNA: R. Lorenz, S. H. Bernhart, C. Höner zu Siederdissen, H. Tafer,
C. Flamm, P. F. Stadler and I. L. Hofacker (2011). ViennaRNA Package 2.0.
Algorithms Mol. Biol. 6:26. https://doi.org/10.1186/1748-7188-6-26

```bash
cargo add ff_energy
```

```rust
use ff_structure::MultiPairTable;
use ff_energy::{EnergyModel, Fuzzyfold, NucleotideVec, ViennaRNA};
use ff_energy::parameters::RNA_TURNER_2004;

// A hairpin of one strand. Energies are in units of 10 cal/mol.
let seq = NucleotideVec::try_from_rna("GGGGAAACCCC").unwrap();
let hairpin = MultiPairTable::try_from("((((...))))").unwrap();

// ViennaRNA 2.8, Turner 2004 at 37 C: -4.50 kcal/mol, as RNAeval -d2.
let vrna = ViennaRNA::default();
assert_eq!(vrna.energy_of_structure(&seq, &hairpin).unwrap(), -450);

// Fuzzyfold, with the same parameters: the same loop energies.
let ff = Fuzzyfold::from_thermo_params(&RNA_TURNER_2004, 37.0);
assert_eq!(ff.energy_of_structure(&seq, &hairpin).unwrap(), -450);

// An H-type pseudoknot: only Fuzzyfold evaluates it (preliminary).
let seq = NucleotideVec::try_from_rna("GCGAUUUCUGACCGCUUUUUUGUCAG").unwrap();
let pk = MultiPairTable::try_from("[[[....(((((]]]......)))))").unwrap();
assert!(vrna.energy_of_structure(&seq, &pk).is_err());
assert_eq!(ff.energy_of_structure(&seq, &pk).unwrap(), -320);
```

See the [documentation](https://docs.rs/ff_energy) and the
[workspace](https://github.com/bad-ants-fleet/fuzzyfold) for the other
crates, the command line tools and the citation.
