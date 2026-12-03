# ff_structure

Nucleic acid secondary structures for [fuzzyfold](https://github.com/bad-ants-fleet/fuzzyfold):
 - linear and circular dot-bracket strings with pseudoknots and several strands (`DotBracketVec`), 
 - and the corresponding pair table format (`MultiPairTable`).
Experimental support for closed regions and pseudoknot density of a structure (module `closed_regions`).

Note: looking forward, fuzzyfold's algorithms shall not only work for
single-stranded RNA folding, but also multistranded systems including circular
molecules and pseudoknots. Thus, the simpler single-stranded representations
used until version v0.5 were removed in v0.6. We suggest using the more general
DotBracketVec and MultiPairTable from v0.6 with safeguards for unsupported features 
when developing new algorithms for fuzzyfold.

Note: There is currently no algorithm in fuzzyfold depending on ClosedRegions, so the
feature may be dropped in future versions. Please discuss with the developers if you
are using this feature and want to depend on it in future releases. 

```bash
cargo add ff_structure
```

```rust
use ff_structure::{DotBracketVec, MultiPairTable, MultiStruct};
use ff_structure::closed_regions::ClosedRegions;

// Two strands (+), with a pseudoknot ([]).
let db = DotBracketVec::try_from("((.[[+))..]]").unwrap();
let pairs = MultiPairTable::try_from(&db).unwrap();
assert_eq!(pairs.get(0), MultiStruct::Paired(7));
assert_eq!(pairs.get(5), MultiStruct::StrandBreak);
assert!(!pairs.is_nested());
assert_eq!(ClosedRegions::from(&pairs).density(), 2);
```

Indices are positions in the structure string: a strand break (`+`) or
strand wrap (`^`, after a circular strand) takes one position. See the
[documentation](https://docs.rs/ff_structure) and the
[workspace](https://github.com/bad-ants-fleet/fuzzyfold) for the other
crates, the command line tools and the citation.
