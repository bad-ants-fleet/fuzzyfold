//! Disjoint sets (union-find).

/// Disjoint sets of 0..n (union-find, with path halving).
pub(crate) struct DisjointSets(Vec<usize>);

impl DisjointSets {
    pub(crate) fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    /// The representative of the set of x.
    pub(crate) fn find(&mut self, mut x: usize) -> usize {
        let parent = &mut self.0;
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }

    /// Join the sets of a and b.
    pub(crate) fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        self.0[ra] = rb;
    }

    /// The set of each element, numbered 0.. in the order of their first
    /// element; and the number of sets.
    pub(crate) fn labels(&mut self) -> (Vec<usize>, usize) {
        let mut label = vec![usize::MAX; self.0.len()];
        let mut sets = 0;
        for x in 0..label.len() {
            let r = self.find(x);
            if label[r] == usize::MAX {
                label[r] = sets;
                sets += 1;
            }
            label[x] = label[r];
        }
        (label, sets)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn disjoint_sets() {
        let mut s = DisjointSets::new(5);
        s.union(0, 1);
        s.union(3, 4);
        s.union(1, 4);
        assert_eq!(s.find(0), s.find(3));
        assert_ne!(s.find(0), s.find(2));
        // Numbered by their first element: {0, 1, 3, 4} and {2}.
        assert_eq!(s.labels(), (vec![0, 0, 1, 0, 0], 2));
    }
}
