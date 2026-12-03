//! The total rates of the groups of moves of the current structure, for
//! drawing the group of the next move in logarithmic time.
//!
//! The groups are the nodes of a complete binary tree, stored as an array
//! (1-based: group g is node g + 1, and the children of node i are 2i and
//! 2i + 1). Each node holds the rate of its group and the sum of the rates
//! in its subtree. Drawing a group walks from the root down; changing the
//! rate of a group updates the sums on its path to the root. Both take
//! O(log n) steps for n groups.
//!
//! The sums are computed again from the children at every update, never
//! by adding and subtracting differences, so rounding errors do not
//! accumulate over a simulation.

#[derive(Clone, Copy, Debug, Default)]
struct Node {
    rate: f64,
    /// The rate of this node and of all nodes below it.
    rate_sum: f64,
}

/// The rates of the groups, and the sum of the rates of each subtree.
pub struct RateTree {
    /// The nodes, from index 1; index 0 is unused.
    nodes: Vec<Node>,
}

impl Default for RateTree {
    fn default() -> Self {
        Self { nodes: vec![Node::default()] }
    }
}

impl RateTree {
    /// The sum of all rates (the flux), 0 without moves.
    pub fn total_rate(&self) -> f64 {
        self.nodes.get(1).map_or(0.0, |n| n.rate_sum)
    }

    /// The rate of a group (0 for a group that was never set).
    #[cfg(test)]
    pub fn rate(&self, g: usize) -> f64 {
        self.nodes.get(g + 1).map_or(0.0, |n| n.rate)
    }

    /// Set the rate of a group; groups up to it that were never set have
    /// rate 0.
    pub fn set_rate(&mut self, g: usize, rate: f64) {
        debug_assert!(rate >= 0.0);
        let i = g + 1;
        if i >= self.nodes.len() {
            self.nodes.resize(i + 1, Node::default());
        }
        self.nodes[i].rate = rate;
        self.update_sums(i);
    }

    /// The group at a threshold in [0, total_rate), and the rest of the
    /// threshold within that group: the rates are laid out in the order
    /// node, left subtree, right subtree.
    pub fn select_by_threshold(&self, mut threshold: f64) -> Option<(usize, f64)> {
        let mut i = 1;
        while i < self.nodes.len() {
            let node = &self.nodes[i];
            if threshold < node.rate {
                return Some((i - 1, threshold));
            }
            threshold -= node.rate;
            let left = 2 * i;
            if left >= self.nodes.len() {
                break;
            }
            if threshold < self.nodes[left].rate_sum {
                i = left;
            } else {
                threshold -= self.nodes[left].rate_sum;
                i = left + 1;
            }
        }
        // Only reached if rounding makes the threshold exceed the sums.
        log::warn!("RateTree: threshold beyond the total rate (rounding)");
        let last = self.nodes.iter().rposition(|n| n.rate > 0.0).filter(|&i| i > 0)?;
        Some((last - 1, self.nodes[last].rate))
    }

    /// The rate of node i plus the sums of its children.
    fn subtree_sum(&self, i: usize) -> f64 {
        let mut sum = self.nodes[i].rate;
        if let Some(left) = self.nodes.get(2 * i) {
            sum += left.rate_sum;
            if let Some(right) = self.nodes.get(2 * i + 1) {
                sum += right.rate_sum;
            }
        }
        sum
    }

    /// Compute the sums again from node i up to the root. Stops early at a
    /// node whose sum did not change: the sums above it are computed from
    /// the same values.
    fn update_sums(&mut self, mut i: usize) {
        while i >= 1 {
            let sum = self.subtree_sum(i);
            if self.nodes[i].rate_sum == sum {
                break;
            }
            self.nodes[i].rate_sum = sum;
            i /= 2;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngExt, SeedableRng};
    use rand::rngs::StdRng;

    /// Every sum is that of its subtree, and the group at the middle of
    /// each interval (node, left, right) is the one of that interval.
    fn check(tree: &RateTree, model: &[f64]) {
        for (g, &rate) in model.iter().enumerate() {
            assert_eq!(tree.rate(g), rate);
        }
        for i in 1..tree.nodes.len() {
            assert_eq!(tree.nodes[i].rate_sum, tree.subtree_sum(i));
        }
        fn preorder(tree: &RateTree, i: usize, start: &mut f64) {
            if i >= tree.nodes.len() {
                return;
            }
            let rate = tree.nodes[i].rate;
            if rate > 0.0 {
                let (g, rest) = tree.select_by_threshold(*start + rate / 2.0).unwrap();
                assert_eq!(g, i - 1);
                assert!((rest - rate / 2.0).abs() <= 1e-9 * rate);
            }
            *start += rate;
            preorder(tree, 2 * i, start);
            preorder(tree, 2 * i + 1, start);
        }
        let mut start = 0.0;
        preorder(tree, 1, &mut start);
    }

    #[test]
    fn random_rates() {
        let mut rng = StdRng::seed_from_u64(1);
        let mut model = vec![0.0; 40];
        let mut tree = RateTree::default();
        for _ in 0..2000 {
            let g = rng.random_range(0..40);
            // Also groups without moves.
            let rate = if rng.random_range(0..4) == 0 { 0.0 } else { rng.random_range(1e-3..10.0) };
            model[g] = rate;
            tree.set_rate(g, rate);
            check(&tree, &model);
            let total: f64 = model.iter().sum();
            assert!((tree.total_rate() - total).abs() <= 1e-9 * total.max(1.0));
        }
    }
}
