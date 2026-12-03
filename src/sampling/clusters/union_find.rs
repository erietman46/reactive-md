//! The disjoint sets of the molecules joined by bonds (union-find with
//! union by size and full path compression): the clusters of one
//! configuration in nearly linear time, its buffers kept from sample to
//! sample.

/// Disjoint sets of the indices `0..n`.
#[derive(Debug, Clone, Default)]
pub struct UnionFind {
    /// The parent of every index; a root is its own parent.
    parent: Vec<u32>,
    /// The size of the set of every root (stale for the other indices).
    size: Vec<u32>,
}

impl UnionFind {
    /// Make every index of `0..n` a set of its own, reusing the buffers.
    pub fn reset(&mut self, n: usize) {
        self.parent.clear();
        self.parent.extend(0..n as u32);
        self.size.clear();
        self.size.resize(n, 1);
    }

    /// The root of the set of `i`. Every index on the way is pointed at
    /// the root, so later finds take one step.
    pub fn find(&mut self, i: usize) -> usize {
        let mut root = i;
        while self.parent[root] as usize != root {
            root = self.parent[root] as usize;
        }
        let mut node = i;
        while node != root {
            let next = self.parent[node] as usize;
            self.parent[node] = root as u32;
            node = next;
        }
        root
    }

    /// Join the sets of `a` and `b`: the smaller one hangs below the
    /// root of the larger, which keeps the trees shallow.
    pub fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        let (large, small) = if self.size[ra] >= self.size[rb] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.parent[small] = large as u32;
        self.size[large] += self.size[small];
    }

    /// The size of the set of `i`.
    pub fn size_of(&mut self, i: usize) -> usize {
        let root = self.find(i);
        self.size[root] as usize
    }

    /// The size of every set, once per set.
    pub fn set_sizes(&self) -> impl Iterator<Item = usize> + '_ {
        self.parent
            .iter()
            .zip(&self.size)
            .enumerate()
            .filter(|&(i, (&parent, _))| parent as usize == i)
            .map(|(_, (_, &size))| size as usize)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The sets of `0..n` joined by `pairs`, their sizes sorted.
    fn sorted_sizes(n: usize, pairs: &[(usize, usize)]) -> Vec<usize> {
        let mut sets = UnionFind::default();
        sets.reset(n);
        for &(a, b) in pairs {
            sets.union(a, b);
        }
        let mut sizes: Vec<usize> = sets.set_sizes().collect();
        sizes.sort_unstable();
        sizes
    }

    #[test]
    fn unions_merge_sets_and_add_their_sizes() {
        assert_eq!(sorted_sizes(4, &[]), [1, 1, 1, 1]);
        // A repeated and a closing union change nothing.
        assert_eq!(
            sorted_sizes(6, &[(0, 1), (1, 0), (2, 3), (3, 4), (4, 2)]),
            [1, 2, 3]
        );
        assert_eq!(sorted_sizes(5, &[(0, 1), (2, 3), (1, 3), (4, 0)]), [5]);
    }

    #[test]
    fn every_member_has_the_size_of_its_set() {
        let mut sets = UnionFind::default();
        sets.reset(5);
        sets.union(0, 3);
        sets.union(3, 4);
        let sizes: Vec<usize> = (0..5).map(|i| sets.size_of(i)).collect();
        assert_eq!(sizes, [3, 1, 1, 3, 3]);
    }

    #[test]
    fn find_points_the_path_at_the_root() {
        let mut sets = UnionFind::default();
        sets.reset(4);
        // A chain 0 -> 1 -> 2 -> 3 set by hand, as no union builds one.
        sets.parent = vec![1, 2, 3, 3];
        assert_eq!(sets.find(0), 3);
        assert_eq!(sets.parent, [3, 3, 3, 3]);
    }

    #[test]
    fn a_reset_reuses_the_buffers() {
        let mut sets = UnionFind::default();
        sets.reset(100);
        let capacity = sets.parent.capacity();
        sets.union(3, 7);
        sets.reset(50);
        assert_eq!(sets.parent.capacity(), capacity);
        assert_eq!(sets.set_sizes().count(), 50);
    }
}
