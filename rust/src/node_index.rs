use crate::graph::NodeEntry;
use rstar::{AABB, Envelope, RTreeObject};
use std::collections::BinaryHeap;

/// The R-tree rstar's `RTree::bulk_load` builds over graph nodes, laid out in
/// two flat arrays. rstar keeps every node in a 56-byte enum; here a leaf is a
/// 4-byte node id whose coordinates live in the graph. The tree is built by the
/// same partitioning steps and walked in the same order, so queries return
/// exactly what rstar would, ties included.
pub struct NodeIndex {
    parents: Vec<Parent>,
    children: Vec<u32>,
    root: (u32, u32),
}

struct Parent {
    envelope: AABB<[f64; 2]>,
    start: u32,
    len: u32,
}

const LEAF: u32 = 1 << 31;

const MAX_SIZE: usize = 6;

impl NodeIndex {
    /// Build the tree `RTree::bulk_load(entries)` would build.
    pub fn build(mut entries: Vec<NodeEntry>) -> Self {
        let mut index = NodeIndex { parents: Vec::new(), children: Vec::with_capacity(entries.len()), root: (0, 0) };
        if !entries.is_empty() {
            let root = index.bulk_load(&mut entries);
            index.root = (root.start, root.len);
        }
        index.parents.shrink_to_fit();
        index.children.shrink_to_fit();
        index
    }

    fn bulk_load(&mut self, elements: &mut [NodeEntry]) -> Parent {
        let mut kids: Vec<u32> = Vec::new();
        let mut envelope = AABB::new_empty();
        if elements.len() <= MAX_SIZE {
            for e in elements.iter() {
                envelope.merge(&e.envelope());
                kids.push(e.id | LEAF);
            }
        } else {
            let clusters = clusters_on_axis(elements.len()).max(2);
            let mut queue: Vec<(usize, usize, usize)> = vec![(0, elements.len(), 2)];
            while let Some((start, end, axis)) = queue.pop() {
                if axis == 0 {
                    let child = self.bulk_load(&mut elements[start..end]);
                    envelope.merge(&child.envelope);
                    self.parents.push(child);
                    kids.push((self.parents.len() - 1) as u32);
                    continue;
                }
                let dim = axis - 1;
                let slab = (end - start).div_ceil(clusters);
                let mut at = start;
                while at < end {
                    if end - at <= slab {
                        queue.push((at, end, dim));
                        break;
                    }
                    elements[at..end].select_nth_unstable_by(slab, |l, r| {
                        l.envelope().lower()[dim].partial_cmp(&r.envelope().lower()[dim]).unwrap()
                    });
                    queue.push((at, at + slab, dim));
                    at += slab;
                }
            }
        }
        let start = self.children.len() as u32;
        self.children.extend_from_slice(&kids);
        Parent { envelope, start, len: kids.len() as u32 }
    }

    /// The `k` nearest nodes to `q` by planar distance, in the order
    /// `RTree::nearest_neighbor_iter` yields them. `at` gives a node's coordinates.
    pub fn nearest_k(&self, q: [f64; 2], k: usize, at: impl Fn(u32) -> [f64; 2]) -> Vec<u32> {
        let mut out = Vec::with_capacity(k);
        if k == 0 {
            return out;
        }
        let distance = |c: u32| {
            if c & LEAF != 0 {
                let p = at(c & !LEAF);
                let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
                dx * dx + dy * dy
            } else {
                self.parents[c as usize].envelope.distance_2(&q)
            }
        };
        let kids = |(s, l): (u32, u32)| &self.children[s as usize..(s + l) as usize];
        let mut heap = SmallHeap::new();
        heap.extend(kids(self.root).iter().map(|&c| Queued { distance: distance(c), child: c }));
        while let Some(Queued { child, .. }) = heap.pop() {
            if child & LEAF != 0 {
                out.push(child & !LEAF);
                if out.len() == k {
                    break;
                }
            } else {
                let p = &self.parents[child as usize];
                heap.extend(kids((p.start, p.len)).iter().map(|&c| Queued { distance: distance(c), child: c }));
            }
        }
        out
    }
}

fn clusters_on_axis(elements: usize) -> usize {
    let max_size = MAX_SIZE as f32;
    let depth = (elements as f32).log(max_size).ceil() as i32;
    let n_subtree = max_size.powi(depth - 1);
    let clusters = (elements as f32 / n_subtree).ceil();
    clusters.powf(1. / 2.0).ceil() as usize
}

struct Queued {
    distance: f64,
    child: u32,
}

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.distance == other.distance
    }
}

impl Eq for Queued {}

impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Queued {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other.distance.partial_cmp(&self.distance).unwrap()
    }
}

#[allow(clippy::large_enum_variant)]
enum SmallHeap {
    Stack(heapless::binary_heap::BinaryHeap<Queued, heapless::binary_heap::Max, 32>),
    Heap(BinaryHeap<Queued>),
}

impl SmallHeap {
    fn new() -> Self {
        SmallHeap::Stack(heapless::binary_heap::BinaryHeap::new())
    }

    fn pop(&mut self) -> Option<Queued> {
        match self {
            SmallHeap::Stack(heap) => heap.pop(),
            SmallHeap::Heap(heap) => heap.pop(),
        }
    }

    fn extend<I: ExactSizeIterator<Item = Queued>>(&mut self, iter: I) {
        match self {
            SmallHeap::Stack(heap) => {
                if heap.capacity() >= heap.len() + iter.len() {
                    for item in iter {
                        if heap.push(item).is_err() {
                            unreachable!();
                        }
                    }
                } else {
                    let mut spilled = BinaryHeap::with_capacity(heap.len() + iter.len());
                    let old = std::mem::replace(heap, heapless::binary_heap::BinaryHeap::new());
                    spilled.extend(old.into_vec());
                    spilled.extend(iter);
                    *self = SmallHeap::Heap(spilled);
                }
            }
            SmallHeap::Heap(heap) => heap.extend(iter),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstar::RTree;

    #[test]
    fn returns_what_rstar_returns_ties_included() {
        let mut s: u64 = 0x9e3779b97f4a7c15;
        let mut rnd = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut pts: Vec<[f64; 2]> = (0..20000).map(|_| [rnd() * 40.0 - 20.0, rnd() * 20.0 - 10.0]).collect();
        pts.extend((0..3000).map(|i| [(i % 50) as f64 * 0.01, ((i / 50) % 30) as f64 * 0.01]));
        let entries = |pts: &[[f64; 2]]| -> Vec<NodeEntry> {
            pts.iter().enumerate().map(|(i, p)| NodeEntry { id: i as u32, lon: p[0], lat: p[1] }).collect()
        };
        let tree = RTree::bulk_load(entries(&pts));
        let index = NodeIndex::build(entries(&pts));
        let at = |id: u32| pts[id as usize];
        for n in [0, 1, 5, 6, 7, 36, 37, 300] {
            let small = &pts[..n];
            let tree = RTree::bulk_load(entries(small));
            let index = NodeIndex::build(entries(small));
            for p in &pts[..50] {
                let want: Vec<u32> = tree.nearest_neighbor_iter(p).take(10).map(|e| e.id).collect();
                assert_eq!(index.nearest_k(*p, 10, |id| small[id as usize]), want, "n {n}");
            }
        }
        for i in 0..2000 {
            let q = match i % 4 {
                0 => [rnd() * 0.5, rnd() * 0.3],
                1 => pts[(rnd() * pts.len() as f64) as usize],
                _ => [rnd() * 60.0 - 30.0, rnd() * 40.0 - 20.0],
            };
            let k = 1 + i % 40;
            let want: Vec<u32> = tree.nearest_neighbor_iter(&q).take(k).map(|e| e.id).collect();
            assert_eq!(index.nearest_k(q, k, at), want, "query {q:?} k {k}");
        }
    }
}
