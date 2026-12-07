use crate::graph::Graph;
use crate::radix_heap::RadixHeap;
use crate::router::edge_weight;

/// Where the ALT landmarks sit: picked from a pool of farthest-point landmarks
/// so the bound is tightest over port pairs up to 4,000 km apart.
pub const SITES: [[f64; 2]; K] = [
    [24.9637, 65.6117],
    [78.7500, -28.1250],
    [-123.0441, 47.1135],
    [-124.8047, -25.1367],
    [69.4363, 66.7955],
    [-60.0304, -3.1370],
    [-54.5773, 72.7968],
    [-99.3027, -71.8959],
];

pub const K: usize = 8;

/// The coastal penalty the landmark distances are computed with: the server
/// default. Edge weights only grow with the penalty, so the bound holds for
/// any request at or above it.
pub const PENALTY: f32 = crate::server::DEFAULT_PENALTY;
const _: () = assert!(PENALTY >= 1.0);

/// Shortest-path distances from each landmark to every node, for the ALT
/// lower bound `max |d(L, t) - d(L, v)|`. Stored as f32, so the bound is
/// lowered by the most that rounding can add to it.
pub struct Landmarks {
    dist: Vec<[f32; K]>,
    slack: f32,
}

/// The landmark bound towards one target node.
pub struct Target<'a> {
    dist: &'a [[f32; K]],
    at: [f32; K],
    slack: f32,
}

impl Target<'_> {
    /// A lower bound on the cost from `v` to the target.
    #[inline]
    pub fn bound(&self, v: usize) -> f64 {
        let mut b = 0.0f32;
        for (d, at) in self.dist[v].iter().zip(&self.at) {
            b = b.max((d - at).abs());
        }
        (b - self.slack).max(0.0) as f64
    }
}

impl Landmarks {
    /// Run one Dijkstra per landmark site over the main component, on `threads` threads.
    pub fn compute(graph: &Graph, threads: usize) -> Self {
        let mut dist = vec![[f32::INFINITY; K]; graph.node_count];
        let sources: Vec<usize> = SITES.iter().map(|s| graph.find_nearest(s[0], s[1])).collect();
        let threads = threads.clamp(1, K);
        let per_thread: Vec<Vec<(usize, Vec<f32>)>> = std::thread::scope(|scope| {
            let handles: Vec<_> = (0..threads)
                .map(|t| {
                    let sources = &sources;
                    scope.spawn(move || {
                        let mut scratch = vec![f64::INFINITY; graph.node_count];
                        let mut heap = RadixHeap::new();
                        (t..K)
                            .step_by(threads)
                            .map(|i| (i, dijkstra(graph, sources[i], &mut scratch, &mut heap)))
                            .collect()
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().expect("landmark thread")).collect()
        });
        let mut longest = 0.0f32;
        for (i, d) in per_thread.into_iter().flatten() {
            for (row, x) in dist.iter_mut().zip(d) {
                row[i] = x;
                if x.is_finite() {
                    longest = longest.max(x);
                }
            }
        }
        Landmarks { dist, slack: 4.0 * longest * f32::EPSILON }
    }

    /// The bound towards `target`.
    pub fn target(&self, target: usize) -> Target<'_> {
        Target { dist: &self.dist, at: self.dist[target], slack: self.slack }
    }
}

fn dijkstra(graph: &Graph, source: usize, dist: &mut [f64], heap: &mut RadixHeap) -> Vec<f32> {
    dist.fill(f64::INFINITY);
    heap.clear();
    dist[source] = 0.0;
    heap.push(0.0, source as u32);
    while let Some((d, u)) = heap.pop() {
        let u = u as usize;
        if d > dist[u] {
            continue;
        }
        for (v, w, dr) in graph.edges(u) {
            let nd = d + edge_weight(w, dr, PENALTY) as f64;
            if nd < dist[v] {
                dist[v] = nd;
                heap.push(nd, v as u32);
            }
        }
    }
    dist.iter().map(|&d| d as f32).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_bound_never_exceeds_the_true_distance() {
        let json = r#"{"nodeCount":4,"edgeCount":4,
            "nodes":[0.0,0.0,1.0, 1.0,0.0,1.0, 2.0,0.0,1.0, 1.0,1.0,1.0],
            "edges":[0,1,1110, 1,2,1110, 0,3,1570, 3,2,1570]}"#;
        let mut path = std::env::temp_dir();
        path.push("lm_test_graph.json");
        std::fs::write(&path, json).unwrap();
        let graph = Graph::load(path.to_str().unwrap()).unwrap();
        let lm = Landmarks::compute(&graph, 2);
        let t = lm.target(2);
        let truth = dijkstra(&graph, 2, &mut [0.0; 4], &mut RadixHeap::new());
        for v in [0, 1, 3] {
            let b = t.bound(v);
            assert!(b > 0.0 && b <= truth[v] as f64, "node {v}: bound {b}, distance {}", truth[v]);
        }
        assert_eq!(t.bound(2), 0.0);
    }
}
