use crate::graph::Graph;
use crate::land::LandClassifier;
use crate::router::Router;
use crate::{los, server};
use serde::Deserialize;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

#[derive(Deserialize)]
struct Pair {
    a: String,
    b: String,
    alon: f64,
    alat: f64,
    blon: f64,
    blat: f64,
}

fn hash_line(line: &[[f64; 2]]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for p in line {
        for v in p {
            for b in v.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x100000001b3);
            }
        }
    }
    h
}

/// Route every pair in `pairs_path` through the same pipeline the server runs,
/// timing each stage, and write one JSON line per pair to `out_path`.
pub fn run(graph: &Graph, classifier: &LandClassifier, pairs_path: &str, out_path: &str, penalty: f32, threads: usize) {
    let pairs: Vec<Pair> = serde_json::from_str(&std::fs::read_to_string(pairs_path).expect("pairs")).expect("pairs json");
    let next = AtomicUsize::new(0);
    let search_only = std::env::var("SEARCH_ONLY").is_ok();
    let t0 = Instant::now();
    let mut rows: Vec<(usize, serde_json::Value)> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let mut router = Router::new(graph.node_count);
                    let mut scratch = server::ChaikinScratch::default();
                    let mut out = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(p) = pairs.get(i) else { break };
                        let t = Instant::now();
                        let Some(r) = router.find_route(graph, classifier, p.alon, p.alat, p.blon, p.blat, penalty) else {
                            out.push((i, serde_json::json!({"k": format!("{}|{}", p.a, p.b), "error": true})));
                            continue;
                        };
                        let route_ms = t.elapsed().as_secs_f64() * 1000.0;
                        if search_only {
                            out.push((i, serde_json::json!({"k": format!("{}|{}", p.a, p.b), "nodes": r.nodes_explored, "snap": r.snap_ms, "search": r.search_ms, "dp": route_ms - r.snap_ms - r.search_ms, "los": 0.0, "chaikin": 0.0, "total": route_ms, "km": r.distance_km, "raw": format!("{:016x}", hash_line(&r.path))})));
                            continue;
                        }
                        let l = los::simplify(&r.path, &r.on_lane, classifier, 0.5);
                        let los_ms = t.elapsed().as_secs_f64() * 1000.0 - route_ms;
                        let smoothed = server::chaikin_smooth_with(&l, 4, classifier, &mut scratch);
                        let total = t.elapsed().as_secs_f64() * 1000.0;
                        out.push((i, serde_json::json!({
                            "k": format!("{}|{}", p.a, p.b),
                            "nodes": r.nodes_explored,
                            "snap": r.snap_ms,
                            "search": r.search_ms,
                            "dp": route_ms - r.snap_ms - r.search_ms,
                            "los": los_ms,
                            "chaikin": total - route_ms - los_ms,
                            "total": total,
                            "km": r.distance_km,
                            "raw": format!("{:016x}", hash_line(&r.path)),
                            "final": format!("{:016x}", hash_line(&smoothed)),
                        })));
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    rows.sort_by_key(|r| r.0);
    let mut f = std::io::BufWriter::new(std::fs::File::create(out_path).expect("out"));
    for (_, r) in &rows {
        writeln!(f, "{r}").unwrap();
    }
    println!("{} pairs in {:.1}s", rows.len(), t0.elapsed().as_secs_f64());
}

