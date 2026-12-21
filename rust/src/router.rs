use crate::graph::Graph;
use crate::land::LandClassifier;
use crate::landmarks;
use std::collections::HashMap;
use crate::radix_heap::RadixHeap;
use std::time::Instant;

#[allow(dead_code)]
pub struct RouteResult {
    pub path: Vec<[f64; 2]>,
    /// Per point of `path`: true for a node of an AIS lane.
    pub on_lane: Vec<bool>,
    pub distance_km: f64,
    pub nodes_explored: usize,
    pub time_ms: f64,
    /// Time spent snapping both ends to the graph.
    pub snap_ms: f64,
    /// Time spent in the graph search alone.
    pub search_ms: f64,
}

/// Per-node scratch entry. Keyed by epoch so the whole array can be
/// "cleared" in O(1) by just incrementing `Router::generation`. The low bit of
/// `tag` is the closed flag, the rest is the generation that last wrote it,
/// which keeps an entry at 16 bytes.
struct Entry {
    tag: u32,
    came_from: u32,
    g_score: f64,
}

/// Reusable A* scratch space. Allocated once per concurrent search, reused
/// every request. Resetting between requests costs O(1).
pub struct Router {
    entries: Vec<Entry>,
    generation: u32,
    open: RadixHeap,
    snaps: HashMap<[u64; 2], usize>,
}

const SNAP_CACHE: usize = 4096;

const MAX_GENERATION: u32 = u32::MAX >> 1;

impl Router {
    pub fn new(node_count: usize) -> Self {
        let entries = (0..node_count)
            .map(|_| Entry { tag: 0, came_from: u32::MAX, g_score: f64::INFINITY })
            .collect();
        Router { entries, generation: 1, open: RadixHeap::new(), snaps: HashMap::new() }
    }

    #[inline]
    fn reset(&mut self) {
        self.generation += 1;
        if self.generation > MAX_GENERATION {
            self.generation = 1;
            for e in &mut self.entries {
                e.tag = 0;
            }
        }
    }

    #[inline]
    fn get(&mut self, idx: usize) -> &mut Entry {
        let e = &mut self.entries[idx];
        if e.tag >> 1 != self.generation {
            e.tag = self.generation << 1;
            e.g_score = f64::INFINITY;
            e.came_from = u32::MAX;
        }
        e
    }

    pub fn find_route(
        &mut self,
        graph: &Graph,
        classifier: &LandClassifier,
        from_lon: f64, from_lat: f64,
        to_lon: f64, to_lat: f64,
        coastal_penalty: f32,
    ) -> Option<RouteResult> {
        self.find_route_priced(graph, classifier, [from_lon, from_lat], [to_lon, to_lat], coastal_penalty, Pricing::Fleet)
    }

    pub fn find_route_priced(
        &mut self,
        graph: &Graph,
        classifier: &LandClassifier,
        [from_lon, from_lat]: [f64; 2],
        [to_lon, to_lat]: [f64; 2],
        coastal_penalty: f32,
        pricing: Pricing,
    ) -> Option<RouteResult> {
        let t0 = Instant::now();

        let start = self.snap(graph, classifier, from_lon, from_lat);
        let end = self.snap(graph, classifier, to_lon, to_lat);
        let snap_ms = t0.elapsed().as_secs_f64() * 1000.0;

        if start == end {
            // Both ports snap to the same graph node. Return the true port
            // coordinates so the drawn line still spans the two ports instead of
            // collapsing onto a single offshore node.
            let mut path = vec![[from_lon, from_lat]];
            if (to_lon - from_lon).abs() > 1e-9 || (to_lat - from_lat).abs() > 1e-9 {
                path.push([to_lon, to_lat]);
            }
            unwrap_lons(&mut path);
            return Some(RouteResult {
                on_lane: vec![false; path.len()],
                path,
                distance_km: haversine_km(from_lon, from_lat, to_lon, to_lat),
                nodes_explored: 0,
                time_ms: t0.elapsed().as_secs_f64() * 1000.0,
                snap_ms,
                search_ms: 0.0,
            });
        }

        let nodes_explored = self.search(graph, start, end, coastal_penalty, pricing)?;
        let search_ms = t0.elapsed().as_secs_f64() * 1000.0 - snap_ms;
        // Reconstruct path
        let mut path = Vec::new();
        let mut on_lane = Vec::new();
        let mut id = end;
        loop {
            path.push([graph.lon(id), graph.lat(id)]);
            on_lane.push(crate::graph_builder::is_lane_depth(graph.depth(id)));
            let cf = self.entries[id].came_from;
            if cf == u32::MAX { break; }
            id = cf as usize;
        }
        path.reverse();
        on_lane.reverse();
        // The path begins/ends at the snapped graph nodes, not the real
        // ports. For well-connected coastal ports the snapped node sits
        // metres offshore so nobody noticed; for isolated ports (small
        // islands like Bermuda) it can be hundreds of km away, leaving
        // the line nowhere near the pin. Stitch the true port coordinates
        // onto the ends when the connector stays in open water.
        let connector_km = stitch_endpoints(
            &mut path, &mut on_lane, classifier,
            from_lon, from_lat, to_lon, to_lat,
        );
        unwrap_lons(&mut path);
        let kept = douglas_peucker(&path, &on_lane, 0.01, classifier);
        Some(RouteResult {
            path: kept.iter().map(|&i| path[i]).collect(),
            on_lane: kept.iter().map(|&i| on_lane[i]).collect(),
            distance_km: self.entries[end].g_score + connector_km,
            nodes_explored,
            time_ms: t0.elapsed().as_secs_f64() * 1000.0,
            snap_ms,
            search_ms,
        })
    }

    fn snap(&mut self, graph: &Graph, classifier: &LandClassifier, lon: f64, lat: f64) -> usize {
        let key = [lon.to_bits(), lat.to_bits()];
        if let Some(&node) = self.snaps.get(&key) {
            return node;
        }
        if self.snaps.len() >= SNAP_CACHE {
            self.snaps.clear();
        }
        let node = snap_to_water(graph, classifier, lon, lat).node;
        self.snaps.insert(key, node);
        node
    }

    fn search(&mut self, graph: &Graph, start: usize, end: usize, coastal_penalty: f32, pricing: Pricing) -> Option<usize> {
        self.reset();
        let (end_lon, end_lat) = (graph.lon(end), graph.lat(end));
        let alt = graph.landmarks.as_ref().filter(|_| coastal_penalty >= landmarks::PENALTY).map(|l| l.target(end));
        let haversine_order = |v: usize| HEURISTIC_SCALE * haversine_km(graph.lon(v), graph.lat(v), end_lon, end_lat);
        let heuristic = |v: usize| -> f64 {
            match &alt {
                Some(a) => a.bound(v).max(CHEAPEST_KM_COST * haversine_km(graph.lon(v), graph.lat(v), end_lon, end_lat)),
                None => HEURISTIC_SCALE * haversine_km(graph.lon(v), graph.lat(v), end_lon, end_lat),
            }
        };

        self.get(start).g_score = 0.0;
        let mut open = std::mem::take(&mut self.open);
        open.clear();
        open.push(heuristic(start), start as u32);

        let mut nodes_explored = 0usize;
        let mut found = None;
        while let Some((key, node)) = open.pop() {
            let cur = node as usize;
            if found.is_some() && key > self.entries[end].g_score + SETTLE_KM {
                break;
            }
            if cur == end {
                found = Some(nodes_explored);
                continue;
            }
            let cur_g = {
                let e = self.get(cur);
                if e.tag & 1 == 1 { continue; }
                e.tag |= 1;
                e.g_score
            };
            if found.is_some() && cur_g + heuristic(cur) >= self.entries[end].g_score {
                continue;
            }
            nodes_explored += 1;
            if nodes_explored >= MAX_STEPS {
                eprintln!("A* cap hit after {nodes_explored} nodes");
                break;
            }
            let mut cur_order = None;
            for (neighbor, base_w, dr) in graph.edges(cur) {
                let weight = match pricing {
                    Pricing::Fleet => edge_weight(base_w, dr, coastal_penalty),
                    Pricing::Plain => {
                        let km = haversine_km(graph.lon(cur), graph.lat(cur), graph.lon(neighbor), graph.lat(neighbor));
                        plain_edge_weight(base_w, dr, coastal_penalty, km as f32)
                    }
                };
                let tentative_g = cur_g + weight as f64;
                let nb = self.get(neighbor);
                if tentative_g < nb.g_score {
                    nb.g_score = tentative_g;
                    nb.came_from = cur as u32;
                    nb.tag &= !1;
                    open.push(tentative_g + heuristic(neighbor), neighbor as u32);
                } else if tentative_g == nb.g_score && nb.came_from != u32::MAX {
                    let held = nb.came_from as usize;
                    let held_order = self.entries[held].g_score + haversine_order(held);
                    let order = *cur_order.get_or_insert_with(|| cur_g + haversine_order(cur));
                    if order < held_order {
                        self.entries[neighbor].came_from = cur as u32;
                    }
                }
            }
        }
        self.open = open;
        found
    }
}

/// How a search prices the graph's edges.
#[derive(Clone, Copy)]
pub enum Pricing {
    /// As built: busier lanes and busier water are cheaper.
    Fleet,
    /// Coastal lanes pull alike; offshore lanes and traffic count for nothing.
    Plain,
}

/// How much longer than the plain route the fleet's may be. Measured against
/// real voyages between 3,775 port pairs: past this the fleet's lanes mostly
/// belong to ships bound elsewhere (Barcelona to Rome by way of Marseille).
/// The km floor leaves short crossings alone.
const DETOUR_RATIO: f64 = 1.02;
const DETOUR_KM: f64 = 15.0;

/// What a km along an offshore lane costs a plain search. Open-water cells
/// link in eight directions, so a slanted grid path measures up to 8% longer
/// than it is, while a lane measures true. At cost 1 a lane bound elsewhere
/// still looked like a shortcut (Madeira to La Palma by way of Tenerife).
const PLAIN_OFFSHORE_COST: f32 = 1.25;

pub fn is_detour(km: f64, plain_km: f64) -> bool {
    km > plain_km * DETOUR_RATIO && km - plain_km > DETOUR_KM
}

/// `edge_weight` without the traffic, busy-lane and offshore-lane discounts:
/// a coastal lane still guides the route, a lane out at sea does not. Never
/// below `edge_weight`, so the landmark bounds hold for a plain search too.
#[inline]
fn plain_edge_weight(base_weight: f32, depth_ratio: f32, coastal_penalty: f32, km: f32) -> f32 {
    let base = base_weight.max(km);
    // A hair under the constant: the graph file rounds it.
    if -depth_ratio >= crate::graph_builder::OFFSHORE_LANE_COST as f32 - 0.005 {
        base * PLAIN_OFFSHORE_COST
    } else if depth_ratio < 0.0 {
        base * (-depth_ratio).max(LANE_COST)
    } else {
        edge_weight(base, depth_ratio, coastal_penalty)
    }
}

// ── Helpers ─────────────────────────────────────────────────────────────────

/// Make a path's longitudes continuous so no consecutive step jumps more than
/// 180°. Antimeridian-crossing paths come out as e.g. 178 → 181 → 183 instead
/// of 178 → -179 → -177, which keeps planar geometry (Douglas-Peucker, LOS,
/// Chaikin) and MapLibre rendering from wrapping the wrong way around the map.
pub fn unwrap_lons(path: &mut [[f64; 2]]) {
    for i in 1..path.len() {
        let mut d = path[i][0] - path[i - 1][0];
        while d > 180.0 { path[i][0] -= 360.0; d -= 360.0; }
        while d < -180.0 { path[i][0] += 360.0; d += 360.0; }
    }
}

/// How much land a line may cross leaving a port pin: the pin sits on its
/// quay, so the stretch of land the pin itself is on is allowed up to this
/// length. Land anywhere after the line first reaches water is not.
pub const BERTH_KM: f64 = 1.0;

/// Each km of quay a port connector crosses costs this many km of sailing, so
/// the route leaves the berth the short way to the water.
pub const QUAY_COST: f64 = 10.0;

/// What a km between two nodes of the faintest kept AIS lane costs, against 1
/// for a km anywhere else. A lane can pull a route this much longer than the
/// shortest water. Busier lanes cost less, down to `BUSY_LANE_COST`
/// (`graph_builder::lane_cost`).
pub const LANE_COST: f32 = 0.7;

/// What a km along the busiest lanes costs.
pub const BUSY_LANE_COST: f32 = 0.6;

/// The cheapest a km of graph edge can cost is along the busiest lane. Scaling
/// the distance-to-go by it keeps the A* estimate from overshooting, so a lane
/// that bends away from the target is still found.
const HEURISTIC_SCALE: f64 = BUSY_LANE_COST as f64;

/// The cheapest km for the landmark bound's floor, with the same margin under
/// the busiest lane the flat 0.57 had under 0.7.
const CHEAPEST_KM_COST: f64 = BUSY_LANE_COST as f64 * 0.57 / 0.7;

const MAX_STEPS: usize = 5_000_000;

const SETTLE_KM: f64 = 0.01;

/// How many candidate nodes to consider when snapping a port to the graph.
const SNAP_CANDIDATES: usize = 16;

/// Where a port coordinate attached to the graph, and how well.
pub struct Snap {
    pub node: usize,
    /// False when no candidate had a clear water connector and the geometrically
    /// nearest node was used as a fallback. The route then starts at that node
    /// instead of the port itself.
    pub connector_clear: bool,
}

/// Snap a coordinate to the nearest connected graph node that the coordinate
/// can reach over open water. The geometrically nearest node can sit on the
/// wrong side of an island (e.g. Bermuda's dockyard faces NW, but the closest
/// node is across the island to the SW), which would make the route cross land.
/// Falls back to the geometrically nearest node if none has a clear connector.
pub fn snap_to_water(
    graph: &Graph,
    classifier: &LandClassifier,
    lon: f64, lat: f64,
) -> Snap {
    let cands = graph.nearest_k(lon, lat, SNAP_CANDIDATES);
    let mut ranked: Vec<(usize, [f64; 2], f64)> = cands
        .iter()
        .map(|&n| {
            let p = [graph.lon(n), graph.lat(n)];
            (n, p, haversine_km(lon, lat, p[0], p[1]))
        })
        .collect();
    ranked.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
    let mut best: Option<(usize, f64)> = None;
    for (n, node, dist_km) in ranked {
        if let Some((_, best_cost)) = best
            && dist_km > best_cost
        {
            break;
        }
        if let Some(land_km) = classifier.connector_land_km([lon, lat], node, BERTH_KM) {
            let cost = dist_km + QUAY_COST * land_km;
            if best.is_none_or(|(_, best_cost)| cost < best_cost) {
                best = Some((n, cost));
            }
        }
    }
    match best {
        Some((n, _)) => Snap { node: n, connector_clear: true },
        None => Snap { node: cands.first().copied().unwrap_or(0), connector_clear: false },
    }
}

/// Prepend the real origin and append the real destination to a routed path
/// when the straight connector from the snapped graph node to the true port
/// stays in open water. Returns the km of connector added so the caller can
/// keep `distance_km` honest. A connector that would cross land is dropped,
/// leaving the snapped node as the endpoint.
fn stitch_endpoints(
    path: &mut Vec<[f64; 2]>,
    on_lane: &mut Vec<bool>,
    classifier: &LandClassifier,
    from_lon: f64, from_lat: f64,
    to_lon: f64, to_lat: f64,
) -> f64 {
    let mut extra = 0.0;

    if let Some(&first) = path.first() {
        let p = [from_lon, from_lat];
        if !same_point(p, first) && connector_clear(classifier, first, p) {
            extra += haversine_km(p[0], p[1], first[0], first[1]);
            path.insert(0, p);
            on_lane.insert(0, false);
        }
    }

    if let Some(&last) = path.last() {
        let p = [to_lon, to_lat];
        if !same_point(p, last) && connector_clear(classifier, last, p) {
            extra += haversine_km(last[0], last[1], p[0], p[1]);
            path.push(p);
            on_lane.push(false);
        }
    }

    extra
}

#[inline]
fn same_point(a: [f64; 2], b: [f64; 2]) -> bool {
    (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9
}

fn connector_clear(classifier: &LandClassifier, water_node: [f64; 2], port: [f64; 2]) -> bool {
    classifier.drawn_segment_clear(port, water_node, true, false, BERTH_KM)
}

/// Haversine distance in km. Longitude delta is wrapped to the short way
/// around the globe so points straddling the antimeridian (e.g. +179°/-179°)
/// measure ~2° apart, not ~358°.
#[inline]
pub fn haversine_km(lon1: f64, lat1: f64, lon2: f64, lat2: f64) -> f64 {
    let r = 6371.0_f64;
    let dlat = (lat2 - lat1).to_radians();
    let mut dlon = (lon2 - lon1).abs() % 360.0;
    if dlon > 180.0 { dlon = 360.0 - dlon; }
    let dlon = dlon.to_radians();
    let lat1r = lat1.to_radians();
    let lat2r = lat2.to_radians();
    let a = (dlat / 2.0).sin().powi(2)
        + lat1r.cos() * lat2r.cos() * (dlon / 2.0).sin().powi(2);
    r * 2.0 * a.sqrt().asin()
}

/// Depth ratio below which an edge costs its plain length. Only the tightest
/// coastal cells pay the penalty, so routes stop bowing offshore around every cape.
pub const COASTAL_THRESHOLD: f32 = 0.9;

/// Quadratic coastal penalty: open water and wide coastal cells cost their
/// length, the tightest cells near land cost up to `coastal_penalty` times it.
/// An edge between two lane nodes costs its lane's cost times it: carried as a
/// negative depth ratio (`graph::Graph`), or 0 in graphs built before lanes
/// had a cost each, which pays the flat `LANE_COST`.
#[inline]
pub fn edge_weight(base_weight: f32, depth_ratio: f32, coastal_penalty: f32) -> f32 {
    if depth_ratio < 0.0 {
        base_weight * -depth_ratio
    } else if depth_ratio == 0.0 {
        base_weight * LANE_COST
    } else if depth_ratio <= COASTAL_THRESHOLD {
        base_weight
    } else {
        let t = (depth_ratio - COASTAL_THRESHOLD) / (1.0 - COASTAL_THRESHOLD);
        base_weight * (1.0 + (coastal_penalty - 1.0) * t * t)
    }
}


/// Douglas-Peucker simplification that never drops a point when the chord
/// replacing it would cross land. The path's two ends are port pins, so the
/// chords touching them get the berth allowance. A lane node is dropped only
/// within `los::LANE_KEEP_KM` of the chord. Returns the indices kept.
fn douglas_peucker(points: &[[f64; 2]], on_lane: &[bool], tolerance: f64, classifier: &LandClassifier) -> Vec<usize> {
    let lane_tolerance = crate::los::LANE_KEEP_KM / 111.0;
    let inv_tol_sq = 1.0 / (tolerance * tolerance);
    let inv_lane_tol_sq = 1.0 / (lane_tolerance * lane_tolerance);
    let n = points.len();
    if n <= 2 { return (0..n).collect(); }

    let mut keep = vec![false; n];
    keep[0] = true;
    keep[n - 1] = true;
    let corridor_land = crate::los::corridor_land_prefix_opt(points, classifier);

    let mut stack: Vec<(usize, usize)> = Vec::with_capacity(64);
    stack.push((0, n - 1));
    while let Some((si, ei)) = stack.pop() {
        if ei <= si + 1 { continue; }
        let (s, e) = (points[si], points[ei]);
        let (dx, dy) = (e[0] - s[0], e[1] - s[1]);
        let len_sq = dx * dx + dy * dy;
        let inv_len_sq = if len_sq > 0.0 { 1.0 / len_sq } else { 0.0 };
        let (mut max_d_sq, mut max_i) = (0.0_f64, si);
        for i in (si + 1)..ei {
            let pt = points[i];
            let d_sq = if len_sq == 0.0 {
                let ex = pt[0] - s[0];
                let ey = pt[1] - s[1];
                ex * ex + ey * ey
            } else {
                let t = (((pt[0] - s[0]) * dx + (pt[1] - s[1]) * dy) * inv_len_sq).clamp(0.0, 1.0);
                let ex = pt[0] - (s[0] + t * dx);
                let ey = pt[1] - (s[1] + t * dy);
                ex * ex + ey * ey
            } * if on_lane[i] { inv_lane_tol_sq } else { inv_tol_sq };
            if d_sq > max_d_sq { max_d_sq = d_sq; max_i = i; }
        }
        let replaced = corridor_land.as_ref().map_or(0.0, |c| c[ei] - c[si]);
        let split = max_d_sq > 1.0
            || !classifier.drawn_segment_clear(s, e, si == 0, ei == n - 1, BERTH_KM)
            || crate::los::adds_corridor_land(classifier, s, e, replaced);
        if split {
            if max_i == si { max_i = (si + ei) / 2; }
            keep[max_i] = true;
            stack.push((si, max_i));
            stack.push((max_i, ei));
        }
    }

    (0..n).filter(|&i| keep[i]).collect()
}

#[cfg(test)]
#[inline]
fn perp_dist(pt: &[f64; 2], s: &[f64; 2], e: &[f64; 2]) -> f64 {
    let (dx, dy) = (e[0] - s[0], e[1] - s[1]);
    let len_sq = dx * dx + dy * dy;
    if len_sq == 0.0 {
        return ((pt[0] - s[0]).powi(2) + (pt[1] - s[1]).powi(2)).sqrt();
    }
    let t = (((pt[0] - s[0]) * dx + (pt[1] - s[1]) * dy) / len_sq).clamp(0.0, 1.0);
    let (px, py) = (s[0] + t * dx, s[1] + t * dy);
    ((pt[0] - px).powi(2) + (pt[1] - py).powi(2)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn a_detour_is_longer_by_share_and_by_km() {
        assert!(is_detour(920.8, 831.9), "Barcelona to Rome round by Marseille");
        assert!(!is_detour(120.0, 110.0), "10 km on a short crossing");
        assert!(!is_detour(2030.0, 2000.0), "1.5% on an ocean leg");
    }

    #[test]
    fn plain_pricing_never_undercuts_the_fleet() {
        for dr in [-0.8, -0.7, -0.6, 0.0, 0.5, 0.95, 1.0] {
            for base in [7.5, 10.0, 100.0] {
                assert!(plain_edge_weight(base, dr, 8.0, 10.0) >= edge_weight(base, dr, 8.0));
            }
        }
        assert_eq!(plain_edge_weight(7.5, 0.5, 8.0, 10.0), 10.0);
        assert_eq!(plain_edge_weight(10.0, -0.6, 8.0, 10.0), 10.0 * LANE_COST);
        assert_eq!(plain_edge_weight(10.0, -0.8, 8.0, 10.0), 12.5);
    }

    #[test]
    fn coastal_penalty_only_applies_to_the_tightest_cells() {
        assert_eq!(edge_weight(10.0, 0.0, 8.0), 10.0 * LANE_COST);
        assert!((edge_weight(10.0, -0.6, 8.0) - 6.0).abs() < 1e-5, "a lane edge pays its own cost");
        assert_eq!(edge_weight(10.0, 0.01, 8.0), 10.0);
        assert_eq!(edge_weight(10.0, COASTAL_THRESHOLD, 8.0), 10.0);
        assert!((edge_weight(10.0, 1.0, 8.0) - 80.0).abs() < 1e-4);
        let mid = edge_weight(10.0, (COASTAL_THRESHOLD + 1.0) / 2.0, 8.0);
        assert!((mid - 27.5).abs() < 1e-4, "quadratic ramp, got {mid}");
    }

    /// Write a file of its own to the temp dir and return its path: test
    /// processes run side by side, and a raster cache written next to a shared
    /// name raced between them.
    fn temp_file(name: &str, contents: &str) -> String {
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut path = std::env::temp_dir().join(format!("marlin-router-{}-{}", std::process::id(), call));
        fs::create_dir_all(&path).unwrap();
        path.push(name);
        fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_string()
    }

    fn all_water() -> LandClassifier {
        let p = temp_file("sr_test_water.geojson.json", r#"{"features":[]}"#);
        LandClassifier::load(&p).unwrap()
    }

    fn grid_graph() -> Graph {
        let n = 15;
        let id = |c: usize, r: usize| r * n + c;
        let mut nodes = Vec::new();
        for r in 0..n {
            for c in 0..n {
                let depth = if r == 7 { 0.0 } else if c == 5 && r > 2 { 16.0 } else { 4.0 };
                nodes.extend([-40.0 + 0.1 * c as f64, 36.0 + 0.1 * r as f64, depth]);
            }
        }
        let mut edges = Vec::new();
        for r in 0..n {
            for c in 0..n {
                for (c2, r2) in [(c + 1, r), (c, r + 1)] {
                    if c2 < n && r2 < n {
                        let (a, b) = (id(c, r), id(c2, r2));
                        let km = haversine_km(nodes[a * 3], nodes[a * 3 + 1], nodes[b * 3], nodes[b * 3 + 1]);
                        edges.extend([a as f64, b as f64, (km * 10.0).ceil()]);
                    }
                }
            }
        }
        let json = serde_json::json!({"nodeCount": n * n, "edgeCount": edges.len() / 3, "nodes": nodes, "edges": edges});
        Graph::load(&temp_file("sr_test_grid.json", &json.to_string())).unwrap()
    }

    #[test]
    fn landmarks_change_the_work_not_the_cost() {
        let mut graph = grid_graph();
        let classifier = all_water();
        let ends = [([-40.0, 36.0], [-38.6, 37.4]), ([-38.6, 36.1], [-40.0, 37.3]), ([-39.9, 37.4], [-39.0, 36.0])];
        let plain: Vec<_> = ends
            .iter()
            .map(|(a, b)| Router::new(graph.node_count).find_route(&graph, &classifier, a[0], a[1], b[0], b[1], 8.0).unwrap())
            .collect();
        graph.landmarks = Some(crate::landmarks::Landmarks::compute(&graph, 2));
        for ((a, b), p) in ends.iter().zip(&plain) {
            let r = Router::new(graph.node_count).find_route(&graph, &classifier, a[0], a[1], b[0], b[1], 8.0).unwrap();
            assert!((r.distance_km - p.distance_km).abs() < 1e-9, "{a:?} -> {b:?}: {} vs {}", r.distance_km, p.distance_km);
            assert!(r.nodes_explored <= p.nodes_explored);
        }
    }

    /// Two open-ocean nodes at lat 36, joined by one edge.
    fn two_node_graph() -> Graph {
        let json = r#"{"nodeCount":2,"edgeCount":1,
            "nodes":[-61.0,36.0,1.0,-60.0,36.0,1.0],
            "edges":[0,1,900]}"#;
        let p = temp_file("sr_test_graph.json", json);
        Graph::load(&p).unwrap()
    }

    #[test]
    fn stitches_true_port_coords_over_open_water() {
        let graph = two_node_graph();
        let classifier = all_water();
        let mut router = Router::new(graph.node_count);

        // Ports sit offshore of each snapped node; the gap is open water.
        let from = [-61.2, 36.0];
        let to = [-59.9, 36.0];
        let r = router
            .find_route(&graph, &classifier, from[0], from[1], to[0], to[1], 8.0)
            .expect("route");

        let first = *r.path.first().unwrap();
        let last = *r.path.last().unwrap();
        assert!((first[0] - from[0]).abs() < 1e-6 && (first[1] - from[1]).abs() < 1e-6,
            "path should start at the true origin port, got {:?}", first);
        assert!((last[0] - to[0]).abs() < 1e-6 && (last[1] - to[1]).abs() < 1e-6,
            "path should end at the true destination port, got {:?}", last);
    }

    #[test]
    fn perp_dist_is_the_distance_to_the_segment() {
        let (s, e) = ([0.0, 0.0], [2.0, 0.0]);
        assert!((perp_dist(&[1.0, 1.0], &s, &e) - 1.0).abs() < 1e-12);
        assert!((perp_dist(&[0.5, -0.25], &s, &e) - 0.25).abs() < 1e-12);
        assert!((perp_dist(&[3.0, 0.0], &s, &e) - 1.0).abs() < 1e-12);
    }

    fn thin_island() -> LandClassifier {
        let land = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[10.0,10.0],[10.002,10.0],[10.002,10.5],[10.0,10.5],[10.0,10.0]]]}}]}"#;
        LandClassifier::load(&temp_file("sr_test_thin_island.geojson.json", land)).unwrap()
    }

    #[test]
    fn douglas_peucker_keeps_a_point_whose_chord_would_cross_land() {
        let classifier = thin_island();
        let around_the_tip = [[9.99, 10.497], [10.001, 10.503], [10.012, 10.497]];
        let simplified = douglas_peucker(&around_the_tip, &[false; 3], 0.01, &classifier);
        assert_eq!(simplified.len(), 3, "the chord cuts the island, so the tip point stays");

        let open_water = [[9.99, 10.597], [10.001, 10.603], [10.012, 10.597]];
        assert_eq!(douglas_peucker(&open_water, &[false; 3], 0.01, &classifier).len(), 2);
        assert_eq!(douglas_peucker(&open_water, &[false, true, false], 0.01, &classifier).len(), 3,
            "a lane node 0.6km off the chord stays");
    }

    #[test]
    fn connector_may_leave_the_quay_but_not_cross_more_land() {
        let classifier = thin_island();
        let pin = [10.001, 10.25];
        assert!(connector_clear(&classifier, [10.03, 10.25], pin), "east off the quay");
        assert!(!connector_clear(&classifier, [9.95, 10.25], [10.03, 10.25]),
            "a pin in the water east of the island cannot reach a node west of it");
    }

    #[test]
    fn drops_connector_that_would_cross_land() {
        let graph = two_node_graph();
        // Land strip between the origin port (-61.2) and its snapped node (-61.0),
        // clear of both endpoints' 3km shore tolerance.
        let land = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-61.15,35.9],[-61.05,35.9],[-61.05,36.1],[-61.15,36.1],[-61.15,35.9]]]}}]}"#;
        let p = temp_file("sr_test_land_strip.geojson.json", land);
        let classifier = LandClassifier::load(&p).unwrap();
        let mut router = Router::new(graph.node_count);

        let r = router
            .find_route(&graph, &classifier, -61.2, 36.0, -59.9, 36.0, 8.0)
            .expect("route");

        // Front connector crosses land → dropped → path starts at snapped node.
        let first = *r.path.first().unwrap();
        assert!((first[0] - (-61.0)).abs() < 1e-6 && (first[1] - 36.0).abs() < 1e-6,
            "land-crossing connector should be dropped, leaving the snapped node; got {:?}", first);
    }
}
