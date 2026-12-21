use crate::generate::WaterLeaf;
use crate::land::LandClassifier;
use rstar::{RTree, RTreeObject, AABB};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Graph node from a water leaf cell.
struct GNode {
    lon: f64,
    lat: f64,
    depth: u8,
}

/// R-tree entry for spatial adjacency search.
#[derive(Clone)]
struct CellEntry {
    id: u32,
    min_lon: f64,
    min_lat: f64,
    max_lon: f64,
    max_lat: f64,
}

impl RTreeObject for CellEntry {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners(
            [self.min_lon, self.min_lat],
            [self.max_lon, self.max_lat],
        )
    }
}

/// Haversine distance in km. Longitude delta is wrapped to the short way
/// around the globe so antimeridian-straddling pairs measure correctly.
fn haversine_km(lon1: f64, lat1: f64, lon2: f64, lat2: f64) -> f64 {
    let r = 6371.0;
    let dlat = (lat2 - lat1).to_radians();
    let mut dlon = (lon2 - lon1).abs() % 360.0;
    if dlon > 180.0 { dlon = 360.0 - dlon; }
    let dlon = dlon.to_radians();
    let a = (dlat / 2.0).sin().powi(2)
        + lat1.to_radians().cos() * lat2.to_radians().cos() * (dlon / 2.0).sin().powi(2);
    r * 2.0 * a.sqrt().asin()
}

/// Check if two cells are adjacent (touching edges or corners).
fn cells_adjacent(a: &WaterLeaf, b: &WaterLeaf) -> bool {
    let eps = (a.max_lon - a.min_lon).min(b.max_lon - b.min_lon) * 0.5;

    let overlap_lon = a.max_lon >= b.min_lon - eps && b.max_lon >= a.min_lon - eps;
    let overlap_lat = a.max_lat >= b.min_lat - eps && b.max_lat >= a.min_lat - eps;

    if !overlap_lon || !overlap_lat {
        return false;
    }

    // Not the same cell
    let dx = ((a.min_lon + a.max_lon) / 2.0 - (b.min_lon + b.max_lon) / 2.0).abs();
    let dy = ((a.min_lat + a.max_lat) / 2.0 - (b.min_lat + b.max_lat) / 2.0).abs();
    dx >= 0.00001 || dy >= 0.00001
}

/// Wider than a gap between breakwaters, narrower than half the Kanmon Strait.
const EDGE_CLEARANCE_KM: f64 = 0.15;

/// Check if an edge crosses land, or passes within `EDGE_CLEARANCE_KM` of it.
fn edge_crosses_land(
    lon1: f64, lat1: f64,
    lon2: f64, lat2: f64,
    classifier: &LandClassifier,
) -> bool {
    let (a, b) = ([lon1, lat1], [lon2, lat2]);
    let (dlon, dlat) = (lon2 - lon1, lat2 - lat1);
    let line_len = (dlon * dlon + dlat * dlat).sqrt();
    if line_len < 1e-10 {
        return false;
    }
    if !classifier.segment_clear(a, b) {
        return true;
    }

    let approx_km = line_len * 111.0;
    let offset_km = (1.5 * (approx_km / 2.0).min(1.0)).min(EDGE_CLEARANCE_KM);
    let offset_deg = offset_km / 111.0;
    let (perp_lon, perp_lat) = (-dlat / line_len * offset_deg, dlon / line_len * offset_deg);
    let inner = |t: f64| [lon1 + t * dlon, lat1 + t * dlat];
    let (p, q) = (inner(0.1), inner(0.9));
    [1.0, -1.0].iter().any(|side| {
        let (ox, oy) = (perp_lon * side, perp_lat * side);
        !classifier.segment_clear([p[0] + ox, p[1] + oy], [q[0] + ox, q[1] + oy])
    })
}

/// Output format matching the TypeScript sea-graph.json.
pub struct GraphOutput {
    pub node_count: usize,
    pub edge_count: usize,
    pub nodes: Vec<f64>,  // [lon, lat, depth, ...]
    pub edges: Vec<f64>,  // [from, to, weight*10, ...]
}

/// Build the adjacency graph from water leaves.
/// How far a port may reach to find a graph node it can see over open water.
const PORT_LINK_MAX_KM: f64 = 60.0;
/// How many nearby nodes a port links to, when the connector stays in water.
const PORT_LINKS: usize = 6;
/// How many clear links a port weighs before picking: the nearest
/// `PORT_LINKS`, plus the one that crosses the least quay.
const PORT_LINK_CANDIDATES: usize = 24;
/// A port this close to a canal waypoint links to it whatever the land data
/// says: lock chambers are land in the coastline polygons.
const CANAL_LINK_KM: f64 = 1.5;
/// A berth inside a basin closed by breakwaters has no clear straight line
/// out. It then gets one link that hops at most this much land.
const MOLE_HOP_KM: f64 = 0.5;
const MOLE_HOP_SEARCH_KM: f64 = 15.0;

/// Densify every corridor centreline into a chain of nodes no more than this
/// far apart, so the route can join it anywhere.
const CHAIN_STEP_KM: f64 = 0.5;
/// How many graph nodes each chain node links to, and how far it looks. Links
/// are drawn as they are, so they must be clear at drawn width. An end with
/// nothing in reach looks as far as a port does: open water past a corridor's
/// mouth is coarsened into cells whose centres can be kilometres away.
const CHAIN_LINKS: usize = 8;
const CHAIN_LINK_KM: f64 = 3.0;

/// Add each corridor centreline as a chain of nodes with plain-length edges,
/// linked to the cells around it. A* then follows the centreline the corridor
/// file traced instead of cutting corners across the carved band, whose cells
/// on polygon land pay the full coastal penalty. Returns the nodes and edges
/// added.
fn inject_corridor_chains(
    classifier: &LandClassifier,
    flat_nodes: &mut Vec<f64>,
    flat_edges: &mut Vec<f64>,
    clear_neighbours: impl Fn([f64; 2], f64) -> Vec<(u32, [f64; 2])>,
) -> (usize, usize) {
    let (mut nodes_added, mut edges_added) = (0usize, 0usize);
    let mut push_edge = |flat_edges: &mut Vec<f64>, a: usize, b: usize, km: f64| {
        flat_edges.push(a as f64);
        flat_edges.push(b as f64);
        flat_edges.push((km * 10.0).round().max(1.0));
        edges_added += 1;
    };
    for line in classifier.corridor_lines() {
        let mut chain: Vec<(usize, [f64; 2])> = Vec::new();
        for (i, w) in line.windows(2).enumerate() {
            let km = haversine_km(w[0][0], w[0][1], w[1][0], w[1][1]);
            let steps = ((km / CHAIN_STEP_KM).ceil() as usize).max(1);
            let first = if i == 0 { 0 } else { 1 };
            for k in first..=steps {
                let t = k as f64 / steps as f64;
                let p = [w[0][0] + (w[1][0] - w[0][0]) * t, w[0][1] + (w[1][1] - w[0][1]) * t];
                let id = flat_nodes.len() / 3;
                flat_nodes.push((p[0] * 100000.0).round() / 100000.0);
                flat_nodes.push((p[1] * 100000.0).round() / 100000.0);
                flat_nodes.push(1.0);
                nodes_added += 1;
                if let Some(&(prev, q)) = chain.last() {
                    push_edge(flat_edges, prev, id, haversine_km(q[0], q[1], p[0], p[1]));
                }
                chain.push((id, p));
            }
        }
        let last = chain.len().saturating_sub(1);
        for (i, &(id, p)) in chain.iter().enumerate() {
            let mut links = clear_neighbours(p, CHAIN_LINK_KM);
            if links.is_empty() && (i == 0 || i == last) {
                links = clear_neighbours(p, PORT_LINK_MAX_KM);
            }
            for (n, q) in links {
                push_edge(flat_edges, id, n as usize, haversine_km(p[0], p[1], q[0], q[1]));
            }
        }
    }
    (nodes_added, edges_added)
}

/// Depth a lane node carried in place of a cell's quadtree depth in graphs
/// built before lanes had a cost each. Lane nodes now carry `-lane_cost(..)`:
/// any depth at or below zero marks a lane node, and an edge between two
/// lane nodes costs the dearer of their two costs (`graph::Graph`).
pub const LANE_DEPTH: f64 = 0.0;

/// Whether a node depth marks a lane node.
pub fn is_lane_depth(depth: f64) -> bool {
    depth <= LANE_DEPTH
}

/// What a km along an offshore lane stretch costs at most: out at sea a lane
/// is one line through traffic that fans out for kilometres, so it nudges a
/// crossing onto the fleet's track without capturing routes bound elsewhere
/// (a New Orleans to Cozumel route must not ride the Tampa lane in from 120 km).
pub const OFFSHORE_LANE_COST: f64 = 0.8;

/// Passages at or above which a lane pulls hardest: the traffic separation
/// schemes and harbour approaches nearly every cruise ship in the area takes.
const BUSY_LANE_PASSAGES: f64 = 150.0;

/// What a km along a lane costs, against 1 for open water: `router::LANE_COST`
/// for a lane sailed `LANE_MIN_PASSAGES` times, falling on a log scale to
/// `router::BUSY_LANE_COST` at `BUSY_LANE_PASSAGES`. A faint lane is one
/// ship's habit and pulls little; a busy one is where the fleet sails.
pub fn lane_cost(passages: u32) -> f64 {
    let lo = (LANE_MIN_PASSAGES as f64).ln();
    let hi = BUSY_LANE_PASSAGES.ln();
    let t = (((passages.max(1) as f64).ln() - lo) / (hi - lo)).clamp(0.0, 1.0);
    let (faint, busy) = (crate::router::LANE_COST as f64, crate::router::BUSY_LANE_COST as f64);
    faint + (busy - faint) * t
}
/// Lanes fewer ship-days sailed are left out.
pub const LANE_MIN_PASSAGES: u32 = 10;
/// How far apart lane nodes are.
const LANE_STEP_KM: f64 = 1.0;
/// Cell edges with both ends this close to a lane are discounted too, so the
/// route keeps to the lane where its own line hits land.
const LANE_NEAR_KM: f64 = 1.0;
const LANE_NEAR_COST: f64 = 0.8;
/// How many graph nodes each lane node links to, and how far it looks. A lane
/// node with none in reach links to the nearest one it can see within
/// `LANE_FAR_LINK_KM`: offshore cells are kilometres across.
const LANE_LINKS: usize = 4;
const LANE_LINK_KM: f64 = 2.0;
const LANE_FAR_LINK_KM: f64 = 40.0;
/// Lane ends this close to another lane are joined to it.
const LANE_JOIN_KM: f64 = 5.0;

/// Nearest point of a set, for distance-to-lane tests.
#[derive(Clone)]
struct LanePt {
    id: u32,
    p: [f64; 2],
}

impl RTreeObject for LanePt {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        AABB::from_point(self.p)
    }
}

impl rstar::PointDistance for LanePt {
    fn distance_2(&self, q: &[f64; 2]) -> f64 {
        (self.p[0] - q[0]).powi(2) + (self.p[1] - q[1]).powi(2)
    }
}

fn near_lane(tree: &RTree<LanePt>, p: [f64; 2]) -> bool {
    tree.nearest_neighbor(&p)
        .is_some_and(|n| haversine_km(p[0], p[1], n.p[0], n.p[1]) <= LANE_NEAR_KM)
}

/// Make cell edges that run along a lane cheaper. Returns how many changed.
fn discount_lane_edges(nodes: &[GNode], raw_edges: &mut [(u32, u32, f64)], runs: &[crate::lanes::Lane]) -> usize {
    use rayon::prelude::*;
    let pts: Vec<LanePt> = runs.iter().flat_map(|r| r.points.iter()).map(|&p| LanePt { id: 0, p }).collect();
    if pts.is_empty() {
        return 0;
    }
    let tree = RTree::bulk_load(pts);
    let near: Vec<bool> = nodes.par_iter().map(|n| near_lane(&tree, [n.lon, n.lat])).collect();
    let mut changed = 0;
    for e in raw_edges.iter_mut() {
        if near[e.0 as usize] && near[e.1 as usize] {
            e.2 *= LANE_NEAR_COST;
            changed += 1;
        }
    }
    changed
}

/// Make each cell edge cheaper by the AIS traffic along it
/// (`traffic::Traffic::edge_factor`). Returns how many changed.
fn price_by_traffic(nodes: &[GNode], raw_edges: &mut [(u32, u32, f64)], traffic: &crate::traffic::Traffic) -> usize {
    use rayon::prelude::*;
    raw_edges
        .par_iter_mut()
        .map(|e| {
            let (a, b) = (&nodes[e.0 as usize], &nodes[e.1 as usize]);
            let f = traffic.edge_factor([a.lon, a.lat], [b.lon, b.lat]);
            e.2 *= f;
            usize::from(f < 1.0)
        })
        .sum()
}

/// Add each coastal lane stretch as a chain of lane nodes (depth
/// `-lane_cost(passages)`), linked to the cells around it and to the lanes it meets. A link of the chain that crosses land is left out, so the lane only
/// carries the route where its line is water. Returns the nodes and edges added.
fn inject_lane_chains(
    classifier: &LandClassifier,
    lanes: &[crate::lanes::Lane],
    flat_nodes: &mut Vec<f64>,
    flat_edges: &mut Vec<f64>,
    clear_neighbours: impl Fn([f64; 2], f64, usize) -> Vec<(u32, [f64; 2])> + Sync,
) -> (usize, usize) {
    let runs: Vec<&Vec<[f64; 2]>> = lanes.iter().map(|l| &l.points).collect();
    use rayon::prelude::*;
    let first = flat_nodes.len() / 3;
    let mut ids: Vec<Vec<usize>> = Vec::with_capacity(runs.len());
    let mut lane_pts: Vec<LanePt> = Vec::new();
    for lane in lanes {
        let run = &lane.points;
        let cost = lane_cost(lane.passages);
        let depth = -(if lane.offshore { cost.max(OFFSHORE_LANE_COST) } else { cost });
        let mut chain = Vec::with_capacity(run.len());
        for &p in run {
            let id = flat_nodes.len() / 3;
            flat_nodes.push((p[0] * 100000.0).round() / 100000.0);
            flat_nodes.push((p[1] * 100000.0).round() / 100000.0);
            flat_nodes.push(depth);
            lane_pts.push(LanePt { id: id as u32, p });
            chain.push(id);
        }
        ids.push(chain);
    }
    let lane_tree = RTree::bulk_load(lane_pts);
    let at = |id: usize| [flat_nodes[id * 3], flat_nodes[id * 3 + 1]];

    let along: Vec<(usize, usize, f64)> = runs
        .par_iter()
        .zip(ids.par_iter())
        .flat_map_iter(|(run, chain)| {
            run.windows(2)
                .zip(chain.windows(2))
                .filter(|(w, _)| classifier.drawn_segment_clear(w[0], w[1], false, false, 0.0))
                .map(|(w, c)| (c[0], c[1], haversine_km(w[0][0], w[0][1], w[1][0], w[1][1])))
                .collect::<Vec<_>>()
        })
        .collect();

    let ends: Vec<(usize, [f64; 2], usize)> = ids
        .iter()
        .zip(&runs)
        .enumerate()
        .flat_map(|(r, (chain, run))| [(chain[0], run[0], r), (chain[chain.len() - 1], run[run.len() - 1], r)])
        .collect();
    let run_of = |id: usize| ids.partition_point(|c| c[c.len() - 1] < id);
    let joins: Vec<(usize, usize, f64)> = ends
        .par_iter()
        .filter_map(|&(id, p, r)| {
            lane_tree
                .nearest_neighbor_iter(&p)
                .map(|n| (n.id as usize, n.p, haversine_km(p[0], p[1], n.p[0], n.p[1])))
                .take_while(|&(_, _, d)| d <= LANE_JOIN_KM)
                .find(|&(n, q, _)| run_of(n) != r && classifier.drawn_segment_clear(p, q, false, false, 0.0))
                .map(|(n, _, d)| (id, n, d))
        })
        .collect();

    let links: Vec<(usize, usize, f64)> = (first..first + lane_tree.size())
        .into_par_iter()
        .flat_map_iter(|id| {
            let p = at(id);
            let mut near = clear_neighbours(p, LANE_LINK_KM, LANE_LINKS);
            if near.is_empty() {
                near = clear_neighbours(p, LANE_FAR_LINK_KM, 1);
            }
            near.into_iter()
                .map(move |(n, q)| (id, n as usize, haversine_km(p[0], p[1], q[0], q[1])))
        })
        .collect();

    println!("    AIS lanes: {} along, {} joins, {} links to cells", along.len(), joins.len(), links.len());
    let mut edges = 0;
    for (a, b, km) in along.into_iter().chain(joins).chain(links) {
        flat_edges.push(a as f64);
        flat_edges.push(b as f64);
        flat_edges.push((km * 10.0).round().max(1.0));
        edges += 1;
    }
    (lane_tree.size(), edges)
}

/// A port link longer than this is drawn as a chain of nodes `CHAIN_STEP_KM`
/// apart, each linked to the cells it can see, so a route can turn off it as
/// soon as it clears the harbour mouth instead of sailing on to the far node
/// and doubling back.
const PORT_CHAIN_KM: f64 = 1.5;

/// Lay the link from `port` to `node` as a chain and return the edges added.
/// The quay the port sits on is priced on the first link, and the chain's
/// nodes take the far node's depth, so the chain pays the coastal penalty the
/// direct link would have.
#[allow(clippy::too_many_arguments)]
fn chain_port_link(
    classifier: &LandClassifier,
    flat_nodes: &mut Vec<f64>,
    flat_edges: &mut Vec<f64>,
    port_id: usize,
    node_id: usize,
    port: [f64; 2],
    node: [f64; 2],
    land_km: f64,
    clear_neighbours: impl Fn([f64; 2]) -> Vec<(u32, [f64; 2])>,
) -> usize {
    let km = haversine_km(port[0], port[1], node[0], node[1]);
    let depth = flat_nodes[node_id * 3 + 2].max(1.0);
    let steps = ((km / CHAIN_STEP_KM).ceil() as usize).max(1);
    let step_km = km / steps as f64;
    let mut edges = 0;
    let mut push = |flat_edges: &mut Vec<f64>, a: usize, b: usize, w: f64| {
        flat_edges.push(a as f64);
        flat_edges.push(b as f64);
        flat_edges.push((w * 10.0).round().max(1.0));
        edges += 1;
    };
    let mut prev = port_id;
    for k in 1..steps {
        let t = k as f64 / steps as f64;
        let p = [port[0] + (node[0] - port[0]) * t, port[1] + (node[1] - port[1]) * t];
        let id = flat_nodes.len() / 3;
        flat_nodes.push((p[0] * 100000.0).round() / 100000.0);
        flat_nodes.push((p[1] * 100000.0).round() / 100000.0);
        flat_nodes.push(depth);
        let quay = if prev == port_id { crate::router::QUAY_COST * land_km } else { 0.0 };
        push(flat_edges, prev, id, step_km + quay);
        if !classifier.is_land_precise(p[0], p[1]) {
            for (n, q) in clear_neighbours(p) {
                push(flat_edges, id, n as usize, haversine_km(p[0], p[1], q[0], q[1]));
            }
        }
        prev = id;
    }
    let quay = if prev == port_id { crate::router::QUAY_COST * land_km } else { 0.0 };
    push(flat_edges, prev, node_id, step_km + quay);
    edges
}

/// True if the straight line from a port to a water node stays in water once
/// it has left the quay the port sits on. The same test the router uses, so a
/// link that exists in the graph is one the router will actually accept.
fn port_connector_clear(
    classifier: &LandClassifier,
    port: [f64; 2],
    node: [f64; 2],
) -> bool {
    classifier.drawn_segment_clear(port, node, true, false, crate::router::BERTH_KM)
}

pub fn build_graph(
    leaves: &[WaterLeaf],
    classifier: &LandClassifier,
    ports: &[crate::audit::Port],
    lanes: &[crate::lanes::Lane],
    traffic: Option<&crate::traffic::Traffic>,
) -> GraphOutput {
    let t0 = Instant::now();

    let deepest = leaves.iter().map(|l| l.depth).max().unwrap_or(0);
    let nodes: Vec<GNode> = {
        use rayon::prelude::*;
        leaves.par_iter().map(|l| {
            let (lon, lat) = ((l.min_lon + l.max_lon) / 2.0, (l.min_lat + l.max_lat) / 2.0);
            let depth = if classifier.carved_only(lon, lat) { deepest } else { l.depth };
            GNode { lon, lat, depth }
        }).collect()
    };

    println!("  {} water nodes", nodes.len());

    // Build R-tree for spatial adjacency lookup
    println!("  Building spatial index for adjacency...");
    let entries: Vec<CellEntry> = leaves.iter().enumerate().map(|(i, l)| CellEntry {
        id: i as u32,
        min_lon: l.min_lon,
        min_lat: l.min_lat,
        max_lon: l.max_lon,
        max_lat: l.max_lat,
    }).collect();
    let tree = RTree::bulk_load(entries);

    // Find edges
    println!("  Finding adjacent cells...");
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicU64, Ordering};
    let crossings = AtomicU64::new(0);
    let mut raw_edges: Vec<(u32, u32, f64)> = (0..leaves.len())
        .into_par_iter()
        .flat_map_iter(|i| {
            let leaf = &leaves[i];
            let eps = ((leaf.max_lon - leaf.min_lon) * 0.01).max(0.0001);
            let search_env = AABB::from_corners(
                [leaf.min_lon - eps, leaf.min_lat - eps],
                [leaf.max_lon + eps, leaf.max_lat + eps],
            );
            let mut out = Vec::new();
            for entry in tree.locate_in_envelope_intersecting(&search_env) {
                let j = entry.id as usize;
                if j <= i || !cells_adjacent(&leaves[i], &leaves[j]) { continue; }
                let (n1, n2) = (&nodes[i], &nodes[j]);
                if edge_crosses_land(n1.lon, n1.lat, n2.lon, n2.lat, classifier) {
                    crossings.fetch_add(1, Ordering::Relaxed);
                    continue;
                }
                out.push((i as u32, j as u32, haversine_km(n1.lon, n1.lat, n2.lon, n2.lat)));
            }
            out.into_iter()
        })
        .collect();
    let land_crossings = crossings.into_inner();

    if land_crossings > 0 {
        println!("  Removed {} edges crossing land", land_crossings);
    }

    println!(
        "  Base graph: {} nodes, {} edges in {:.1}s",
        nodes.len(), raw_edges.len(),
        t0.elapsed().as_secs_f64()
    );

    // ── Stitch the antimeridian (±180°) ──
    // The quadtree spans lon [-180, 180]; cells touching the +180 edge and
    // cells touching the -180 edge never overlap in longitude, so the normal
    // adjacency pass never links them. Without this, the Pacific graph is
    // severed down the dateline and routes (e.g. Australia → San Francisco)
    // are forced the long way around the globe. Here we connect every
    // east-seam cell to each lat-overlapping west-seam cell whose wrapped
    // edge stays in water.
    println!("  Stitching antimeridian seam...");
    let seam_eps = 1e-6;
    let east_seam: Vec<usize> = (0..leaves.len())
        .filter(|&i| leaves[i].max_lon >= 180.0 - seam_eps)
        .collect();
    let west_seam: Vec<usize> = (0..leaves.len())
        .filter(|&i| leaves[i].min_lon <= -180.0 + seam_eps)
        .collect();
    let mut seam_edges_added = 0usize;

    for &i in &east_seam {
        let e = &leaves[i];
        for &j in &west_seam {
            let w = &leaves[j];
            // Latitude bands must overlap to be neighbours across the seam.
            if e.min_lat >= w.max_lat || w.min_lat >= e.max_lat { continue; }

            let n1 = &nodes[i];
            let n2 = &nodes[j];
            // Shift the west node +360° so the pair is contiguous east of +180,
            // letting the planar land-sampler walk the short way over the seam.
            let n2_lon_adj = n2.lon + 360.0;
            if edge_crosses_land(n1.lon, n1.lat, n2_lon_adj, n2.lat, classifier) {
                continue;
            }

            let dist = haversine_km(n1.lon, n1.lat, n2.lon, n2.lat);
            raw_edges.push((i as u32, j as u32, dist));
            seam_edges_added += 1;
        }
    }

    println!(
        "  Seam: {} east + {} west cells, {} edges added",
        east_seam.len(), west_seam.len(), seam_edges_added
    );

    // ── Reconnect isolated water bodies ──
    // The coastal buffer in `edge_crosses_land` rejects any cell-to-cell edge
    // running within ~1.5km of land. Around a small isolated island (e.g.
    // Bermuda) this severs every link between the island's near-shore water
    // cells and the open-ocean grid, so they form their own tiny connected
    // component. The graph loader only indexes the largest component for
    // nearest-node lookup, so those island cells become invisible and any port
    // there snaps to a far-offshore mainland node (Bermuda snapped ~540km out).
    // Bridge each non-main component back to the main one with the shortest
    // straight link that stays in open water — lakes stay isolated because
    // their only bridges would cross land.
    println!("  Reconnecting isolated components...");
    reconnect_islands(&nodes, &mut raw_edges, classifier);

    if let Some(traffic) = traffic {
        let priced = price_by_traffic(&nodes, &mut raw_edges, traffic);
        println!("  AIS traffic: {} cells, {} cell edges priced by the ships along them", traffic.len(), priced);
    }

    let lane_runs = crate::lanes::coastal_runs(classifier, lanes, LANE_STEP_KM);
    let discounted = discount_lane_edges(&nodes, &mut raw_edges, &lane_runs);
    println!(
        "  AIS lanes: {} lanes, {} coastal stretches, {} cell edges along them discounted",
        lanes.len(), lane_runs.len(), discounted
    );

    // Pack into flat arrays
    let mut flat_nodes = Vec::with_capacity(nodes.len() * 3);
    for n in &nodes {
        flat_nodes.push((n.lon * 100000.0).round() / 100000.0);
        flat_nodes.push((n.lat * 100000.0).round() / 100000.0);
        flat_nodes.push(n.depth as f64);
    }

    let mut flat_edges = Vec::with_capacity(raw_edges.len() * 3);
    for (from, to, weight) in &raw_edges {
        flat_edges.push(*from as f64);
        flat_edges.push(*to as f64);
        flat_edges.push((*weight * 10.0).round());
    }

    // ── Inject canal waypoints ──
    println!("  Injecting canal waypoints...");
    let mut canal_nodes_added = 0usize;
    let mut canal_edges_added = 0usize;

    // Build a simple spatial lookup for existing nodes to connect canal ends
    use rstar::PointDistance;

    #[derive(Clone)]
    struct NodePt { id: u32, lon: f64, lat: f64 }
    impl RTreeObject for NodePt {
        type Envelope = AABB<[f64; 2]>;
        fn envelope(&self) -> Self::Envelope { AABB::from_point([self.lon, self.lat]) }
    }
    impl PointDistance for NodePt {
        fn distance_2(&self, point: &[f64; 2]) -> f64 {
            let dx = self.lon - point[0];
            let dy = self.lat - point[1];
            dx * dx + dy * dy
        }
    }

    let node_pts: Vec<NodePt> = nodes.iter().enumerate().map(|(i, n)| NodePt {
        id: i as u32, lon: n.lon, lat: n.lat
    }).collect();
    let node_tree = RTree::bulk_load(node_pts);
    let mut canal_pts: Vec<(usize, [f64; 2])> = Vec::new();

    for canal in crate::canals::CANALS {
        let wp = canal.waypoints;
        if wp.len() < 2 { continue; }

        let _base_id = flat_nodes.len() / 3;
        let mut canal_ids: Vec<usize> = Vec::new();

        // Add canal waypoints as new nodes (depth 1 = open ocean, no penalty)
        for pt in wp {
            let id = flat_nodes.len() / 3;
            flat_nodes.push((pt[0] * 100000.0).round() / 100000.0);
            flat_nodes.push((pt[1] * 100000.0).round() / 100000.0);
            flat_nodes.push(1.0); // depth 1 = treated as open ocean
            canal_ids.push(id);
            canal_pts.push((id, *pt));
            canal_nodes_added += 1;
        }

        // Chain canal waypoints together
        for i in 0..canal_ids.len() - 1 {
            let a = canal_ids[i];
            let b = canal_ids[i + 1];
            let dist = haversine_km(wp[i][0], wp[i][1], wp[i + 1][0], wp[i + 1][1]);
            flat_edges.push(a as f64);
            flat_edges.push(b as f64);
            flat_edges.push((dist * 10.0).round());
            canal_edges_added += 1;
        }

        // Connect first and last canal waypoints to nearest existing graph nodes
        for &canal_idx in &[0, wp.len() - 1] {
            let pt = wp[canal_idx];
            let canal_id = canal_ids[canal_idx];

            // Find k nearest existing nodes and connect to them
            let nearest: Vec<_> = node_tree.nearest_neighbor_iter(&[pt[0], pt[1]])
                .take(5)
                .collect();

            for nn in nearest {
                let dist = haversine_km(pt[0], pt[1], nn.lon, nn.lat);
                if dist < 100.0 { // only connect if within 100km
                    flat_edges.push(canal_id as f64);
                    flat_edges.push(nn.id as f64);
                    flat_edges.push((dist * 10.0).round());
                    canal_edges_added += 1;
                }
            }
        }

        println!("    {} — {} waypoints injected", canal.name, wp.len());
    }

    let (chain_nodes, chain_edges) = inject_corridor_chains(
        classifier,
        &mut flat_nodes,
        &mut flat_edges,
        |p: [f64; 2], reach: f64| node_tree
            .nearest_neighbor_iter(&p)
            .map(|n| (n.id, [n.lon, n.lat]))
            .take_while(|&(_, q)| haversine_km(p[0], p[1], q[0], q[1]) <= reach)
            .filter(|&(_, q)| classifier.drawn_segment_clear(p, q, false, false, 0.0))
            .take(CHAIN_LINKS)
            .collect(),
    );
    println!("    corridor centrelines: {} nodes, {} edges", chain_nodes, chain_edges);

    let (lane_nodes, lane_edges) = inject_lane_chains(
        classifier,
        &lane_runs,
        &mut flat_nodes,
        &mut flat_edges,
        |p: [f64; 2], reach: f64, k: usize| node_tree
            .nearest_neighbor_iter(&p)
            .map(|n| (n.id, [n.lon, n.lat]))
            .take_while(|&(_, q)| haversine_km(p[0], p[1], q[0], q[1]) <= reach)
            .take(64)
            .filter(|&(_, q)| classifier.drawn_segment_clear(p, q, false, false, 0.0))
            .take(k)
            .collect(),
    );
    println!("    AIS lanes: {} nodes, {} edges", lane_nodes, lane_edges);

    // ── Inject port nodes ──
    //
    // A quadtree node sits at the centre of a ~430m × 305m cell, so even a
    // perfectly resolved harbour leaves a port 0.5–2km from the nearest node.
    // The router hides that when it can draw a clean connector, but the graph
    // is honest about it only if the port is a node itself. Adding one per port
    // also gives isolated ports (fjord heads, river berths) a real attachment
    // point rather than the nearest thing the R-tree happened to find.
    println!("  Injecting port nodes...");
    let mut port_nodes_added = 0usize;
    let mut port_edges_added = 0usize;
    let mut unlinked: Vec<&str> = Vec::new();
    let mut port_ids: Vec<(usize, &str)> = Vec::new();

    // Rebuild the lookup so ports can also attach to canal and corridor nodes.
    let all_pts: Vec<NodePt> = (0..flat_nodes.len() / 3)
        .map(|i| NodePt {
            id: i as u32,
            lon: flat_nodes[i * 3],
            lat: flat_nodes[i * 3 + 1],
        })
        .collect();
    let all_tree = RTree::bulk_load(all_pts);

    for port in ports {
        let pt = [port.lon, port.lat];
        let port_id = flat_nodes.len() / 3;

        let candidates: Vec<(u32, f64, f64)> = all_tree
            .nearest_neighbor_iter(&[pt[0], pt[1]])
            .map(|nn| (nn.id, haversine_km(pt[0], pt[1], nn.lon, nn.lat), [nn.lon, nn.lat]))
            .take_while(|&(_, dist, _)| dist <= PORT_LINK_MAX_KM)
            .filter(|&(_, _, node)| port_connector_clear(classifier, pt, node))
            .take(PORT_LINK_CANDIDATES)
            .map(|(id, dist, node)| (id, dist, classifier.land_km(pt, node)))
            .collect();
        let driest = candidates
            .iter()
            .enumerate()
            .min_by(|a, b| (a.1 .2, a.1 .1).partial_cmp(&(b.1 .2, b.1 .1)).unwrap_or(std::cmp::Ordering::Equal))
            .map(|(i, _)| i);
        let mut links = 0usize;
        let canal = canal_pts
            .iter()
            .map(|&(id, wp)| (id, haversine_km(pt[0], pt[1], wp[0], wp[1])))
            .filter(|&(id, dist)| dist <= CANAL_LINK_KM && !candidates.iter().any(|c| c.0 as usize == id))
            .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        if let Some((id, dist)) = canal {
            flat_edges.push(port_id as f64);
            flat_edges.push(id as f64);
            flat_edges.push((dist * 10.0).round().max(1.0));
            port_edges_added += 1;
            links += 1;
        }
        let mut long_links: Vec<(u32, f64)> = Vec::new();
        for (i, &(id, dist, land)) in candidates.iter().enumerate() {
            if i >= PORT_LINKS && Some(i) != driest { continue; }
            links += 1;
            if dist > PORT_CHAIN_KM {
                long_links.push((id, land));
                continue;
            }
            flat_edges.push(port_id as f64);
            flat_edges.push(id as f64);
            flat_edges.push(((dist + crate::router::QUAY_COST * land) * 10.0).round().max(1.0));
            port_edges_added += 1;
        }

        if links == 0 {
            let hop = all_tree
                .nearest_neighbor_iter(&[pt[0], pt[1]])
                .map(|nn| (nn.id, haversine_km(pt[0], pt[1], nn.lon, nn.lat), [nn.lon, nn.lat]))
                .take_while(|&(_, dist, _)| dist <= MOLE_HOP_SEARCH_KM)
                .map(|(id, dist, node)| (id, dist, classifier.land_km(pt, node)))
                .filter(|&(_, _, land)| land <= MOLE_HOP_KM)
                .min_by(|a, b| (a.2, a.1).partial_cmp(&(b.2, b.1)).unwrap_or(std::cmp::Ordering::Equal))
                .map(|(id, dist, _)| (id, dist));
            if let Some((id, dist)) = hop {
                flat_edges.push(port_id as f64);
                flat_edges.push(id as f64);
                flat_edges.push((dist * 10.0).round().max(1.0));
                port_edges_added += 1;
                links = 1;
            }
        }

        if links == 0 {
            // No water in sight. Adding an orphan node would only give the
            // router a dead end to snap to, so leave the port out and report it.
            unlinked.push(&port.name);
            continue;
        }

        flat_nodes.push((pt[0] * 100000.0).round() / 100000.0);
        flat_nodes.push((pt[1] * 100000.0).round() / 100000.0);
        flat_nodes.push(1.0); // depth 1 — a berth is not a coastal-penalty cell
        port_nodes_added += 1;
        port_ids.push((port_id, port.name.as_str()));
        for (id, land) in long_links {
            let node = [flat_nodes[id as usize * 3], flat_nodes[id as usize * 3 + 1]];
            port_edges_added += chain_port_link(classifier, &mut flat_nodes, &mut flat_edges, port_id, id as usize, pt, node, land, |p| {
                all_tree
                    .nearest_neighbor_iter(&p)
                    .map(|n| (n.id, [n.lon, n.lat]))
                    .take_while(|&(_, q)| haversine_km(p[0], p[1], q[0], q[1]) <= CHAIN_LINK_KM)
                    .take(64)
                    .filter(|&(_, q)| classifier.drawn_segment_clear(p, q, false, false, 0.0))
                    .take(CHAIN_LINKS)
                    .collect()
            });
        }
    }

    println!(
        "    {} port nodes, {} links ({} ports had no reachable water)",
        port_nodes_added, port_edges_added, unlinked.len()
    );
    if !unlinked.is_empty() {
        println!("    unlinked: {}", unlinked.join(", "));
    }

    let stranded = link_stranded_ports(&flat_nodes, &mut flat_edges, &port_ids, classifier, |p, k| {
        all_tree.nearest_neighbor_iter(&p).take(k).map(|n| (n.id, [n.lon, n.lat])).collect()
    });
    if !stranded.is_empty() {
        println!("    still off the main graph: {}", stranded.join(", "));
    }

    let total_nodes = flat_nodes.len() / 3;
    let total_edges = flat_edges.len() / 3;

    println!(
        "  Graph: {} nodes (+{} canal, +{} port), {} edges (+{} canal, +{} port) in {:.1}s",
        total_nodes, canal_nodes_added, port_nodes_added,
        total_edges, canal_edges_added, port_edges_added,
        t0.elapsed().as_secs_f64()
    );

    GraphOutput {
        node_count: total_nodes,
        edge_count: total_edges,
        nodes: flat_nodes,
        edges: flat_edges,
    }
}

// ── Isolated-component reconnection ───────────────────────────────────────────

/// Union-find with path compression.
fn uf_find(parent: &mut [u32], x: u32) -> u32 {
    let mut root = x;
    while parent[root as usize] != root {
        root = parent[root as usize];
    }
    let mut cur = x;
    while parent[cur as usize] != root {
        let next = parent[cur as usize];
        parent[cur as usize] = root;
        cur = next;
    }
    root
}

fn uf_union(parent: &mut [u32], a: u32, b: u32) {
    let ra = uf_find(parent, a);
    let rb = uf_find(parent, b);
    if ra != rb {
        parent[ra as usize] = rb;
    }
}

/// Find the connected components of the cell graph and bridge every non-main
/// component to the main one via the shortest open-water link found among its
/// nodes. Bridge edges are appended to `raw_edges`.
fn reconnect_islands(
    nodes: &[GNode],
    raw_edges: &mut Vec<(u32, u32, f64)>,
    classifier: &LandClassifier,
) {
    use rstar::PointDistance;

    let t0 = Instant::now();
    let n = nodes.len();
    if n == 0 {
        return;
    }

    // Build components from the current edge set.
    let mut parent: Vec<u32> = (0..n as u32).collect();
    for &(a, b, _) in raw_edges.iter() {
        uf_union(&mut parent, a, b);
    }
    let mut root_of = vec![0u32; n];
    for i in 0..n {
        root_of[i] = uf_find(&mut parent, i as u32);
    }
    let mut size = vec![0u32; n];
    for i in 0..n {
        size[root_of[i] as usize] += 1;
    }
    let main_root = (0..n).max_by_key(|&r| size[r]).map(|r| r as u32).unwrap();

    // Spatial index over main-component nodes for nearest-node bridge search.
    #[derive(Clone)]
    struct MainNode {
        id: u32,
        lon: f64,
        lat: f64,
    }
    impl RTreeObject for MainNode {
        type Envelope = AABB<[f64; 2]>;
        fn envelope(&self) -> Self::Envelope {
            AABB::from_point([self.lon, self.lat])
        }
    }
    impl PointDistance for MainNode {
        fn distance_2(&self, p: &[f64; 2]) -> f64 {
            let dx = self.lon - p[0];
            let dy = self.lat - p[1];
            dx * dx + dy * dy
        }
    }

    let main_pts: Vec<MainNode> = (0..n)
        .filter(|&i| root_of[i] == main_root)
        .map(|i| MainNode { id: i as u32, lon: nodes[i].lon, lat: nodes[i].lat })
        .collect();
    if main_pts.is_empty() {
        return;
    }
    let main_tree = RTree::bulk_load(main_pts);

    // Open-water cap: bridges longer than this are almost certainly spanning a
    // genuinely separate sea, not reconnecting a severed island. The land check
    // is the real correctness guard; this just bounds pathological links.
    const MAX_BRIDGE_KM: f64 = 3000.0;
    const HARBOUR_KM: f64 = 5.0;
    const HARBOUR_CANDIDATES: usize = 64;
    // Per non-main component, keep the shortest clear bridge: (dist, island, main).
    let mut best: HashMap<u32, (f64, u32, u32)> = HashMap::new();
    for i in 0..n {
        let r = root_of[i];
        if r == main_root {
            continue;
        }
        let from = [nodes[i].lon, nodes[i].lat];
        for (k, m) in main_tree.nearest_neighbor_iter(&from).take(HARBOUR_CANDIDATES).enumerate() {
            let d = haversine_km(from[0], from[1], m.lon, m.lat);
            if d > MAX_BRIDGE_KM || (k >= 6 && d > HARBOUR_KM) {
                break;
            }
            if !classifier.segment_clear(from, [m.lon, m.lat]) {
                continue;
            }
            let e = best.entry(r).or_insert((f64::INFINITY, 0, 0));
            if d < e.0 {
                *e = (d, i as u32, m.id);
            }
            break; // nearest-first: first clear hit is this node's shortest bridge
        }
    }

    let mut bridges = 0usize;
    for (_root, (d, island, main_id)) in best.iter() {
        raw_edges.push((*island, *main_id, *d));
        bridges += 1;
    }

    println!(
        "  Reconnected {} isolated components in {:.1}s",
        bridges,
        t0.elapsed().as_secs_f64()
    );
}

/// How far a stranded port's water looks for a main-graph node it can see.
const STRANDED_CLEAR_KM: f64 = 5.0;
const STRANDED_CANDIDATES: usize = 256;
/// Stranded components bigger than this are seas of their own, not harbours.
const STRANDED_MAX_NODES: usize = 5000;

/// Join every port whose node ended up in a component other than the main one
/// (a harbour basin cut off by piers, a river whose mouth the cells miss).
/// Each such component gets its shortest clear link to the main graph within
/// `STRANDED_CLEAR_KM`; failing that, the link that hops the least land up to
/// `MOLE_HOP_KM`, priced like a port link over a quay. Returns the ports left
/// stranded.
fn link_stranded_ports<'a>(
    flat_nodes: &[f64],
    flat_edges: &mut Vec<f64>,
    port_ids: &[(usize, &'a str)],
    classifier: &LandClassifier,
    nearest: impl Fn([f64; 2], usize) -> Vec<(u32, [f64; 2])>,
) -> Vec<&'a str> {
    let n = flat_nodes.len() / 3;
    let mut parent: Vec<u32> = (0..n as u32).collect();
    for e in flat_edges.chunks_exact(3) {
        uf_union(&mut parent, e[0] as u32, e[1] as u32);
    }
    let root: Vec<u32> = (0..n as u32).map(|i| uf_find(&mut parent, i)).collect();
    let mut size: HashMap<u32, usize> = HashMap::new();
    for &r in &root {
        *size.entry(r).or_insert(0) += 1;
    }
    let Some(main_root) = size.iter().max_by_key(|e| *e.1).map(|e| *e.0) else {
        return Vec::new();
    };

    let mut members: HashMap<u32, Vec<usize>> = HashMap::new();
    for &(id, _) in port_ids {
        let r = root[id];
        if r != main_root && size[&r] <= STRANDED_MAX_NODES {
            members.insert(r, Vec::new());
        }
    }
    for (i, r) in root.iter().enumerate() {
        if let Some(m) = members.get_mut(r) {
            m.push(i);
        }
    }
    let is_port: HashSet<usize> = port_ids.iter().map(|&(id, _)| id).collect();
    let at = |i: usize| [flat_nodes[i * 3], flat_nodes[i * 3 + 1]];

    let mut joined: HashSet<u32> = HashSet::new();
    for (&r, nodes) in &members {
        let mut clear: Option<(f64, usize, u32)> = None;
        let mut hop: Option<(f64, f64, usize, u32)> = None;
        for &i in nodes {
            let p = at(i);
            for (m, q) in nearest(p, STRANDED_CANDIDATES) {
                if root[m as usize] != main_root {
                    continue;
                }
                let d = haversine_km(p[0], p[1], q[0], q[1]);
                if d > MOLE_HOP_SEARCH_KM {
                    break;
                }
                if d <= STRANDED_CLEAR_KM
                    && clear.is_none_or(|c| d < c.0)
                    && classifier.drawn_segment_clear(p, q, is_port.contains(&i), false, crate::router::BERTH_KM)
                {
                    clear = Some((d, i, m));
                }
                if clear.is_none() {
                    let land = classifier.land_km(p, q);
                    if land <= MOLE_HOP_KM && hop.is_none_or(|h| (land, d) < (h.0, h.1)) {
                        hop = Some((land, d, i, m));
                    }
                }
            }
        }
        let link = clear.or(hop.map(|(land, d, i, m)| (d + crate::router::QUAY_COST * land, i, m)));
        if let Some((w, i, m)) = link {
            flat_edges.push(i as f64);
            flat_edges.push(m as f64);
            flat_edges.push((w * 10.0).round().max(1.0));
            joined.insert(r);
        }
    }
    println!("    {} stranded port components joined to the main graph", joined.len());
    port_ids
        .iter()
        .filter(|&&(id, _)| root[id] != main_root && !joined.contains(&root[id]))
        .map(|&(_, name)| name)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn temp_file(name: &str, contents: &str) -> String {
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut path = std::env::temp_dir().join(format!("marlin-gb-{}-{}", std::process::id(), call));
        fs::create_dir_all(&path).unwrap();
        path.push(name);
        fs::write(&path, contents).unwrap();
        let _ = fs::remove_file(format!("{}.raster", path.to_str().unwrap()));
        path.to_str().unwrap().to_string()
    }

    fn all_water() -> LandClassifier {
        let p = temp_file("gb_test_water.geojson.json", r#"{"features":[]}"#);
        LandClassifier::load(&p).unwrap()
    }

    fn gnode(lon: f64, lat: f64) -> GNode {
        GNode { lon, lat, depth: 1 }
    }

    #[test]
    fn bridges_isolated_island_to_main_component() {
        // Nodes 0,1,2 form the main component; node 3 is an isolated island cell
        // sitting in open water near the main component, with no edges.
        let nodes = vec![
            gnode(-61.0, 36.0),
            gnode(-60.0, 36.0),
            gnode(-60.0, 35.0),
            gnode(-61.0, 35.0),
        ];
        let mut raw_edges = vec![(0u32, 1u32, 90.0), (1, 2, 90.0), (0, 2, 120.0)];

        reconnect_islands(&nodes, &mut raw_edges, &all_water());

        let touches_island = raw_edges.iter().any(|&(a, b, _)| a == 3 || b == 3);
        assert!(touches_island, "isolated island node 3 should be bridged into the graph");
    }

    #[test]
    fn bridge_is_not_built_across_a_thin_neck() {
        let neck = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-60.501,30.0],[-60.499,30.0],[-60.499,40.0],[-60.501,40.0],[-60.501,30.0]]]}}]}"#;
        let p = temp_file("gb_test_neck.geojson.json", neck);
        let classifier = LandClassifier::load(&p).unwrap();
        let nodes = vec![gnode(-61.0, 35.0), gnode(-61.0, 35.1), gnode(-60.0, 35.0)];
        let mut raw_edges = vec![(0u32, 1u32, 11.0)];
        reconnect_islands(&nodes, &mut raw_edges, &classifier);
        assert!(!raw_edges.iter().any(|&(a, b, _)| a == 2 || b == 2),
            "the only bridge would cross a 200m neck the old 2km sampling stepped over");
    }

    #[test]
    fn a_basin_behind_a_pier_bridges_past_its_nearest_nodes() {
        let pier = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-59.991,29.98],[-59.99,29.98],[-59.99,30.02],[-59.991,30.02],[-59.991,29.98]]]}}]}"#;
        let p = temp_file("gb_test_pier.geojson.json", pier);
        let classifier = LandClassifier::load(&p).unwrap();
        let mut nodes = vec![gnode(-60.0, 30.0)];
        let mut raw_edges = Vec::new();
        for i in 0..8u32 {
            nodes.push(gnode(-59.98, 29.996 + 0.001 * i as f64));
            if i > 0 {
                raw_edges.push((i, i + 1, 0.1));
            }
        }
        nodes.push(gnode(-60.0, 30.03));
        raw_edges.push((8, 9, 3.0));
        reconnect_islands(&nodes, &mut raw_edges, &classifier);
        assert!(raw_edges.iter().any(|&(a, b, _)| (a, b) == (0, 9)),
            "the basin should bridge to the clear node 3km north, past eight blocked ones");
    }

    /// Main graph east of a wall at lon 10.03, a port and its basin node west
    /// of it. Returns the ports left stranded and the edges added.
    fn strand_behind_wall(wall_km: f64) -> (Vec<&'static str>, Vec<f64>) {
        let w = wall_km / 111.0 / 10.0f64.to_radians().cos();
        let wall = format!(
            r#"{{"features":[{{"geometry":{{"type":"Polygon","coordinates":
            [[[10.03,9.9],[{e},9.9],[{e},10.1],[10.03,10.1],[10.03,9.9]]]}}}}]}}"#,
            e = 10.03 + w
        );
        let p = temp_file("gb_test_wall.geojson.json", &wall);
        let classifier = LandClassifier::load(&p).unwrap();
        let pts = [[10.06, 10.0], [10.06, 10.01], [10.07, 10.0], [10.0, 10.0], [10.005, 10.0]];
        let flat_nodes: Vec<f64> = pts.iter().flat_map(|p| [p[0], p[1], 1.0]).collect();
        let mut flat_edges = vec![0.0, 1.0, 10.0, 1.0, 2.0, 10.0, 3.0, 4.0, 5.0];
        let before = flat_edges.len();
        let nearest = |p: [f64; 2], k: usize| {
            let mut all: Vec<(u32, [f64; 2])> = pts.iter().enumerate().take(3).map(|(i, q)| (i as u32, *q)).collect();
            all.sort_by(|a, b| haversine_km(p[0], p[1], a.1[0], a.1[1]).total_cmp(&haversine_km(p[0], p[1], b.1[0], b.1[1])));
            all.truncate(k);
            all
        };
        let stranded = link_stranded_ports(&flat_nodes, &mut flat_edges, &[(3, "Basin")], &classifier, nearest);
        (stranded, flat_edges[before..].to_vec())
    }

    #[test]
    fn a_stranded_port_hops_a_thin_wall_at_quay_cost() {
        let (stranded, added) = strand_behind_wall(0.1);
        assert!(stranded.is_empty());
        assert_eq!(added.len(), 3, "one link from the basin to the main graph");
        let km = haversine_km(10.005, 10.0, 10.06, 10.0);
        assert!(added[2] > (km + 0.5) * 10.0, "the hop pays for the wall it crosses");
    }

    #[test]
    fn a_wall_wider_than_a_mole_leaves_the_port_stranded() {
        let (stranded, added) = strand_behind_wall(1.0);
        assert_eq!(stranded, vec!["Basin"]);
        assert!(added.is_empty());
    }

    #[test]
    fn edges_survive_in_a_strait_narrower_than_a_kilometre() {
        let banks = r#"{"features":[
            {"geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[1.0,0.0],[1.0,0.497],[0.0,0.497],[0.0,0.0]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[0.0,0.503],[1.0,0.503],[1.0,1.0],[0.0,1.0],[0.0,0.503]]]}}
        ]}"#;
        let p = temp_file("gb_test_strait.geojson.json", banks);
        let c = LandClassifier::load(&p).unwrap();
        assert!(!edge_crosses_land(0.5, 0.5, 0.5055, 0.5, &c),
            "a 670m strait keeps the edge down its middle");
        assert!(edge_crosses_land(0.5, 0.498, 0.5055, 0.498, &c),
            "an edge 150m off the bank is still pruned");
        assert!(edge_crosses_land(0.5, 0.49, 0.5, 0.51, &c), "an edge across the bank is pruned");
    }

    #[test]
    fn port_link_cannot_cross_a_mole() {
        let quay_and_mole = r#"{"features":[
            {"geometry":{"type":"Polygon","coordinates":[[[10.0,10.0],[10.002,10.0],[10.002,10.5],[10.0,10.5],[10.0,10.0]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[10.01,10.0],[10.011,10.0],[10.011,10.5],[10.01,10.5],[10.01,10.0]]]}}
        ]}"#;
        let p = temp_file("gb_test_mole.geojson.json", quay_and_mole);
        let c = LandClassifier::load(&p).unwrap();
        let port = [10.0015, 10.25];
        assert!(port_connector_clear(&c, port, [10.006, 10.25]));
        assert!(!port_connector_clear(&c, port, [10.03, 10.25]),
            "a 110m mole 0.9km out, which 500m sampling stepped over");
    }

    #[test]
    fn a_port_at_the_locks_links_to_the_canal() {
        let isthmus = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-80.2,8.7],[-79.3,8.7],[-79.3,9.5],[-80.2,9.5],[-80.2,8.7]]]}}]}"#;
        let p = temp_file("gb_test_isthmus.geojson.json", isthmus);
        let c = LandClassifier::load(&p).unwrap();
        let gatun = crate::audit::Port {
            name: "Panama Canal".into(),
            country: "PA".into(),
            lat: 9.27397,
            lon: -79.9231,
            days: 1,
        };
        let out = build_graph(&[], &c, &[gatun], &[], None);
        let port_id = out.node_count as f64 - 1.0;
        let linked: Vec<[f64; 2]> = out.edges.chunks_exact(3)
            .filter(|e| e[0] == port_id)
            .map(|e| [out.nodes[e[1] as usize * 3], out.nodes[e[1] as usize * 3 + 1]])
            .collect();
        assert!(linked.contains(&[-79.9136, 9.28]),
            "the port links to the Gatun Locks waypoint, not via the Atlantic entrance");
    }

    #[test]
    fn a_port_link_across_the_quay_costs_more_than_one_off_its_end() {
        let quay = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[10.0,10.0],[10.02,10.0],[10.02,10.008],[10.0,10.008],[10.0,10.0]]]}}]}"#;
        let p = temp_file("gb_test_quay.geojson.json", quay);
        let c = LandClassifier::load(&p).unwrap();
        let cell = |lon: f64, lat: f64| WaterLeaf {
            min_lon: lon - 0.001, min_lat: lat - 0.001, max_lon: lon + 0.001, max_lat: lat + 0.001, depth: 16,
        };
        let across = [10.01, 9.995];
        let off_the_end = [10.01, 10.02];
        let berth = crate::audit::Port { name: "Pier".into(), country: "XX".into(), lat: 10.0075, lon: 10.01, days: 1 };
        let out = build_graph(&[cell(across[0], across[1]), cell(off_the_end[0], off_the_end[1])], &c, &[berth], &[], None);
        let port_id = out.node_count as f64 - 1.0;
        let weight_to = |node: [f64; 2]| out.edges.chunks_exact(3)
            .find(|e| e[0] == port_id
                && (out.nodes[e[1] as usize * 3] - node[0]).abs() < 1e-6
                && (out.nodes[e[1] as usize * 3 + 1] - node[1]).abs() < 1e-6)
            .map(|e| e[2])
            .expect("linked");
        assert!(weight_to(off_the_end) < weight_to(across),
            "0.8km across the quay must cost more than the 1.4km link that leaves it after 50m");
    }

    #[test]
    fn a_river_port_reaches_the_sea_along_the_centreline() {
        let block = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[20.0,20.0],[21.0,20.0],[21.0,21.0],[20.0,21.0],[20.0,20.0]]]}}]}"#;
        let river = r#"{"features":[{"properties":{"name":"river","halfWidthKm":0.3},
            "geometry":{"type":"LineString","coordinates":[[19.9,20.5],[20.5,20.5]]}}]}"#;
        let c = crate::land::tests::fixture("gb_chain", block, Some(river));
        assert!(c.carved_only(20.2, 20.51), "the band over the block is carved water");
        assert!(!c.carved_only(19.95, 20.5), "the river mouth is open water");
        let sea = WaterLeaf { min_lon: 19.8, min_lat: 20.45, max_lon: 19.9, max_lat: 20.55, depth: 10 };
        let head = crate::audit::Port { name: "Head".into(), country: "XX".into(), lat: 20.5, lon: 20.5, days: 1 };
        let out = build_graph(&[sea], &c, &[head], &[], None);
        let at = |id: f64| [out.nodes[id as usize * 3], out.nodes[id as usize * 3 + 1]];
        let edges: Vec<([f64; 2], [f64; 2])> = out.edges.chunks_exact(3).map(|e| (at(e[0]), at(e[1]))).collect();
        let touches = |p: [f64; 2]| edges.iter().any(|&(a, b)| a == p || b == p);
        assert!(touches([19.9, 20.5]), "the chain's mouth links to the sea cell 5km off");
        let head: Vec<f64> = (0..out.node_count).map(|i| i as f64).filter(|&i| at(i) == [20.5, 20.5]).collect();
        assert_eq!(head.len(), 2, "the chain's last node and the port");
        assert!(out.edges.chunks_exact(3).any(|e| e[0] == head[1] && e[1] == head[0]),
            "the port at the river head links to the chain's last node");
    }

    fn lane(points: Vec<[f64; 2]>, passages: u32) -> crate::lanes::Lane {
        crate::lanes::Lane { points, passages, offshore: false }
    }

    #[test]
    fn busy_lanes_cost_less_than_faint_ones() {
        assert!((lane_cost(LANE_MIN_PASSAGES) - crate::router::LANE_COST as f64).abs() < 1e-9);
        assert!((lane_cost(5_000) - crate::router::BUSY_LANE_COST as f64).abs() < 1e-9);
        let (faint, mid, busy) = (lane_cost(10), lane_cost(40), lane_cost(150));
        assert!(faint > mid && mid > busy, "{faint} {mid} {busy}");
    }

    fn block() -> LandClassifier {
        let p = temp_file("gb_test_block.geojson.json", r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[20.0,20.0],[21.0,20.0],[21.0,21.0],[20.0,21.0],[20.0,20.0]]]}}]}"#);
        LandClassifier::load(&p).unwrap()
    }

    #[test]
    fn lanes_far_out_at_sea_are_left_to_the_great_circle() {
        let c = block();
        let faint = crate::lanes::OFFSHORE_LANE_PASSAGES - 1;
        let runs = crate::lanes::coastal_runs(&c, &[lane(vec![[21.1, 20.5], [21.1, 20.6]], faint), lane(vec![[25.0, 20.5], [25.0, 20.6]], faint)], LANE_STEP_KM);
        assert_eq!(runs.len(), 1, "only the lane off the coast is kept");
        assert_eq!(runs[0].points[0], [21.1, 20.5]);
        assert_eq!(runs[0].passages, faint, "a stretch keeps its lane's passages");
        assert!(!runs[0].offshore);
        assert!(runs[0].points.len() > 10, "densified to a node every km");
    }

    #[test]
    fn a_busy_lane_runs_on_out_to_sea_as_an_offshore_stretch() {
        let c = block();
        let busy = crate::lanes::OFFSHORE_LANE_PASSAGES;
        // From just off the block's east side straight out east, far past the land.
        let runs = crate::lanes::coastal_runs(&c, &[lane(vec![[21.1, 20.5], [25.0, 20.5]], busy)], LANE_STEP_KM);
        assert_eq!(runs.len(), 2, "split where it leaves the coast: {:?}", runs.iter().map(|r| r.offshore).collect::<Vec<_>>());
        assert!(!runs[0].offshore && runs[1].offshore);
        assert_eq!(runs[0].points.last(), runs[1].points.first(), "the stretches share the point where it leaves");
    }

    #[test]
    fn a_lane_is_a_cheap_chain_that_stops_at_land() {
        let c = block();
        let along_coast = vec![[20.2, 19.98], [20.8, 19.98]];
        let ashore = vec![[20.5, 19.95], [20.5, 20.05]];
        let sea = WaterLeaf { min_lon: 20.45, min_lat: 19.85, max_lon: 20.55, max_lat: 19.95, depth: 12 };
        let out = build_graph(&[sea], &c, &[], &[lane(along_coast, 200), lane(ashore, 10)], None);
        let at = |id: usize| [out.nodes[id * 3], out.nodes[id * 3 + 1]];
        let lane = |id: usize| is_lane_depth(out.nodes[id * 3 + 2]);
        let along: Vec<(usize, usize, f64)> = out.edges.chunks_exact(3)
            .map(|e| (e[0] as usize, e[1] as usize, e[2]))
            .filter(|&(a, b, _)| lane(a) && lane(b))
            .collect();
        assert!(along.iter().any(|&(a, b, _)| at(a)[1] == 19.98 && at(b)[1] == 19.98), "the lane along the coast is a chain");
        for &(a, b, w) in &along {
            let (p, q) = (at(a), at(b));
            assert!(c.segment_clear(p, q), "no lane edge crosses the block: {p:?} {q:?}");
            assert!((w - haversine_km(p[0], p[1], q[0], q[1]) * 10.0).abs() <= 1.0, "lane edges store their length");
        }
        assert!(out.edges.chunks_exact(3).any(|e| (lane(e[0] as usize) && e[1] == 0.0) || (e[0] == 0.0 && lane(e[1] as usize))),
            "the lane links to the sea cell");
    }

    #[test]
    fn a_port_behind_a_mole_can_turn_as_soon_as_it_clears_the_mouth() {
        let basin = r#"{"features":[
            {"geometry":{"type":"Polygon","coordinates":[[[10.01,9.99],[10.011,9.99],[10.011,10.031],[10.01,10.031],[10.01,9.99]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[9.9,9.99],[10.003,9.99],[10.003,10.031],[9.9,10.031],[9.9,9.99]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[9.9,10.03],[10.011,10.03],[10.011,10.1],[9.9,10.1],[9.9,10.03]]]}}
        ]}"#;
        let c = LandClassifier::load(&temp_file("gb_test_basin.geojson.json", basin)).unwrap();
        let cell = |lon: f64, lat: f64| WaterLeaf {
            min_lon: lon - 0.0005, min_lat: lat - 0.0005, max_lon: lon + 0.0005, max_lat: lat + 0.0005, depth: 16,
        };
        let far = [10.006, 9.95];
        let outside = [10.02, 9.985];
        let port = crate::audit::Port { name: "Basin".into(), country: "XX".into(), lat: 10.02, lon: 10.006, days: 1 };
        assert!(!port_connector_clear(&c, [port.lon, port.lat], outside), "fixture: the mole hides the cell outside the mouth");
        let out = build_graph(&[cell(far[0], far[1]), cell(outside[0], outside[1])], &c, &[port], &[], None);
        let at = |id: f64| [out.nodes[id as usize * 3], out.nodes[id as usize * 3 + 1]];
        let port_id = out.edges.chunks_exact(3)
            .map(|e| e[0])
            .find(|&id| at(id) == [10.006, 10.02])
            .expect("the port is linked");
        let chained = out.edges.chunks_exact(3).any(|e| {
            let (a, b) = (at(e[0]), at(e[1]));
            e[0] != port_id && a[1] < 9.99 && a[1] > 9.95 && b == outside
        });
        assert!(chained, "a node on the link past the mouth reaches the cell outside the mole");
    }

    #[test]
    fn segment_clear_passes_open_water_and_blocks_land() {
        let water = all_water();
        let a = [-61.0, 35.0];
        let b = [-60.0, 35.0];
        assert!(water.segment_clear(a, b), "open-water segment must be clear");

        let land = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-60.6,34.9],[-60.4,34.9],[-60.4,35.1],[-60.6,35.1],[-60.6,34.9]]]}}]}"#;
        let p = temp_file("gb_test_land_box.geojson.json", land);
        let classifier = LandClassifier::load(&p).unwrap();
        assert!(!classifier.segment_clear(a, b),
            "segment crossing a land box must be rejected (keeps lakes from welding to the ocean)");
    }
}
