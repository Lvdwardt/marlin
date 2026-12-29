mod graph;
mod land;
mod router;
mod los;
mod server;
mod generate;
mod graph_builder;
mod canals;
mod audit;
mod waterways;
mod channels;
mod detail;
mod lanes;
mod bench;
mod landmarks;
mod radix_heap;
mod leg_cache;
mod node_index;
mod coast;
mod straighten;
mod traffic;

use std::sync::Arc;
use std::time::Instant;



#[tokio::main]
async fn main() {
    let args: Vec<String> = std::env::args().collect();

    let command = args.get(1).map(|s| s.as_str()).unwrap_or("serve");

    match command {
        "generate" => run_generate(&args).await,
        "serve" => run_server(&args).await,
        "audit" => run_audit(&args),
        "find-channels" => run_find_channels(&args),
        "build-detail" => run_build_detail(&args),
        "bench" => run_bench(&args),
        "coast" => run_coast(&args),
        "warm" => {
            let data_dir = args.get(2).map(|s| s.as_str()).unwrap_or("../data");
            land::LandClassifier::load(&land_path(data_dir)).expect("Failed to load land data");
        }
        _ => {
            println!("🌊 Marlin (Rust)");
            println!();
            println!("Usage:");
            println!("  marlin generate [depth] [data-dir]  Build the sea routing graph");
            println!("  marlin serve [data-dir]             Start the HTTP server");
            println!("  marlin audit [ports.json] [data-dir] Report how far each port snaps to the graph");
            println!("      --write-baseline                       Freeze the result as the regression baseline");
            println!("  marlin find-channels [data-dir]      Search exact geometry for channels to unreachable ports");
            println!("  marlin warm [data-dir]              Build the land raster cache ahead of serving");
            println!("  marlin build-detail <land_polygons.shp> [data-dir] [--port-km 20] [--corridor-km 5] [--lane-km 2] [--islet-clear-km 0.1]");
            println!("      Write full-detail land near ports and corridors to <data-dir>/land-detail.bin");
            println!();
            println!("Defaults: depth=16, data-dir=../data");
        }
    }
}

/// Cut the full-detail OSM land polygons down to the zone the exact land tests
/// need: around every port in the fixture, every corridor and every canal.
fn run_build_detail(args: &[String]) {
    let flag = |name: &str, default: f64| {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    };
    let positional: Vec<&str> = args[2..]
        .iter()
        .enumerate()
        .filter(|(i, s)| !s.starts_with("--") && (*i == 0 || !args[*i + 1].starts_with("--")))
        .map(|(_, s)| s.as_str())
        .collect();
    let shp = positional.first().copied().expect("usage: marlin build-detail <land_polygons.shp> [data-dir]");
    let data_dir = positional.get(1).copied().unwrap_or("../data");
    let (port_km, way_km, lane_km) = (flag("--port-km", 20.0), flag("--corridor-km", 5.0), flag("--lane-km", 2.0));
    let islet_km = flag("--islet-clear-km", 0.1);

    let disks: Vec<([f64; 2], f64)> = audit::load_ports(&find_ports_fixture().expect("ports fixture"))
        .expect("ports fixture")
        .iter()
        .map(|p| ([p.lon, p.lat], port_km))
        .collect();
    let simplified = land::LandClassifier::load(&land_path(data_dir))
        .expect("simplified land");
    let islets = detail::missing_islets(shp, detail::ISLET_MAX_DEG, islet_km, |lon, lat| simplified.in_simplified(lon, lat))
        .expect("islets");
    println!("{} islets missing from the simplified land", islets.len());
    let mut lines: Vec<(Vec<[f64; 2]>, f64)> = waterways::load(&format!("{}/waterways.geojson", data_dir))
        .unwrap_or_default()
        .into_iter()
        .map(|w| (w.points, way_km))
        .collect();
    lines.extend(canals::CANALS.iter().map(|c| (c.waypoints.to_vec(), way_km)));
    let lanes = lanes::load(&format!("{}/{}", data_dir, lanes::LANES_FILE), graph_builder::LANE_MIN_PASSAGES)
        .expect("AIS lanes");
    println!("{} AIS lanes get {}km of full detail each side", lanes.len(), lane_km);
    lines.extend(lanes.into_iter().map(|l| (l.points, lane_km)));

    let t0 = Instant::now();
    let out = format!("{}/{}", data_dir, land::DETAIL_FILE);
    let stats = detail::DetailLand::build(shp, &disks, &lines, &islets, &out)
        .expect("build detail land");
    println!(
        "{} cells, {} segments, {} islets, {:.1}MB -> {} in {:.0}s",
        stats.cells,
        stats.segments,
        stats.islets,
        stats.bytes as f64 / 1_048_576.0,
        out,
        t0.elapsed().as_secs_f64()
    );
}

/// Search for a navigable channel to every port the router cannot reach, and
/// write the results as corridors. Ports that already attach cleanly are left
/// alone; the point is to find the fjord and strait channels the raster hides.
fn run_find_channels(args: &[String]) {
    let positional: Vec<&str> = args[2..]
        .iter()
        .map(|s| s.as_str())
        .filter(|s| !s.starts_with("--"))
        .collect();
    let data_dir = positional.first().copied().unwrap_or("../data");

    let ports = audit::load_ports(&find_ports_fixture().expect("ports fixture"))
        .expect("ports fixture");
    let graph = graph::Graph::load(&format!("{}/graph/sea-graph.json", data_dir))
        .expect("graph");
    let classifier = land::LandClassifier::load(&land_path(data_dir)).expect("land data");

    let full_index = graph.build_full_index();
    let reports = audit::snap_ports(&graph, &classifier, &ports, &full_index);
    let stuck: Vec<&audit::Port> = reports
        .iter()
        .filter(|r| !r.connector_clear)
        .filter_map(|r| ports.iter().find(|p| p.name == r.name && p.lon == r.lon))
        .collect();

    println!("\n🌊 Searching channels for {} unreachable ports\n", stuck.len());

    let t0 = Instant::now();
    let mut feats: Vec<serde_json::Value> = Vec::new();
    let mut failed: Vec<&str> = Vec::new();
    for p in &stuck {
        match channels::find_channel(&graph, &classifier, p) {
            Some(ch) => {
                let km: f64 = ch.points.windows(2)
                    .map(|w| {
                        let (a, b) = (w[0], w[1]);
                        let dlat = (b[1] - a[1]) * 111.0;
                        let dlon = (b[0] - a[0]) * 111.0 * a[1].to_radians().cos().abs();
                        (dlat * dlat + dlon * dlon).sqrt()
                    })
                    .sum();
                println!("  found  {:<32} {:>4} pts {:>7.1} km", ch.port, ch.points.len(), km);
                feats.push(serde_json::json!({
                    "type": "Feature",
                    "properties": {
                        "port": ch.port,
                        "name": format!("{} channel", ch.port),
                        "kind": "channel",
                        "halfWidthKm": 0.8,
                    },
                    "geometry": { "type": "LineString", "coordinates": ch.points },
                }));
            }
            None => {
                println!("  none   {}", p.name);
                failed.push(&p.name);
            }
        }
    }

    // Merge, never replace. This only searches ports that are broken in the
    // graph it was given, so every port an earlier channel already fixed is
    // absent from `feats`. Overwriting would delete those channels and re-break
    // the ports on the next regeneration.
    let out = "../data/waterways-channels.geojson";
    let fresh: std::collections::HashSet<String> = feats
        .iter()
        .filter_map(|f| f["properties"]["port"].as_str().map(str::to_string))
        .collect();
    let mut merged = feats;
    if let Ok(prev) = std::fs::read_to_string(out) {
        if let Ok(doc) = serde_json::from_str::<serde_json::Value>(&prev) {
            if let Some(old) = doc["features"].as_array() {
                let kept: Vec<_> = old
                    .iter()
                    .filter(|f| {
                        f["properties"]["port"]
                            .as_str()
                            .is_none_or(|p| !fresh.contains(p))
                    })
                    .cloned()
                    .collect();
                println!("  keeping {} channel(s) from previous runs", kept.len());
                merged.extend(kept);
            }
        }
    }

    std::fs::write(
        out,
        serde_json::to_string_pretty(&serde_json::json!({
            "type": "FeatureCollection",
            "_comment": "GENERATED by `marlin find-channels`, accumulated \
                         across runs. Each run only searches ports broken in the \
                         graph it was given, so results are merged rather than \
                         replaced — overwriting would drop the channels that fixed \
                         the ports which are now working.",
            "features": merged,
        }))
        .unwrap(),
    )
    .expect("write channels");

    println!(
        "\n  {} channels found, {} without one, in {:.0}s -> {}",
        fresh.len(), failed.len(), t0.elapsed().as_secs_f64(), out
    );
    if !failed.is_empty() {
        println!("  no channel: {}", failed.join(", "));
    }
}

/// The port fixture drives port-node injection, so a silent miss would produce
/// a graph that looks fine and routes badly. Checked from both the repo root
/// (how CI invokes generate) and from rust/ (how a developer does).
fn find_ports_fixture() -> Option<String> {
    ["rust/tests/fixtures/ports.json", "tests/fixtures/ports.json"]
        .into_iter()
        .find(|p| std::path::Path::new(p).exists())
        .map(|s| s.to_string())
}

/// Resolve the land polygon file, preferring OSM over the Natural Earth fallback.
fn land_path(data_dir: &str) -> String {
    let osm = format!("{}/osm_land_simplified.geojson.json", data_dir);
    if std::path::Path::new(&osm).exists() {
        osm
    } else {
        format!("{}/ne_10m_land.geojson.json", data_dir)
    }
}

fn run_audit(args: &[String]) {
    let write_baseline = args.iter().any(|a| a == "--write-baseline");
    let positional: Vec<&str> = args[2..]
        .iter()
        .map(|s| s.as_str())
        .filter(|s| !s.starts_with("--"))
        .collect();
    let ports_path = positional.first().copied().unwrap_or("tests/fixtures/ports.json");
    let data_dir = positional.get(1).copied().unwrap_or("../data");

    let ports = audit::load_ports(ports_path).expect("Failed to load ports fixture");
    println!("🌊 Marlin — Port Snap Audit ({} ports)\n", ports.len());

    let graph = graph::Graph::load(&format!("{}/graph/sea-graph.json", data_dir))
        .expect("Failed to load graph");
    let classifier = land::LandClassifier::load(&land_path(data_dir))
        .expect("Failed to load land data");

    let t0 = Instant::now();
    let full_index = graph.build_full_index();
    let mut reports = audit::snap_ports(&graph, &classifier, &ports, &full_index);
    println!("\n  Snapped {} ports in {}ms\n", reports.len(), t0.elapsed().as_millis());

    let mut dists: Vec<f64> = reports.iter().map(|r| r.snap_km).collect();
    dists.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!(
        "  p50={:.2}km  p90={:.2}km  p99={:.2}km  max={:.2}km",
        audit::percentile(&dists, 0.50),
        audit::percentile(&dists, 0.90),
        audit::percentile(&dists, 0.99),
        dists.last().copied().unwrap_or(0.0),
    );
    let fallbacks = reports.iter().filter(|r| !r.connector_clear).count();
    println!("  {} ports fell back to the nearest node (no clear connector)\n", fallbacks);

    reports.sort_by(|a, b| b.snap_km.partial_cmp(&a.snap_km).unwrap());
    println!("  Worst 40:");
    println!(
        "  {:>9}  {:>5}  {:<32} {:>5}  {:>9}  {:>9}",
        "snap km", "days", "port", "conn", "near any", "comp size"
    );
    for r in reports.iter().take(40) {
        println!(
            "  {:>9.2}  {:>5}  {:<32} {:>5}  {:>9.2}  {:>9}",
            r.snap_km,
            r.days,
            format!("{} ({})", r.name, r.country),
            if r.connector_clear { "ok" } else { "FALL" },
            r.nearest_any_km,
            if r.nearest_any_is_main { "main".to_string() } else { r.nearest_any_comp_size.to_string() },
        );
    }

    let out = format!("{}/port-snap-audit.json", data_dir);
    std::fs::write(&out, serde_json::to_string_pretty(&reports).unwrap()).ok();
    println!("\n  Full report: {}", out);

    if write_baseline {
        let path = "tests/fixtures/snap-baseline.json";
        let lines: Vec<String> = audit::to_baseline(&reports)
            .iter()
            .map(|b| format!("  {}", serde_json::to_string(b).unwrap()))
            .collect();
        std::fs::write(path, format!("[\n{}\n]\n", lines.join(",\n")))
            .expect("Failed to write baseline");
        println!("  Baseline written: {}", path);
    }
}

async fn run_generate(args: &[String]) {
    let max_depth: u8 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(16);
    let data_dir = args.get(3).map(|s| s.as_str()).unwrap_or("../data");

    let t0 = Instant::now();
    println!("\n🌊 Marlin — Graph Generation (max depth: {})\n", max_depth);

    // Load land data
    println!("Step 1: Loading land data...");
    let land_path = format!("{}/osm_land_simplified.geojson.json", data_dir);
    let land_path = if std::path::Path::new(&land_path).exists() {
        land_path
    } else {
        format!("{}/ne_10m_land.geojson.json", data_dir)
    };
    let classifier = land::LandClassifier::load(&land_path).expect("Failed to load land data");
    println!("  {} land rings loaded\n", classifier.ring_count());

    // Build quadtree
    println!("Step 2: Building quadtree...");
    let mut root = generate::build_quadtree(&classifier, max_depth);
    let (water, land) = generate::count_leaves(&root);
    println!("  Water leaves: {}", water);
    println!("  Land leaves: {}\n", land);

    // Coarsen
    println!("Step 3: Coarsening open water...");
    generate::coarsen(&mut root);
    let (water_after, _) = generate::count_leaves(&root);
    println!("  Water leaves after: {}\n", water_after);

    // Build graph
    println!("Step 4: Building adjacency graph...");
    let leaves = generate::collect_water_leaves(&root);
    // Ports become graph nodes so routes start exactly where the ship docks.
    let ports_path = find_ports_fixture();
    let ports = match ports_path.as_deref().map(audit::load_ports) {
        Some(Ok(p)) => p,
        Some(Err(e)) => panic!("Port fixture failed to parse: {}", e),
        None => panic!(
            "Port fixture not found. Run `generate` from the repo root or from \
             rust/, or the graph would be built without port nodes and every \
             port would snap to open water."
        ),
    };
    println!("  {} ports to inject from {}", ports.len(), ports_path.unwrap());
    let lanes_path = format!("{}/{}", data_dir, lanes::LANES_FILE);
    let lanes = lanes::load(&lanes_path, graph_builder::LANE_MIN_PASSAGES).expect("Failed to load AIS lanes");
    println!("  {} AIS lanes from {}", lanes.len(), lanes_path);
    let traffic_path = format!("{}/{}", data_dir, traffic::TRAFFIC_FILE);
    let traffic = traffic::Traffic::load(&traffic_path).expect("Failed to load AIS traffic");
    match &traffic {
        Some(t) => println!("  {} AIS traffic cells from {}", t.len(), traffic_path),
        None => println!("  No AIS traffic grid at {}: edges keep their length", traffic_path),
    }
    let graph_output = graph_builder::build_graph(&leaves, &classifier, &ports, &lanes, traffic.as_ref());

    // Save
    println!("\nStep 5: Saving graph...");
    let output_path = format!("{}/graph/sea-graph.json", data_dir);

    // Ensure directory exists
    if let Some(parent) = std::path::Path::new(&output_path).parent() {
        std::fs::create_dir_all(parent).ok();
    }

    let data = serde_json::json!({
        "nodeCount": graph_output.node_count,
        "edgeCount": graph_output.edge_count,
        "nodes": graph_output.nodes,
        "edges": graph_output.edges,
    });

    std::fs::write(&output_path, serde_json::to_string(&data).unwrap())
        .expect("Failed to write graph");

    let size_mb = std::fs::metadata(&output_path)
        .map(|m| m.len() as f64 / 1_048_576.0)
        .unwrap_or(0.0);

    println!("  Saved to {} ({:.1}MB)", output_path, size_mb);

    let elapsed = t0.elapsed().as_secs_f64();
    println!(
        "\n✅ Done in {:.1}s — {} nodes, {} edges",
        elapsed, graph_output.node_count, graph_output.edge_count
    );
}

/// Print the coast profile of a route line, for checking `/coast` by eye.
fn run_coast(args: &[String]) {
    let line_path = args.get(2).expect("usage: marlin coast <line.json> [data-dir] [step-km]");
    let data_dir = args.get(3).map(|s| s.as_str()).unwrap_or("../data");
    let step = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(2.0);
    let line: Vec<[f64; 2]> =
        serde_json::from_str(&std::fs::read_to_string(line_path).expect("line file")).expect("line JSON");
    let classifier = land::LandClassifier::load(&land_path(data_dir)).expect("Failed to load land data");
    let t0 = Instant::now();
    let p = coast::profile(&classifier, &line, step);
    println!("{} samples every {} km in {:.1}ms", p.port.len(), p.step_km, t0.elapsed().as_secs_f64() * 1000.0);
    let show = |d: u8| if d == coast::NONE { "  .".to_string() } else { format!("{d:3}") };
    for (i, (a, b)) in p.port.iter().zip(&p.starboard).enumerate() {
        println!("{:7.1} km  port {}  stbd {}", i as f64 * p.step_km, show(*a), show(*b));
    }
}

fn run_bench(args: &[String]) {
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
    let pairs = args.get(2).expect("usage: marlin bench <pairs.json> <data-dir> <out.jsonl> [--penalty 8] [--threads 1] [--no-landmarks]");
    let data_dir = args.get(3).map(|s| s.as_str()).unwrap_or("../data");
    let out = args.get(4).map(|s| s.as_str()).unwrap_or("bench.jsonl");
    let penalty = flag("--penalty").and_then(|v| v.parse().ok()).unwrap_or(8.0);
    let threads = flag("--threads").and_then(|v| v.parse().ok()).unwrap_or(1);
    let t0 = Instant::now();
    let (graph, classifier) = load_graph_and_land(data_dir, !args.iter().any(|a| a == "--no-landmarks"));
    println!("loaded in {:.1}s", t0.elapsed().as_secs_f64());
    bench::run(&graph, &classifier, pairs, out, penalty, threads);
}

fn load_graph_and_land(data_dir: &str, with_landmarks: bool) -> (graph::Graph, land::LandClassifier) {
    let t0 = Instant::now();
    let mut graph = graph::Graph::load(&format!("{}/graph/sea-graph.json", data_dir)).expect("Failed to load graph");
    println!(
        "  {} nodes, {} edges loaded in {}ms",
        graph.node_count, graph.edge_count,
        t0.elapsed().as_millis()
    );
    let (landmarks, classifier) = std::thread::scope(|s| {
        let lm = with_landmarks.then(|| {
            let graph = &graph;
            s.spawn(move || {
                let t = Instant::now();
                let lm = landmarks::Landmarks::compute(graph, LANDMARK_THREADS);
                println!("  {} landmarks in {}ms", landmarks::K, t.elapsed().as_millis());
                lm
            })
        });
        let classifier = land::LandClassifier::load(&land_path(data_dir)).expect("Failed to load land data");
        println!(
            "  {} land rings loaded in {}ms",
            classifier.ring_count(),
            t0.elapsed().as_millis()
        );
        (lm.map(|h| h.join().expect("landmarks")), classifier)
    });
    graph.landmarks = landmarks;
    (graph, classifier)
}

const LEG_CACHE_POINTS: usize = 2_000_000;

const LANDMARK_THREADS: usize = 2;

fn router_pool_size() -> usize {
    std::env::var("MARLIN_ROUTERS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()).min(4))
}

async fn run_server(args: &[String]) {
    let t0 = Instant::now();
    println!("🌊 Marlin (Rust) — Loading...");

    let data_dir = args.get(2).map(|s| s.as_str()).unwrap_or("../data");

    let (graph, classifier) = load_graph_and_land(data_dir, true);

    let traffic_path = format!("{}/{}", data_dir, traffic::TRAFFIC_FILE);
    let traffic = traffic::Traffic::load(&traffic_path).expect("Failed to load AIS traffic");
    if traffic.is_none() {
        println!("  No AIS traffic grid at {}: kinks stay in the lines", traffic_path);
    }

    let viewer_path = format!("{}/../viewer.html", data_dir);
    let node_count = graph.node_count;
    let state = Arc::new(server::AppState {
        graph,
        classifier,
        traffic,
        viewer_path,
        routers: server::RouterPool::new(node_count, router_pool_size()),
        legs: leg_cache::LegCache::new(LEG_CACHE_POINTS),
    });

    println!(
        "\n🚀 API running at http://localhost:3001 (loaded in {}ms)",
        t0.elapsed().as_millis()
    );

    server::run(state).await;
}
