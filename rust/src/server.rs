use axum::{
    Router,
    extract::{Query, State, Json},
    http::StatusCode,
    response::{Html, IntoResponse, Response},
    routing::{get, post},
};
use serde::{Deserialize, Serialize};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;
use tower_http::cors::CorsLayer;

use crate::graph::Graph;
use crate::land::LandClassifier;
use crate::router::{Router as MarlinRouter, haversine_km};
use crate::los::{self, can_skip};

/// Coastal penalty used when a request does not set one.
pub const DEFAULT_PENALTY: f32 = 5.0;

pub struct AppState {
    pub graph: Graph,
    pub classifier: LandClassifier,
    pub viewer_path: String,
    pub routers: RouterPool,
    pub legs: crate::leg_cache::LegCache,
}

/// A* scratch buffers shared by concurrent requests. Each buffer is sized to
/// the whole graph, so they are created lazily and capped at `max`; a request
/// that finds none idle waits for one instead of allocating.
pub struct RouterPool {
    idle: Mutex<(Vec<MarlinRouter>, usize)>,
    returned: Condvar,
    max: usize,
    node_count: usize,
}

impl RouterPool {
    pub fn new(node_count: usize, max: usize) -> Self {
        RouterPool {
            idle: Mutex::new((vec![MarlinRouter::new(node_count)], 1)),
            returned: Condvar::new(),
            max: max.max(1),
            node_count,
        }
    }

    /// Run `f` with exclusive use of one scratch buffer.
    pub fn with<T>(&self, f: impl FnOnce(&mut MarlinRouter) -> T) -> T {
        let mut router = {
            let mut guard = self.idle.lock().unwrap_or_else(|e| e.into_inner());
            loop {
                if let Some(r) = guard.0.pop() {
                    break r;
                }
                if guard.1 < self.max {
                    guard.1 += 1;
                    drop(guard);
                    break MarlinRouter::new(self.node_count);
                }
                guard = self.returned.wait(guard).unwrap_or_else(|e| e.into_inner());
            }
        };
        let out = f(&mut router);
        self.idle.lock().unwrap_or_else(|e| e.into_inner()).0.push(router);
        self.returned.notify_one();
        out
    }
}

#[derive(Deserialize)]
struct RouteQuery {
    from: String,
    to: String,
    penalty: Option<f32>,
    geometry: Option<String>,
}

#[derive(Deserialize)]
struct MultiRouteBody {
    ports: Vec<[f64; 2]>,
    penalty: Option<f32>,
    geometry: Option<String>,
}

#[derive(Serialize)]
struct GeoJsonFeature {
    r#type: &'static str,
    geometry: GeoJsonGeometry,
    properties: serde_json::Value,
}

#[derive(Serialize)]
struct GeoJsonGeometry {
    r#type: &'static str,
    coordinates: Vec<[f64; 2]>,
}

#[derive(Serialize)]
struct GeoJsonCollection {
    r#type: &'static str,
    features: Vec<GeoJsonFeature>,
}

/// Land-constrained Chaikin corner-cutting with adaptive smoothing.
/// Uses the bbox fast-path for open-ocean segments — zero sampling cost.
pub(crate) fn chaikin_smooth(
    path: &[[f64; 2]],
    iterations: usize,
    classifier: &LandClassifier,
) -> Vec<[f64; 2]> {
    let ratios: &[f64] = &[0.25, 0.10, 0.05];
    let mut result = path.to_vec();
    for _ in 0..iterations {
        if result.len() < 3 {
            break;
        }
        let mut smoothed = Vec::with_capacity(result.len() * 2);
        smoothed.push(result[0]);
        for i in 0..result.len() - 1 {
            let p0 = result[i];
            let p1 = result[i + 1];

            let mut placed = false;
            for &ratio in ratios {
                let q = [p0[0] * (1.0 - ratio) + p1[0] * ratio, p0[1] * (1.0 - ratio) + p1[1] * ratio];
                let r = [p0[0] * ratio + p1[0] * (1.0 - ratio), p0[1] * ratio + p1[1] * (1.0 - ratio)];

                let prev = *smoothed.last().unwrap();
                // Use bbox fast-path: open-ocean segments are O(1), coastal ~5 checks each
                if !classifier.is_land(q[0], q[1])
                    && !classifier.is_land(r[0], r[1])
                    && can_skip(&prev, &q, classifier, i == 0, false)
                    && can_skip(&q, &r, classifier, false, false)
                    && !cuts_corridor_land(classifier, prev, p0, q)
                {
                    smoothed.push(q);
                    smoothed.push(r);
                    placed = true;
                    break;
                }
            }

            if !placed {
                smoothed.push(p0);
                smoothed.push(p1);
            }
        }
        smoothed.push(result[result.len() - 1]);
        smoothed.dedup_by(|a, b| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9);
        result = smoothed;
    }
    result
}


fn cuts_corridor_land(classifier: &LandClassifier, prev: [f64; 2], corner: [f64; 2], q: [f64; 2]) -> bool {
    if !classifier.near_corridor(prev, q) {
        return false;
    }
    let replaced = classifier.polygon_land_km(prev, corner) + classifier.polygon_land_km(corner, q);
    los::adds_corridor_land(classifier, prev, q, replaced)
}

/// The three stages a caller sees: the raw A* path, the line-of-sight
/// simplification, and the smoothed line the map actually draws.
#[derive(Clone)]
pub struct RoutedPath {
    pub raw: Vec<[f64; 2]>,
    pub los: Vec<[f64; 2]>,
    pub smoothed: Vec<[f64; 2]>,
    /// Geodesic length of `smoothed`.
    pub distance_km: f64,
    pub nodes_explored: usize,
}

/// Route and run the full simplification pipeline. Both HTTP handlers and the
/// route-quality tests go through here, so a test never checks a path the
/// server would not actually return.
pub fn route_pipeline(
    graph: &Graph,
    classifier: &LandClassifier,
    router: &mut MarlinRouter,
    from: [f64; 2],
    to: [f64; 2],
    penalty: f32,
) -> Option<RoutedPath> {
    let route = router.find_route(graph, classifier, from[0], from[1], to[0], to[1], penalty)?;
    let los = los::simplify(&route.path, &route.on_lane, classifier, 0.5);
    let smoothed = chaikin_smooth(&los, 4, classifier);
    Some(RoutedPath {
        raw: route.path,
        distance_km: line_km(&smoothed),
        los,
        smoothed,
        nodes_explored: route.nodes_explored,
    })
}

/// Geodesic length of a polyline in km.
pub fn line_km(line: &[[f64; 2]]) -> f64 {
    line.windows(2).map(|w| haversine_km(w[0][0], w[0][1], w[1][0], w[1][1])).sum()
}

fn make_feature(coords: Vec<[f64; 2]>, name: &str, color: &str, props: serde_json::Value) -> GeoJsonFeature {
    let mut properties = props;
    properties["name"] = serde_json::json!(name);
    properties["color"] = serde_json::json!(color);
    properties["pointCount"] = serde_json::json!(coords.len());
    GeoJsonFeature {
        r#type: "Feature",
        geometry: GeoJsonGeometry {
            r#type: "LineString",
            coordinates: coords,
        },
        properties,
    }
}

fn wants_final_only(geometry: Option<&str>) -> Result<bool, Box<Response>> {
    match geometry {
        None | Some("all") => Ok(false),
        Some("final") => Ok(true),
        Some(other) => Err((
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": format!("Unknown geometry {other:?}, expected all or final")})),
        ).into_response().into()),
    }
}

fn collection(
    raw: Vec<[f64; 2]>,
    los: Vec<[f64; 2]>,
    smoothed: Vec<[f64; 2]>,
    summary: serde_json::Value,
    final_only: bool,
) -> GeoJsonCollection {
    let features = if final_only {
        vec![make_feature(smoothed, "final", "#ff4444", summary)]
    } else {
        vec![
            make_feature(raw, "raw", "#ff6600", summary),
            make_feature(los, "los", "#00ccff", serde_json::json!({})),
            make_feature(smoothed, "final", "#ff4444", serde_json::json!({})),
        ]
    };
    GeoJsonCollection { r#type: "FeatureCollection", features }
}

async fn viewer_handler(
    State(state): State<Arc<AppState>>,
) -> impl IntoResponse {
    match std::fs::read_to_string(&state.viewer_path) {
        Ok(html) => Html(html).into_response(),
        Err(_) => (StatusCode::NOT_FOUND, format!("viewer.html not found (tried: {})", state.viewer_path)).into_response(),
    }
}

async fn route_handler(
    State(state): State<Arc<AppState>>,
    Query(params): Query<RouteQuery>,
) -> Response {
    let t0 = Instant::now();

    let from: Vec<f64> = params.from.split(',').filter_map(|s| s.parse().ok()).collect();
    let to: Vec<f64> = params.to.split(',').filter_map(|s| s.parse().ok()).collect();

    if from.len() != 2 || to.len() != 2 {
        return (StatusCode::BAD_REQUEST, Json(serde_json::json!({"error": "Invalid coords"}))).into_response();
    }
    let final_only = match wants_final_only(params.geometry.as_deref()) {
        Ok(f) => f,
        Err(resp) => return *resp,
    };

    let penalty = params.penalty.unwrap_or(DEFAULT_PENALTY);
    let (from, to) = ([from[0], from[1]], [to[0], to[1]]);

    let result = tokio::task::spawn_blocking(move || {
        state.legs.get_or_route(from, to, penalty, || {
            state.routers.with(|router| {
                route_pipeline(&state.graph, &state.classifier, router, from, to, penalty)
            })
        })
    })
    .await
    .ok()
    .flatten();

    match result {
        None => {
            (StatusCode::OK, Json(serde_json::json!({"error": "No route found"}))).into_response()
        }
        Some(r) => {
            let total_ms = t0.elapsed().as_secs_f64() * 1000.0;

            println!(
                "  Route: raw={} → los={} → final={} pts, {}km (total={:.0}ms)",
                r.raw.len(), r.los.len(), r.smoothed.len(),
                r.distance_km as u64, total_ms
            );

            let summary = serde_json::json!({
                "distanceKm": r.distance_km.round() as u64,
                "nodesExplored": r.nodes_explored,
                "timeMs": total_ms as u64,
            });
            let body = collection(r.raw, r.los, r.smoothed, summary, final_only);
            (StatusCode::OK, Json(serde_json::json!(body))).into_response()
        }
    }
}

struct MultiRoute {
    raw: Vec<[f64; 2]>,
    los: Vec<[f64; 2]>,
    smoothed: Vec<[f64; 2]>,
    distance_km: f64,
    nodes_explored: usize,
}

fn route_multi(state: &AppState, ports: &[[f64; 2]], penalty: f32) -> Result<MultiRoute, usize> {
    let mut out = MultiRoute {
        raw: Vec::new(),
        los: Vec::new(),
        smoothed: Vec::new(),
        distance_km: 0.0,
        nodes_explored: 0,
    };
    let mut anchor_lon: Option<f64> = None;

    for (i, leg) in ports.windows(2).enumerate() {
        let routed = state.legs.get_or_route(leg[0], leg[1], penalty, || {
            state.routers.with(|router| {
                route_pipeline(&state.graph, &state.classifier, router, leg[0], leg[1], penalty)
            })
        });
        let Some(mut r) = routed else { return Err(i + 1) };

        if let (Some(a), Some(first)) = (anchor_lon, r.raw.first().copied()) {
            let shift = ((a - first[0]) / 360.0).round() * 360.0;
            if shift != 0.0 {
                for p in r.raw.iter_mut().chain(r.los.iter_mut()).chain(r.smoothed.iter_mut()) {
                    p[0] += shift;
                }
            }
        }
        anchor_lon = r.smoothed.last().or_else(|| r.raw.last()).map(|p| p[0]);

        let skip = usize::from(i > 0);
        out.raw.extend_from_slice(&r.raw[skip.min(r.raw.len())..]);
        out.los.extend_from_slice(&r.los[skip.min(r.los.len())..]);
        out.smoothed.extend_from_slice(&r.smoothed[skip.min(r.smoothed.len())..]);
        out.distance_km += r.distance_km;
        out.nodes_explored += r.nodes_explored;
    }
    Ok(out)
}

async fn multi_route_handler(
    State(state): State<Arc<AppState>>,
    Json(body): Json<MultiRouteBody>,
) -> Response {
    let t0 = Instant::now();

    if body.ports.len() < 2 {
        return (StatusCode::BAD_REQUEST, Json(serde_json::json!({"error": "Need ≥2 ports"}))).into_response();
    }
    let final_only = match wants_final_only(body.geometry.as_deref()) {
        Ok(f) => f,
        Err(resp) => return *resp,
    };

    let penalty = body.penalty.unwrap_or(DEFAULT_PENALTY);
    let legs = body.ports.len() - 1;
    let ports = body.ports;
    let result = tokio::task::spawn_blocking(move || route_multi(&state, &ports, penalty)).await;

    let r = match result {
        Ok(Ok(r)) => r,
        Ok(Err(leg)) => {
            return (StatusCode::OK, Json(serde_json::json!({
                "error": format!("No route for leg {}", leg)
            }))).into_response();
        }
        Err(_) => {
            return (StatusCode::INTERNAL_SERVER_ERROR, Json(serde_json::json!({"error": "Routing failed"})))
                .into_response();
        }
    };

    let total_ms = t0.elapsed().as_secs_f64() * 1000.0;

    println!(
        "  Multi: {} legs, raw={} → los={} → final={} pts, {}km in {:.0}ms",
        legs, r.raw.len(), r.los.len(), r.smoothed.len(),
        r.distance_km as u64, total_ms
    );

    let summary = serde_json::json!({
        "distanceKm": r.distance_km.round() as u64,
        "nodesExplored": r.nodes_explored,
        "timeMs": total_ms as u64,
        "legs": legs,
    });
    let body = collection(r.raw, r.los, r.smoothed, summary, final_only);
    (StatusCode::OK, Json(serde_json::json!(body))).into_response()
}

pub async fn run(state: Arc<AppState>) {
    let cors = CorsLayer::permissive();

    let app = Router::new()
        .route("/", get(viewer_handler))
        .route("/viewer", get(viewer_handler))
        .route("/route", get(route_handler))
        .route("/route/multi", post(multi_route_handler))
        .layer(cors)
        .with_state(state);

    let port = std::env::var("PORT").unwrap_or_else(|_| "3001".into());
    let addr = format!("0.0.0.0:{}", port);
    let listener = tokio::net::TcpListener::bind(&addr).await.unwrap();
    println!("   Viewer: http://localhost:{}/viewer", port);
    axum::serve(listener, app).await.unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chaikin_does_not_cut_a_corner_across_an_island_the_raster_misses() {
        let c = crate::los::tests::sliver_island();
        let path = [[10.25, 9.95], [10.55, 10.002], [10.25, 10.05]];
        let smoothed = chaikin_smooth(&path, 4, &c);
        assert!(smoothed.len() > 3, "the corner is still smoothed");
        for w in smoothed.windows(2) {
            assert!(c.segment_clear(w[0], w[1]), "segment {:?} crosses the island", w);
        }
    }

    #[test]
    fn line_km_is_the_geodesic_length() {
        let line = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
        let want = haversine_km(0.0, 0.0, 1.0, 0.0) + haversine_km(1.0, 0.0, 1.0, 1.0);
        assert!((line_km(&line) - want).abs() < 1e-9);
    }

    #[test]
    fn router_pool_never_exceeds_its_cap() {
        let pool = Arc::new(RouterPool::new(4, 2));
        let handles: Vec<_> = (0..8)
            .map(|_| {
                let pool = Arc::clone(&pool);
                std::thread::spawn(move || pool.with(|_| std::thread::sleep(std::time::Duration::from_millis(5))))
            })
            .collect();
        for h in handles {
            h.join().unwrap();
        }
        let idle = pool.idle.lock().unwrap();
        assert_eq!(idle.1, 2);
        assert_eq!(idle.0.len(), 2);
    }
}
