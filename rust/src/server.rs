use axum::{
    Router,
    extract::{Query, State, Json},
    http::{StatusCode, header},
    response::{Html, IntoResponse, Response},
    routing::{get, post},
};
use serde::{Deserialize, Serialize};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;
use tower_http::cors::CorsLayer;

use crate::graph::Graph;
use crate::land::LandClassifier;
use crate::router::{Pricing, Router as MarlinRouter, haversine_km, is_detour};
use crate::los::{self, can_skip};
use crate::straighten::straighten;
use crate::traffic::Traffic;

/// Coastal penalty used when a request does not set one.
pub const DEFAULT_PENALTY: f32 = 5.0;

pub struct AppState {
    pub graph: Graph,
    pub classifier: LandClassifier,
    /// Where cruise ships sail; without it no kink is taken out of a line.
    pub traffic: Option<Traffic>,
    pub viewer_path: String,
    pub routers: RouterPool,
    pub legs: crate::leg_cache::LegCache,
}

#[derive(Default)]
pub(crate) struct ChaikinScratch {
    buf_a: Vec<[f64; 2]>,
    buf_b: Vec<[f64; 2]>,
    clear_a: Vec<bool>,
    clear_b: Vec<bool>,
}

/// A* scratch buffers shared by concurrent requests. Each buffer is sized to
/// the whole graph, so they are created lazily and capped at `max`; a request
/// that finds none idle waits for one instead of allocating.
pub struct RouterPool {
    idle: Mutex<(Vec<(MarlinRouter, ChaikinScratch)>, usize)>,
    returned: Condvar,
    max: usize,
    node_count: usize,
}

impl RouterPool {
    pub fn new(node_count: usize, max: usize) -> Self {
        RouterPool {
            idle: Mutex::new((vec![(MarlinRouter::new(node_count), ChaikinScratch::default())], 1)),
            returned: Condvar::new(),
            max: max.max(1),
            node_count,
        }
    }

    fn with_scratch<T>(&self, f: impl FnOnce(&mut MarlinRouter, &mut ChaikinScratch) -> T) -> T {
        let mut slot = {
            let mut guard = self.idle.lock().unwrap_or_else(|e| e.into_inner());
            loop {
                if let Some(r) = guard.0.pop() {
                    break r;
                }
                if guard.1 < self.max {
                    guard.1 += 1;
                    drop(guard);
                    break (MarlinRouter::new(self.node_count), ChaikinScratch::default());
                }
                guard = self.returned.wait(guard).unwrap_or_else(|e| e.into_inner());
            }
        };
        let out = f(&mut slot.0, &mut slot.1);
        self.idle.lock().unwrap_or_else(|e| e.into_inner()).0.push(slot);
        self.returned.notify_one();
        out
    }

    /// Run `f` with exclusive use of one scratch buffer.
    #[allow(dead_code)]
    pub fn with<T>(&self, f: impl FnOnce(&mut MarlinRouter) -> T) -> T {
        self.with_scratch(|router, _| f(router))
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
struct FeatureProps {
    name: &'static str,
    color: &'static str,
    #[serde(rename = "pointCount")]
    point_count: usize,
    #[serde(rename = "distanceKm", skip_serializing_if = "Option::is_none")]
    distance_km: Option<u64>,
    #[serde(rename = "nodesExplored", skip_serializing_if = "Option::is_none")]
    nodes_explored: Option<usize>,
    #[serde(rename = "timeMs", skip_serializing_if = "Option::is_none")]
    time_ms: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    legs: Option<usize>,
}

#[derive(Serialize)]
struct GeoJsonFeature<'a> {
    r#type: &'static str,
    geometry: GeoJsonGeometry<'a>,
    properties: FeatureProps,
}

#[derive(Serialize)]
struct GeoJsonGeometry<'a> {
    r#type: &'static str,
    coordinates: &'a [[f64; 2]],
}

#[derive(Serialize)]
struct GeoJsonCollection<'a> {
    r#type: &'static str,
    features: Vec<GeoJsonFeature<'a>>,
}

struct Summary {
    distance_km: u64,
    nodes_explored: usize,
    time_ms: u64,
    legs: Option<usize>,
}

#[inline]
fn push_dedup(pts: &mut Vec<[f64; 2]>, clear: &mut Vec<bool>, p: [f64; 2], seg_clear: bool) -> bool {
    if let Some(&last) = pts.last()
        && (last[0] - p[0]).abs() < 1e-9
        && (last[1] - p[1]).abs() < 1e-9
    {
        return false;
    }
    if !pts.is_empty() {
        clear.push(seg_clear);
    }
    pts.push(p);
    true
}

pub(crate) fn chaikin_smooth_with(
    path: &[[f64; 2]],
    iterations: usize,
    classifier: &LandClassifier,
    scratch: &mut ChaikinScratch,
) -> Vec<[f64; 2]> {
    let ratios: &[f64] = &[0.25, 0.10, 0.05];
    scratch.buf_a.clear();
    scratch.buf_a.extend_from_slice(path);
    scratch.clear_a.clear();
    scratch.clear_a.resize(path.len().saturating_sub(1), false);
    for _ in 0..iterations {
        if scratch.buf_a.len() < 3 {
            break;
        }
        scratch.buf_b.clear();
        scratch.clear_b.clear();
        let need = scratch.buf_a.len() * 2;
        if scratch.buf_b.capacity() < need {
            scratch.buf_b.reserve(need - scratch.buf_b.len());
        }
        if scratch.clear_b.capacity() < need {
            scratch.clear_b.reserve(need - scratch.clear_b.len());
        }
        scratch.buf_b.push(scratch.buf_a[0]);
        let seg_count = scratch.buf_a.len() - 1;
        for i in 0..seg_count {
            let p0 = scratch.buf_a[i];
            let p1 = scratch.buf_a[i + 1];
            let seg_open = classifier.is_open_water_segment(p0, p1);
            let seg_poly_clear = seg_open || scratch.clear_a[i];

            let mut placed = false;
            if seg_open {
                let q = [p0[0] * 0.75 + p1[0] * 0.25, p0[1] * 0.75 + p1[1] * 0.25];
                let r = [p0[0] * 0.25 + p1[0] * 0.75, p0[1] * 0.25 + p1[1] * 0.75];
                let prev = *scratch.buf_b.last().unwrap();
                if classifier.is_open_water_segment(prev, q) {
                    let pushed_q = push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, q, true);
                    push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, r, pushed_q);
                    placed = true;
                }
            }
            if !placed {
                for &ratio in ratios {
                    let q = [p0[0] * (1.0 - ratio) + p1[0] * ratio, p0[1] * (1.0 - ratio) + p1[1] * ratio];
                    let r = [p0[0] * ratio + p1[0] * (1.0 - ratio), p0[1] * ratio + p1[1] * (1.0 - ratio)];
                    let prev = *scratch.buf_b.last().unwrap();
                    let qr_ok = if seg_open {
                        true
                    } else if seg_poly_clear {
                        !classifier.is_land(q[0], q[1])
                            && !classifier.is_land(r[0], r[1])
                            && los::raster_clear(&q, &r, classifier)
                    } else {
                        !classifier.is_land(q[0], q[1])
                            && !classifier.is_land(r[0], r[1])
                            && can_skip(&q, &r, classifier, false, false)
                    };
                    if qr_ok
                        && can_skip(&prev, &q, classifier, i == 0, false)
                        && !cuts_corridor_land(classifier, prev, p0, q)
                    {
                        let pq_poly = i > 0 && !classifier.near_corridor(prev, q);
                        let qr_poly = seg_poly_clear || !classifier.near_corridor(q, r);
                        let pushed_q = push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, q, pq_poly);
                        push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, r, pushed_q && qr_poly);
                        placed = true;
                        break;
                    }
                }
            }
            if !placed {
                let pushed_p0 = push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, p0, false);
                push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, p1, pushed_p0 && seg_poly_clear);
            }
        }
        let last_pt = scratch.buf_a[scratch.buf_a.len() - 1];
        push_dedup(&mut scratch.buf_b, &mut scratch.clear_b, last_pt, false);
        std::mem::swap(&mut scratch.buf_a, &mut scratch.buf_b);
        std::mem::swap(&mut scratch.clear_a, &mut scratch.clear_b);
    }
    scratch.buf_a.clone()
}

#[cfg(test)]
fn chaikin_smooth(
    path: &[[f64; 2]],
    iterations: usize,
    classifier: &LandClassifier,
) -> Vec<[f64; 2]> {
    let mut scratch = ChaikinScratch::default();
    chaikin_smooth_with(path, iterations, classifier, &mut scratch)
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

#[allow(clippy::too_many_arguments)]
fn route_pipeline_with(
    graph: &Graph,
    classifier: &LandClassifier,
    traffic: Option<&Traffic>,
    router: &mut MarlinRouter,
    scratch: &mut ChaikinScratch,
    from: [f64; 2],
    to: [f64; 2],
    penalty: f32,
) -> Option<RoutedPath> {
    let mut route = router.find_route(graph, classifier, from[0], from[1], to[0], to[1], penalty)?;
    let mut los = los::simplify(&route.path, &route.on_lane, classifier, 0.5);
    // Busy lanes may shape a route, not send it the long way round. Compared
    // once straightened: a raw path zigzags over open-water cells. The plain
    // search only runs when the fleet's route could be a detour at all.
    let fleet_km = line_km(&los);
    if is_detour(fleet_km, haversine_km(from[0], from[1], to[0], to[1])) {
        if let Some(plain) = router.find_route_priced(graph, classifier, from, to, penalty, Pricing::Plain) {
            let plain_los = los::simplify(&plain.path, &plain.on_lane, classifier, 0.5);
            if is_detour(fleet_km, line_km(&plain_los)) {
                route = plain;
                los = plain_los;
            }
        }
    }
    if let Some(traffic) = traffic {
        los = straighten(los, classifier, traffic);
    }
    let smoothed = chaikin_smooth_with(&los, 4, classifier, scratch);
    Some(RoutedPath {
        raw: route.path,
        distance_km: line_km(&smoothed),
        los,
        smoothed,
        nodes_explored: route.nodes_explored,
    })
}

/// Route and run the full simplification pipeline. Both HTTP handlers and the
/// route-quality tests go through here, so a test never checks a path the
/// server would not actually return.
#[allow(dead_code)]
pub fn route_pipeline(
    graph: &Graph,
    classifier: &LandClassifier,
    traffic: Option<&Traffic>,
    router: &mut MarlinRouter,
    from: [f64; 2],
    to: [f64; 2],
    penalty: f32,
) -> Option<RoutedPath> {
    let mut scratch = ChaikinScratch::default();
    route_pipeline_with(graph, classifier, traffic, router, &mut scratch, from, to, penalty)
}

/// Geodesic length of a polyline in km.
pub fn line_km(line: &[[f64; 2]]) -> f64 {
    line.windows(2).map(|w| haversine_km(w[0][0], w[0][1], w[1][0], w[1][1])).sum()
}

fn make_feature<'a>(
    coords: &'a [[f64; 2]],
    name: &'static str,
    color: &'static str,
    summary: Option<&Summary>,
) -> GeoJsonFeature<'a> {
    GeoJsonFeature {
        r#type: "Feature",
        geometry: GeoJsonGeometry {
            r#type: "LineString",
            coordinates: coords,
        },
        properties: FeatureProps {
            name,
            color,
            point_count: coords.len(),
            distance_km: summary.map(|s| s.distance_km),
            nodes_explored: summary.map(|s| s.nodes_explored),
            time_ms: summary.map(|s| s.time_ms),
            legs: summary.and_then(|s| s.legs),
        },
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

fn collection_json(
    raw: &[[f64; 2]],
    los: &[[f64; 2]],
    smoothed: &[[f64; 2]],
    summary: &Summary,
    final_only: bool,
) -> Vec<u8> {
    let total_pts = if final_only {
        smoothed.len()
    } else {
        raw.len() + los.len() + smoothed.len()
    };
    let features = if final_only {
        vec![make_feature(smoothed, "final", "#ff4444", Some(summary))]
    } else {
        vec![
            make_feature(raw, "raw", "#ff6600", Some(summary)),
            make_feature(los, "los", "#00ccff", None),
            make_feature(smoothed, "final", "#ff4444", None),
        ]
    };
    let body = GeoJsonCollection { r#type: "FeatureCollection", features };
    let mut buf = Vec::with_capacity(total_pts * 42 + 512);
    serde_json::to_writer(&mut buf, &body).unwrap();
    buf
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
            state.routers.with_scratch(|router, scratch| {
                route_pipeline_with(&state.graph, &state.classifier, state.traffic.as_ref(), router, scratch, from, to, penalty)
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

            let summary = Summary {
                distance_km: r.distance_km.round() as u64,
                nodes_explored: r.nodes_explored,
                time_ms: total_ms as u64,
                legs: None,
            };
            let bytes = collection_json(&r.raw, &r.los, &r.smoothed, &summary, final_only);
            (StatusCode::OK, [(header::CONTENT_TYPE, "application/json")], bytes).into_response()
        }
    }
}

struct MultiRoute {
    raw: Vec<[f64; 2]>,
    los: Vec<[f64; 2]>,
    smoothed: Vec<[f64; 2]>,
    raw_pts: usize,
    los_pts: usize,
    distance_km: f64,
    nodes_explored: usize,
}

fn route_multi(state: &AppState, ports: &[[f64; 2]], penalty: f32, final_only: bool) -> Result<MultiRoute, usize> {
    let mut out = MultiRoute {
        raw: Vec::new(),
        los: Vec::new(),
        smoothed: Vec::new(),
        raw_pts: 0,
        los_pts: 0,
        distance_km: 0.0,
        nodes_explored: 0,
    };
    let mut anchor_lon: Option<f64> = None;

    for (i, leg) in ports.windows(2).enumerate() {
        let routed = state.legs.get_or_route(leg[0], leg[1], penalty, || {
            state.routers.with_scratch(|router, scratch| {
                route_pipeline_with(&state.graph, &state.classifier, state.traffic.as_ref(), router, scratch, leg[0], leg[1], penalty)
            })
        });
        let Some(mut r) = routed else { return Err(i + 1) };

        if let (Some(a), Some(first)) = (anchor_lon, r.smoothed.first().or_else(|| r.raw.first()).copied()) {
            let shift = ((a - first[0]) / 360.0).round() * 360.0;
            if shift != 0.0 {
                if final_only {
                    for p in &mut r.smoothed {
                        p[0] += shift;
                    }
                } else {
                    for p in r.raw.iter_mut().chain(r.los.iter_mut()).chain(r.smoothed.iter_mut()) {
                        p[0] += shift;
                    }
                }
            }
        }
        anchor_lon = r.smoothed.last().or_else(|| r.raw.last()).map(|p| p[0]);

        let skip = usize::from(i > 0);
        out.raw_pts += r.raw.len().saturating_sub(skip);
        out.los_pts += r.los.len().saturating_sub(skip);
        if !final_only {
            out.raw.extend_from_slice(&r.raw[skip.min(r.raw.len())..]);
            out.los.extend_from_slice(&r.los[skip.min(r.los.len())..]);
        }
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
    let result = tokio::task::spawn_blocking(move || route_multi(&state, &ports, penalty, final_only)).await;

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
        legs, r.raw_pts, r.los_pts, r.smoothed.len(),
        r.distance_km as u64, total_ms
    );

    let summary = Summary {
        distance_km: r.distance_km.round() as u64,
        nodes_explored: r.nodes_explored,
        time_ms: total_ms as u64,
        legs: Some(legs),
    };
    let bytes = collection_json(&r.raw, &r.los, &r.smoothed, &summary, final_only);
    (StatusCode::OK, [(header::CONTENT_TYPE, "application/json")], bytes).into_response()
}

#[derive(Deserialize)]
struct CoastBody {
    line: Vec<[f64; 2]>,
    #[serde(rename = "stepKm")]
    step_km: Option<f64>,
}

/// Longest line a coast profile accepts, and most samples it will take.
const COAST_MAX_POINTS: usize = 50_000;
const COAST_MAX_SAMPLES: f64 = 40_000.0;

/// Distance to the nearest land off each beam, sampled along a route line the
/// caller already has (usually the `final` geometry of `/route/multi`).
async fn coast_handler(
    State(state): State<Arc<AppState>>,
    Json(body): Json<CoastBody>,
) -> Response {
    if body.line.len() < 2 || body.line.len() > COAST_MAX_POINTS {
        return (StatusCode::BAD_REQUEST, Json(serde_json::json!({"error": "Line needs 2 to 50000 points"})))
            .into_response();
    }
    let length: f64 = body.line.windows(2).map(|w| haversine_km(w[0][0], w[0][1], w[1][0], w[1][1])).sum();
    let step = body.step_km.unwrap_or(2.0).clamp(0.5, 50.0).max(length / COAST_MAX_SAMPLES);
    let line = body.line;
    let result = tokio::task::spawn_blocking(move || crate::coast::profile(&state.classifier, &line, step)).await;
    match result {
        Ok(p) => Json(serde_json::json!({
            "stepKm": p.step_km,
            "maxKm": crate::coast::MAX_KM,
            "none": crate::coast::NONE,
            "port": p.port,
            "starboard": p.starboard,
        }))
        .into_response(),
        Err(_) => (StatusCode::INTERNAL_SERVER_ERROR, Json(serde_json::json!({"error": "Profile failed"}))).into_response(),
    }
}

pub async fn run(state: Arc<AppState>) {
    let cors = CorsLayer::permissive();

    let app = Router::new()
        .route("/", get(viewer_handler))
        .route("/viewer", get(viewer_handler))
        .route("/route", get(route_handler))
        .route("/route/multi", post(multi_route_handler))
        .route("/coast", post(coast_handler))
        .layer(cors)
        .with_state(state);

    let port = std::env::var("PORT").unwrap_or_else(|_| "3001".into());
    let addr = format!("0.0.0.0:{}", port);
    let listener = tokio::net::TcpListener::bind(&addr).await.unwrap();
    println!("   Viewer: http://localhost:{}/viewer", port);
    serve_until(listener, app, stop_signal()).await;
}

/// Serve until `stop` resolves, then take no new connections and finish the
/// requests in progress. A deploy stops the old copy while the new one already
/// answers, so a request cut off here would be the only one it loses.
async fn serve_until(listener: tokio::net::TcpListener, app: Router, stop: impl Future<Output = ()> + Send + 'static) {
    axum::serve(listener, app).with_graceful_shutdown(stop).await.unwrap();
}

/// Resolves on SIGTERM (`docker stop`) or Ctrl-C.
async fn stop_signal() {
    use tokio::signal::unix::{SignalKind, signal};
    let mut term = signal(SignalKind::terminate()).expect("SIGTERM handler");
    tokio::select! {
        _ = term.recv() => {}
        _ = tokio::signal::ctrl_c() => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[tokio::test]
    async fn a_request_in_progress_survives_the_stop() {
        use tokio::io::{AsyncReadExt, AsyncWriteExt};
        let slow = Router::new().route("/", get(|| async {
            tokio::time::sleep(std::time::Duration::from_millis(300)).await;
            "done"
        }));
        let listener = tokio::net::TcpListener::bind("127.0.0.1:0").await.unwrap();
        let addr = listener.local_addr().unwrap();
        let (stop, stopped) = tokio::sync::oneshot::channel::<()>();
        let server = tokio::spawn(serve_until(listener, slow, async { stopped.await.unwrap() }));

        let mut c = tokio::net::TcpStream::connect(addr).await.unwrap();
        c.write_all(b"GET / HTTP/1.1\r\nHost: x\r\n\r\n").await.unwrap();
        tokio::time::sleep(std::time::Duration::from_millis(100)).await;
        stop.send(()).unwrap();

        let mut reply = String::new();
        c.read_to_string(&mut reply).await.unwrap();
        assert!(reply.starts_with("HTTP/1.1 200") && reply.ends_with("done"), "{reply}");
        server.await.unwrap();
        assert!(tokio::net::TcpStream::connect(addr).await.is_err(), "still listening");
    }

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
