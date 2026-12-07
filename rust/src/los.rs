use crate::land::LandClassifier;
use crate::router::BERTH_KM;

/// Line-of-sight path simplification — forward greedy with bbox fast-path.
///
/// For each anchor point, scans forward as far as possible while the
/// straight-line segment stays in open water. Open-ocean segments cost O(1)
/// (just a bbox R-tree query). Only coastal segments pay the 1km sampling cost.
pub fn simplify(
    path: &[[f64; 2]],
    on_lane: &[bool],
    classifier: &LandClassifier,
    _interval_km: f64,
) -> Vec<[f64; 2]> {
    if path.len() <= 2 {
        return path.to_vec();
    }

    let mut result = vec![path[0]];
    let mut current = 0;
    let n = path.len();
    let corridor_land = corridor_land_prefix_opt(path, classifier);
    let mut lane_prefix = Vec::with_capacity(n + 1);
    lane_prefix.push(0u32);
    for &lane in on_lane {
        lane_prefix.push(lane_prefix.last().copied().unwrap_or(0) + u32::from(lane));
    }

    while current < n - 1 {
        let mut best = current + 1;

        for j in (current + 2)..n {
            if lane_prefix[j] > lane_prefix[current + 1]
                && !keeps_to_lanes(&path[current..=j], &on_lane[current..=j])
            {
                break;
            }
            let replaced = corridor_land
                .as_ref()
                .map_or(0.0, |c| c[j] - c[current]);
            if can_skip(&path[current], &path[j], classifier, current == 0, j == n - 1)
                && !adds_corridor_land(classifier, path[current], path[j], replaced)
            {
                best = j;
            } else {
                break;
            }
        }

        result.push(path[best]);
        current = best;
    }

    result
}

/// How far a straightened line may pass from a lane node it replaces.
pub const LANE_KEEP_KM: f64 = 0.3;

/// True when the chord from the first to the last point of `stretch` passes
/// within `LANE_KEEP_KM` of every lane node in between, so straightening the
/// stretch does not pull the route off the lane ships sail.
pub fn keeps_to_lanes(stretch: &[[f64; 2]], on_lane: &[bool]) -> bool {
    let (a, b) = (stretch[0], stretch[stretch.len() - 1]);
    let k = ((a[1] + b[1]) / 2.0).to_radians().cos();
    let (dx, dy) = ((b[0] - a[0]) * k, b[1] - a[1]);
    let len2 = dx * dx + dy * dy;
    let inv_len2 = if len2 > 0.0 { 1.0 / len2 } else { 0.0 };
    let limit2 = (LANE_KEEP_KM / 111.0) * (LANE_KEEP_KM / 111.0);
    stretch
        .iter()
        .zip(on_lane)
        .skip(1)
        .take(stretch.len().saturating_sub(2))
        .filter(|(_, lane)| **lane)
        .all(|(p, _)| {
            let (px, py) = ((p[0] - a[0]) * k, p[1] - a[1]);
            let t = ((px * dx + py * dy) * inv_len2).clamp(0.0, 1.0);
            let ex = px - t * dx;
            let ey = py - t * dy;
            ex * ex + ey * ey <= limit2
        })
}

pub(crate) fn corridor_land_prefix_opt(path: &[[f64; 2]], classifier: &LandClassifier) -> Option<Vec<f64>> {
    if !path.windows(2).any(|w| classifier.near_corridor(w[0], w[1])) {
        return None;
    }
    Some(corridor_land_prefix(path, classifier))
}

/// Running total of the polygon land each segment of `path` covers inside
/// carved corridors, which count as water. Entry `i` is the total up to point `i`.
pub fn corridor_land_prefix(path: &[[f64; 2]], classifier: &LandClassifier) -> Vec<f64> {
    let mut out = Vec::with_capacity(path.len());
    out.push(0.0);
    for w in path.windows(2) {
        let km = if classifier.near_corridor(w[0], w[1]) { classifier.polygon_land_km(w[0], w[1]) } else { 0.0 };
        out.push(out.last().copied().unwrap_or(0.0) + km);
    }
    out
}

/// True when the straight line `a`→`b` would draw over more polygon land than
/// the stretch of path it replaces. Corridors are drawn wider than the fjords
/// and rivers they follow, so a shortcut that stays inside one can still cut a
/// bend across land; this keeps simplification from adding any.
pub fn adds_corridor_land(classifier: &LandClassifier, a: [f64; 2], b: [f64; 2], replaced_km: f64) -> bool {
    const SLACK_KM: f64 = 0.05;
    classifier.near_corridor(a, b) && classifier.polygon_land_km(a, b) > replaced_km + SLACK_KM
}

/// Returns true if a straight line from `from` → `to` stays in water.
///
/// Fast path: if the bounding box contains no land → O(1), returns true.
/// Coastal path: 1km sampling with ±3km perpendicular band (quality-safe),
/// then an exact crossing test, because the raster misses islands thinner than
/// a cell. Long lines near land are split into ≤100km chunks (each gets the
/// fast path first). A flagged end is a port pin and gets the berth allowance.
pub fn can_skip(
    from: &[f64; 2],
    to: &[f64; 2],
    classifier: &LandClassifier,
    from_berth: bool,
    to_berth: bool,
) -> bool {
    if classifier.is_open_water_segment(*from, *to) {
        return true;
    }
    raster_clear(from, to, classifier)
        && classifier.drawn_segment_clear(*from, *to, from_berth, to_berth, BERTH_KM)
}

pub(crate) fn raster_clear(from: &[f64; 2], to: &[f64; 2], classifier: &LandClassifier) -> bool {
    let dlon = to[0] - from[0];
    let dlat = to[1] - from[1];
    let approx_km = (dlon * dlon + dlat * dlat).sqrt() * 111.0;

    if approx_km < 12.0 {
        if sample_line(from[0], from[1], dlon, dlat, approx_km, classifier, 1.0) {
            return true;
        }
        let (min_lon, max_lon) = if from[0] < to[0] { (from[0], to[0]) } else { (to[0], from[0]) };
        let (min_lat, max_lat) = if from[1] < to[1] { (from[1], to[1]) } else { (to[1], from[1]) };
        return !classifier.overlaps_land(min_lon, min_lat, max_lon, max_lat);
    }

    let (min_lon, max_lon) = if from[0] < to[0] { (from[0], to[0]) } else { (to[0], from[0]) };
    let (min_lat, max_lat) = if from[1] < to[1] { (from[1], to[1]) } else { (to[1], from[1]) };

    if !classifier.overlaps_land(min_lon, min_lat, max_lon, max_lat) {
        return true;
    }

    if approx_km < 200.0 {
        return sample_line(from[0], from[1], dlon, dlat, approx_km, classifier, 1.0);
    }

    let num_segments = (approx_km / 100.0).ceil() as usize;
    for s in 0..num_segments {
        let t0 = s as f64 / num_segments as f64;
        let t1 = ((s + 1) as f64 / num_segments as f64).min(1.0);

        let s_lon1 = from[0] + t0 * dlon;
        let s_lat1 = from[1] + t0 * dlat;
        let s_lon2 = from[0] + t1 * dlon;
        let s_lat2 = from[1] + t1 * dlat;

        if classifier.is_open_water_segment([s_lon1, s_lat1], [s_lon2, s_lat2]) {
            continue;
        }

        let (min_lon, max_lon) = if s_lon1 < s_lon2 { (s_lon1, s_lon2) } else { (s_lon2, s_lon1) };
        let (min_lat, max_lat) = if s_lat1 < s_lat2 { (s_lat1, s_lat2) } else { (s_lat2, s_lat1) };

        if !classifier.overlaps_land(min_lon, min_lat, max_lon, max_lat) {
            continue;
        }

        let seg_dlon = s_lon2 - s_lon1;
        let seg_dlat = s_lat2 - s_lat1;
        let seg_km = (seg_dlon * seg_dlon + seg_dlat * seg_dlat).sqrt() * 111.0;

        if !sample_line(s_lon1, s_lat1, seg_dlon, seg_dlat, seg_km, classifier, 1.0) {
            return false;
        }
    }

    true
}

#[inline]
fn sample_line(
    lon1: f64, lat1: f64,
    dlon: f64, dlat: f64,
    approx_km: f64,
    classifier: &LandClassifier,
    interval_km: f64,
) -> bool {
    let n = (approx_km / interval_km).ceil().max(2.0) as usize;
    let line_len = (dlon * dlon + dlat * dlat).sqrt();
    let (perp_lon, perp_lat) = if line_len > 1e-10 {
        let offset = 0.027; // ~3km
        (-dlat / line_len * offset, dlon / line_len * offset)
    } else {
        (0.0, 0.0)
    };

    for i in 1..n {
        let t = i as f64 / n as f64;
        let cx = lon1 + t * dlon;
        let cy = lat1 + t * dlat;
        if classifier.is_land(cx, cy)
            || classifier.is_land(cx + perp_lon, cy + perp_lat)
            || classifier.is_land(cx - perp_lon, cy - perp_lat)
        {
            return false;
        }
    }
    true
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn sliver_island() -> LandClassifier {
        let land = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[10.0,10.001],[10.5,10.001],[10.5,10.003],[10.0,10.003],[10.0,10.001]]]}}]}"#;
        let mut d = std::env::temp_dir();
        d.push("los_sliver");
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("land.geojson.json");
        std::fs::write(&p, land).unwrap();
        let _ = std::fs::remove_file(d.join("land.geojson.json.raster"));
        LandClassifier::load(p.to_str().unwrap()).unwrap()
    }

    #[test]
    fn straightening_keeps_close_to_the_lane_nodes_it_drops() {
        let bend = [[0.0, 0.0], [0.5, 0.05], [1.0, 0.0]];
        assert!(!keeps_to_lanes(&bend, &[false, true, false]), "5km off the lane");
        assert!(keeps_to_lanes(&bend, &[false, false, false]), "a cell node may be cut");
        assert!(keeps_to_lanes(&[[0.0, 0.0], [0.5, 0.002], [1.0, 0.0]], &[false, true, false]), "0.2km off is on the lane");
    }

    #[test]
    fn line_of_sight_does_not_cut_an_island_the_raster_misses() {
        let c = sliver_island();
        assert!(!c.is_land(10.25, 10.002), "fixture: the raster must not see the sliver");
        let path = [[10.25, 9.95], [10.55, 10.002], [10.25, 10.05]];
        assert_eq!(simplify(&path, &[false; 3], &c, 0.5).len(), 3);
    }
}
