//! What a passenger on each side of the ship can see: the distance to the
//! nearest land off the port and starboard beams, sampled along a route line.
//!
//! The line is walked at a fixed step. At every sample three rays go out on
//! each side (60°, 90° and 120° off the bow) and step outward 1 km at a time up
//! to `MAX_KM`. The first land hit on any ray is that side's distance. The
//! raster answers the far steps; steps close to the ship use the exact
//! polygons, because the raster seals narrow channels (it would put a ship in a
//! fjord on land) and misses islets.

use crate::land::LandClassifier;
use crate::router::haversine_km;

/// Farther than this, land is a smudge on the horizon, not a view.
pub const MAX_KM: u8 = 25;
/// Written for a side with no land within `MAX_KM`.
pub const NONE: u8 = 255;
/// Steps this close to the ship use the exact polygons instead of the raster.
const PRECISE_KM: f64 = 4.0;
const RAY_ANGLES: [f64; 3] = [60.0, 90.0, 120.0];
const KM_PER_DEG: f64 = 111.32;

pub struct CoastProfile {
    pub step_km: f64,
    /// Nearest land off the port beam per sample, km rounded up, or `NONE`.
    pub port: Vec<u8>,
    pub starboard: Vec<u8>,
}

fn offset(p: [f64; 2], bearing_deg: f64, km: f64) -> [f64; 2] {
    let b = bearing_deg.to_radians();
    let dlat = km * b.cos() / KM_PER_DEG;
    let cos_lat = p[1].to_radians().cos().max(0.01);
    let dlon = km * b.sin() / (KM_PER_DEG * cos_lat);
    [p[0] + dlon, p[1] + dlat]
}

/// Initial bearing a→b in degrees clockwise from north. Longitudes may be
/// unwrapped past ±180; only the difference matters.
fn bearing(a: [f64; 2], b: [f64; 2]) -> f64 {
    let (lat1, lat2) = (a[1].to_radians(), b[1].to_radians());
    let dlon = (b[0] - a[0]).to_radians();
    let y = dlon.sin() * lat2.cos();
    let x = lat1.cos() * lat2.sin() - lat1.sin() * lat2.cos() * dlon.cos();
    y.atan2(x).to_degrees().rem_euclid(360.0)
}

fn land_at(c: &LandClassifier, p: [f64; 2], km: f64) -> bool {
    if km <= PRECISE_KM {
        c.is_land_precise(p[0], p[1])
    } else {
        c.is_land(p[0], p[1])
    }
}

/// Nearest land, in whole km, off one side of a ship at `p` heading `heading`.
fn side_distance(c: &LandClassifier, p: [f64; 2], heading: f64, sign: f64) -> u8 {
    for km in 1..=MAX_KM {
        let d = km as f64;
        for a in RAY_ANGLES {
            if land_at(c, offset(p, heading + sign * a, d), d) {
                return km;
            }
        }
    }
    NONE
}

/// Sample `line` every `step_km` and measure both beams at each sample.
/// The first sample sits at the start of the line, the last at or before its end.
pub fn profile(c: &LandClassifier, line: &[[f64; 2]], step_km: f64) -> CoastProfile {
    let step_km = step_km.clamp(0.5, 50.0);
    let mut out = CoastProfile { step_km, port: Vec::new(), starboard: Vec::new() };
    if line.len() < 2 {
        return out;
    }
    let mut next = 0.0;
    let mut walked = 0.0;
    for w in line.windows(2) {
        let (a, b) = (w[0], w[1]);
        let len = haversine_km(a[0], a[1], b[0], b[1]);
        if len <= 1e-9 {
            continue;
        }
        let heading = bearing(a, b);
        while next <= walked + len {
            let t = (next - walked) / len;
            let p = [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
            out.port.push(side_distance(c, p, heading, -1.0));
            out.starboard.push(side_distance(c, p, heading, 1.0));
            next += step_km;
        }
        walked += len;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn classifier(name: &str, geo: &str) -> LandClassifier {
        let mut path = std::env::temp_dir();
        path.push(name);
        fs::write(&path, geo).unwrap();
        let _ = fs::remove_file(format!("{}.raster", path.to_str().unwrap()));
        LandClassifier::load(path.to_str().unwrap()).unwrap()
    }

    /// A ship sailing north along a coast that lies 10 km to its east has land
    /// to starboard and open sea to port.
    #[test]
    fn land_to_the_east_is_starboard_when_heading_north() {
        // Coast: everything east of lon 0.09 (~10 km at the equator), lat -1..2.
        let c = classifier(
            "coast_test_east.geojson.json",
            r#"{"features":[{"geometry":{"type":"Polygon","coordinates":[[[0.09,-1.0],[2.0,-1.0],[2.0,2.0],[0.09,2.0],[0.09,-1.0]]]}}]}"#,
        );
        let p = profile(&c, &[[0.0, 0.0], [0.0, 0.5]], 5.0);
        assert!(!p.port.is_empty());
        assert_eq!(p.port.len(), p.starboard.len());
        for (port, stbd) in p.port.iter().zip(&p.starboard) {
            assert_eq!(*port, NONE, "port faces open sea");
            assert!((9..=12).contains(stbd), "starboard land ~10 km, got {stbd}");
        }
        // Sailing south past the same coast flips the sides.
        let back = profile(&c, &[[0.0, 0.5], [0.0, 0.0]], 5.0);
        assert!(back.port.iter().all(|d| (9..=12).contains(d)));
        assert!(back.starboard.iter().all(|d| *d == NONE));
    }

    #[test]
    fn open_ocean_has_no_land_on_either_side() {
        let c = classifier(
            "coast_test_far.geojson.json",
            r#"{"features":[{"geometry":{"type":"Polygon","coordinates":[[[50.0,0.0],[51.0,0.0],[51.0,1.0],[50.0,1.0],[50.0,0.0]]]}}]}"#,
        );
        let p = profile(&c, &[[-30.0, 10.0], [-29.0, 10.0]], 10.0);
        assert_eq!(p.port.len(), 11);
        assert!(p.port.iter().chain(&p.starboard).all(|d| *d == NONE));
    }

    #[test]
    fn samples_follow_the_step_along_the_whole_line() {
        let c = classifier(
            "coast_test_step.geojson.json",
            r#"{"features":[{"geometry":{"type":"Polygon","coordinates":[[[50.0,0.0],[51.0,0.0],[51.0,1.0],[50.0,1.0],[50.0,0.0]]]}}]}"#,
        );
        // Three segments, ~111 km each along the equator.
        let line = [[-30.0, 0.0], [-29.0, 0.0], [-28.0, 0.0], [-27.0, 0.0]];
        let p = profile(&c, &line, 2.0);
        let total = 3.0 * haversine_km(0.0, 0.0, 1.0, 0.0);
        assert_eq!(p.port.len(), (total / 2.0).floor() as usize + 1);
    }

    #[test]
    fn bearing_handles_the_antimeridian() {
        let east = bearing([179.9, 0.0], [180.1, 0.0]);
        assert!((east - 90.0).abs() < 0.01, "{east}");
        let west = bearing([-179.9, 0.0], [-180.1, 0.0]);
        assert!((west - 270.0).abs() < 0.01, "{west}");
    }
}
