use crate::land::LandClassifier;
use serde::Deserialize;
use std::collections::HashMap;
use std::io::Read;

/// File the graph builder reads lanes from, next to the land data.
pub const LANES_FILE: &str = "ais-lanes.geojson.gz";

/// A lane cruise ships actually sail, traced from AIS fixes by
/// `scripts/ais_lanes.py`, with how many distinct ship-days sailed it.
#[derive(Clone, Debug)]
pub struct Lane {
    pub points: Vec<[f64; 2]>,
    pub passages: u32,
    /// A stretch out at sea, far from land (`coastal_runs`).
    pub offshore: bool,
}

#[derive(Deserialize)]
struct FeatureCollection {
    features: Vec<Feature>,
}

#[derive(Deserialize)]
struct Feature {
    properties: Props,
    geometry: Geometry,
}

#[derive(Deserialize)]
struct Props {
    passages: u32,
}

#[derive(Deserialize)]
#[serde(tag = "type")]
enum Geometry {
    LineString { coordinates: Vec<[f64; 2]> },
}

/// Load the lanes with at least `min_passages` (distinct ship-days, median
/// along the lane) from a gzipped GeoJSON FeatureCollection of LineStrings.
/// A missing file means no lanes.
pub fn load(path: &str, min_passages: u32) -> Result<Vec<Lane>, Box<dyn std::error::Error>> {
    if !std::path::Path::new(path).exists() {
        return Ok(Vec::new());
    }
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut text)?;
    let fc: FeatureCollection = serde_json::from_str(&text)?;
    Ok(fc
        .features
        .into_iter()
        .filter(|f| f.properties.passages >= min_passages)
        .map(|f| {
            let Geometry::LineString { coordinates } = f.geometry;
            Lane { points: coordinates, passages: f.properties.passages, offshore: false }
        })
        .filter(|l| l.points.len() >= 2)
        .collect())
}

/// Side of the tiles `near_land` looks at, in degrees.
const TILE_DEG: f64 = 0.25;
const RASTER_STEP_DEG: f64 = 0.02;
/// Land cells (about 2 km across) within a tile's reach that make a coast.
/// Fewer is a lone rock in open sea: the lane past the Savage Islands is an
/// ocean lane, and priced as a coastal one it bent every route from Madeira to
/// Lanzarote and Fuerteventura 30 km out of its way.
const COAST_CELLS: u32 = 5;

/// Remembers how much land each `TILE_DEG` tile holds, so a lane point can ask
/// whether a coast is within about one tile (25–55 km).
pub struct NearLand<'a> {
    classifier: &'a LandClassifier,
    tiles: HashMap<(i32, i32), u32>,
}

impl<'a> NearLand<'a> {
    pub fn new(classifier: &'a LandClassifier) -> Self {
        Self { classifier, tiles: HashMap::new() }
    }

    fn tile_land(&mut self, key: (i32, i32)) -> u32 {
        let classifier = self.classifier;
        *self.tiles.entry(key).or_insert_with(|| {
            let steps = (TILE_DEG / RASTER_STEP_DEG).round() as i32;
            let (lon0, lat0) = (key.0 as f64 * TILE_DEG - 180.0, key.1 as f64 * TILE_DEG - 90.0);
            (0..steps)
                .flat_map(|i| (0..steps).map(move |j| (i, j)))
                .filter(|&(i, j)| {
                    classifier.is_land(
                        lon0 + (i as f64 + 0.5) * RASTER_STEP_DEG,
                        lat0 + (j as f64 + 0.5) * RASTER_STEP_DEG,
                    )
                })
                .count() as u32
        })
    }

    /// True when the tile holding `p` and its eight neighbours hold a coast.
    pub fn near(&mut self, p: [f64; 2]) -> bool {
        let col = ((p[0] + 180.0) / TILE_DEG).floor() as i32;
        let row = ((p[1] + 90.0) / TILE_DEG).floor() as i32;
        let cols = (360.0 / TILE_DEG) as i32;
        let mut land = 0;
        for dc in -1..=1 {
            for dr in -1..=1 {
                land += self.tile_land(((col + dc).rem_euclid(cols), row + dr));
                if land >= COAST_CELLS {
                    return true;
                }
            }
        }
        false
    }
}

/// Lanes sailed at least this often are kept out at sea too, as `offshore`
/// stretches that pull gently (`graph_builder::OFFSHORE_LANE_COST`). Fainter
/// ones are noise around the great circle the router draws anyway. Without
/// them a crossing the fleet sails costs more than the coastal lanes around
/// it, and the coast wins.
pub const OFFSHORE_LANE_PASSAGES: u32 = 10;

/// The stretches of `lanes` the graph carries, densified to points at most
/// `step_km` apart, each keeping its lane's passages: near land always, and
/// out at sea, marked `offshore`, for lanes sailed `OFFSHORE_LANE_PASSAGES`
/// times or more. A lane that runs from the coast out to sea is split where it
/// leaves, the two stretches sharing that point.
pub fn coastal_runs(classifier: &LandClassifier, lanes: &[Lane], step_km: f64) -> Vec<Lane> {
    let mut near = NearLand::new(classifier);
    let mut out = Vec::new();
    for lane in lanes {
        let keep_far = lane.passages >= OFFSHORE_LANE_PASSAGES;
        let mut run: Vec<[f64; 2]> = Vec::new();
        let mut run_far = false;
        let mut push = |run: Vec<[f64; 2]>, offshore: bool| {
            if run.len() >= 2 {
                out.push(Lane { points: run, passages: lane.passages, offshore });
            }
        };
        for (i, w) in lane.points.windows(2).enumerate() {
            let km = crate::router::haversine_km(w[0][0], w[0][1], w[1][0], w[1][1]);
            let steps = ((km / step_km).ceil() as usize).max(1);
            for k in usize::from(i > 0)..=steps {
                let t = k as f64 / steps as f64;
                let p = [w[0][0] + (w[1][0] - w[0][0]) * t, w[0][1] + (w[1][1] - w[0][1]) * t];
                let far = !near.near(p);
                if far && !keep_far {
                    push(std::mem::take(&mut run), run_far);
                    continue;
                }
                if far != run_far && !run.is_empty() {
                    let last = run[run.len() - 1];
                    push(std::mem::replace(&mut run, vec![last]), run_far);
                }
                run_far = far;
                run.push(p);
            }
        }
        push(run, run_far);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[ignore = "needs the land data"]
    fn a_lone_rock_is_not_a_coast() {
        let dir = std::env::var("SEA_ROUTER_DATA").unwrap_or_else(|_| "../data".into());
        let c = LandClassifier::load(&format!("{dir}/osm_land_simplified.geojson.json")).expect("land data not found");
        let mut near = NearLand::new(&c);
        assert!(!near.near([-15.92, 30.0]), "Savage Islands");
        for (p, name) in [
            ([-13.42, 29.0], "Lanzarote"),
            ([-64.7, 32.4], "Bermuda"),
            ([-6.4, 49.85], "Isles of Scilly"),
            ([-32.4, -3.85], "Fernando de Noronha"),
            ([-79.3, 25.75], "Bimini"),
            ([25.35, 36.4], "Santorini"),
            ([-134.4, 58.2], "Juneau"),
        ] {
            assert!(near.near(p), "{name}");
        }
    }
}
