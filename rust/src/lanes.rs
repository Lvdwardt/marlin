use crate::land::LandClassifier;
use serde::Deserialize;
use std::collections::HashMap;
use std::io::Read;

/// File the graph builder reads lanes from, next to the land data.
pub const LANES_FILE: &str = "ais-lanes.geojson.gz";

/// A lane cruise ships actually sail, traced from AIS fixes by
/// `scripts/ais_lanes.py`.
pub type Lane = Vec<[f64; 2]>;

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
            coordinates
        })
        .filter(|l| l.len() >= 2)
        .collect())
}

/// Side of the tiles `near_land` looks at, in degrees.
const TILE_DEG: f64 = 0.25;
const RASTER_STEP_DEG: f64 = 0.02;

/// Remembers which `TILE_DEG` tiles hold any land, so a lane point can ask
/// whether land is within about one tile (25–55 km).
pub struct NearLand<'a> {
    classifier: &'a LandClassifier,
    tiles: HashMap<(i32, i32), bool>,
}

impl<'a> NearLand<'a> {
    pub fn new(classifier: &'a LandClassifier) -> Self {
        Self { classifier, tiles: HashMap::new() }
    }

    fn tile_has_land(&mut self, key: (i32, i32)) -> bool {
        let classifier = self.classifier;
        *self.tiles.entry(key).or_insert_with(|| {
            let steps = (TILE_DEG / RASTER_STEP_DEG).round() as i32;
            let (lon0, lat0) = (key.0 as f64 * TILE_DEG - 180.0, key.1 as f64 * TILE_DEG - 90.0);
            (0..steps).any(|i| {
                (0..steps).any(|j| {
                    classifier.is_land(
                        lon0 + (i as f64 + 0.5) * RASTER_STEP_DEG,
                        lat0 + (j as f64 + 0.5) * RASTER_STEP_DEG,
                    )
                })
            })
        })
    }

    /// True when land lies in the tile holding `p` or one of its eight neighbours.
    pub fn near(&mut self, p: [f64; 2]) -> bool {
        let col = ((p[0] + 180.0) / TILE_DEG).floor() as i32;
        let row = ((p[1] + 90.0) / TILE_DEG).floor() as i32;
        let cols = (360.0 / TILE_DEG) as i32;
        (-1..=1).any(|dc| (-1..=1).any(|dr| self.tile_has_land(((col + dc).rem_euclid(cols), row + dr))))
    }
}

/// The coastal stretches of `lanes`, densified to points at most `step_km`
/// apart. Stretches out at sea are dropped: there the traced line is noise
/// around the great circle the router draws anyway.
pub fn coastal_runs(classifier: &LandClassifier, lanes: &[Lane], step_km: f64) -> Vec<Vec<[f64; 2]>> {
    let mut near = NearLand::new(classifier);
    let mut out = Vec::new();
    for lane in lanes {
        let mut run: Vec<[f64; 2]> = Vec::new();
        for (i, w) in lane.windows(2).enumerate() {
            let km = crate::router::haversine_km(w[0][0], w[0][1], w[1][0], w[1][1]);
            let steps = ((km / step_km).ceil() as usize).max(1);
            for k in usize::from(i > 0)..=steps {
                let t = k as f64 / steps as f64;
                let p = [w[0][0] + (w[1][0] - w[0][0]) * t, w[0][1] + (w[1][1] - w[0][1]) * t];
                if near.near(p) {
                    run.push(p);
                } else if !run.is_empty() {
                    out.push(std::mem::take(&mut run));
                }
            }
        }
        if run.len() >= 2 {
            out.push(run);
        }
    }
    out.retain(|r| r.len() >= 2);
    out
}
