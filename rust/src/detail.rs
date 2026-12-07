//! Full-detail OpenStreetMap land around ports and corridors.
//!
//! The simplified land polygons are fine at sea but fill dock basins and drop
//! moles and islets. This holds the full-detail coastline for a zone around
//! every port and corridor, indexed by a fixed grid of cells, so the exact land
//! tests can answer from it there and fall back to the simplified set
//! elsewhere. Each cell stores whether its centre is land and the coastline
//! segments that touch it; a point's state is the centre's state flipped once
//! per segment crossed on the way to it. Nothing is built at load time.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{BufReader, BufWriter, Read, Write};

/// Grid cell size in degrees, about 3.5km.
pub const CELL_DEG: f64 = 1.0 / 32.0;
const COLS: i64 = 360 * 32;
const ROWS: i64 = 180 * 32;
const SCALE: f64 = 1e7;
const MAGIC: u64 = 0x3154_4544_4C52_414D;
/// A stretch of a segment as `(t0, t1)` fractions of the way along it.
pub type Run = (f64, f64);
const VERSION: u32 = 1;

pub struct DetailLand {
    keys: Vec<u32>,
    center_land: Vec<bool>,
    starts: Vec<u32>,
    refs: Vec<u32>,
    segs: Vec<[i32; 4]>,
    coarse: Vec<bool>,
}

/// What a build produced, for logging.
pub struct BuildStats {
    pub cells: usize,
    pub segments: usize,
    pub bytes: u64,
}

fn key_of(lon: f64, lat: f64) -> Option<u32> {
    let col = ((lon + 180.0) / CELL_DEG).floor() as i64;
    let row = ((lat + 90.0) / CELL_DEG).floor() as i64;
    ((0..COLS).contains(&col) && (0..ROWS).contains(&row)).then(|| (row * COLS + col) as u32)
}

fn coarse_of(lon: f64, lat: f64) -> Option<usize> {
    let col = (lon + 180.0).floor() as i64;
    let row = (lat + 90.0).floor() as i64;
    ((0..360).contains(&col) && (0..180).contains(&row)).then(|| (row * 360 + col) as usize)
}

fn center_of(key: u32) -> [f64; 2] {
    let (row, col) = ((key as i64) / COLS, (key as i64) % COLS);
    [
        -180.0 + (col as f64 + 0.5) * CELL_DEG,
        -90.0 + (row as f64 + 0.5) * CELL_DEG,
    ]
}

#[inline]
fn unpack(s: &[i32; 4]) -> ([f64; 2], [f64; 2]) {
    (
        [s[0] as f64 / SCALE, s[1] as f64 / SCALE],
        [s[2] as f64 / SCALE, s[3] as f64 / SCALE],
    )
}

#[inline]
fn lerp(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

/// The parameter values where `a`→`b` crosses a grid line of spacing `step`,
/// as consecutive `(t0, t1)` pieces covering [0, 1].
fn grid_pieces(a: [f64; 2], b: [f64; 2], step: f64, origin: [f64; 2]) -> Vec<(f64, f64)> {
    let mut ts = vec![0.0, 1.0];
    for axis in 0..2 {
        let (p, q) = (a[axis] - origin[axis], b[axis] - origin[axis]);
        if (q - p).abs() < 1e-15 {
            continue;
        }
        let (lo, hi) = (p.min(q), p.max(q));
        let mut k = (lo / step).floor() + 1.0;
        while k * step < hi {
            ts.push((k * step - p) / (q - p));
            k += 1.0;
        }
    }
    ts.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    ts.dedup_by(|x, y| (*x - *y).abs() < 1e-15);
    ts.windows(2).map(|w| (w[0], w[1])).filter(|(x, y)| y > x).collect()
}

/// Adjacent or overlapping `(t0, t1)` intervals merged, in order.
pub fn merge(mut runs: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    runs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(runs.len());
    for (s, e) in runs {
        match out.last_mut() {
            Some(last) if s <= last.1 + 1e-12 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

impl DetailLand {
    pub fn load(path: &str) -> Result<Self, Box<dyn std::error::Error>> {
        let mut buf = Vec::new();
        BufReader::new(fs::File::open(path)?).read_to_end(&mut buf)?;
        let mut at = 0usize;
        let mut take = |n: usize| -> Result<&[u8], Box<dyn std::error::Error>> {
            let s = buf.get(at..at + n).ok_or("truncated detail file")?;
            at += n;
            Ok(s)
        };
        let u64_at = |s: &[u8]| u64::from_le_bytes(s.try_into().unwrap());
        let u32_at = |s: &[u8]| u32::from_le_bytes(s.try_into().unwrap());
        if u64_at(take(8)?) != MAGIC {
            return Err("not a detail land file".into());
        }
        if u32_at(take(4)?) != VERSION {
            return Err("detail land version mismatch".into());
        }
        let n_keys = u64_at(take(8)?) as usize;
        let n_refs = u64_at(take(8)?) as usize;
        let n_segs = u64_at(take(8)?) as usize;
        let keys: Vec<u32> = take(n_keys * 4)?.chunks_exact(4).map(u32_at).collect();
        let center_land: Vec<bool> = take(n_keys)?.iter().map(|&b| b != 0).collect();
        let starts: Vec<u32> = take((n_keys + 1) * 4)?.chunks_exact(4).map(u32_at).collect();
        let refs: Vec<u32> = take(n_refs * 4)?.chunks_exact(4).map(u32_at).collect();
        let segs: Vec<[i32; 4]> = take(n_segs * 16)?
            .chunks_exact(16)
            .map(|c| {
                let v = |i: usize| i32::from_le_bytes(c[i * 4..i * 4 + 4].try_into().unwrap());
                [v(0), v(1), v(2), v(3)]
            })
            .collect();
        let mut coarse = vec![false; 360 * 180];
        for &k in &keys {
            let c = center_of(k);
            if let Some(i) = coarse_of(c[0], c[1]) {
                coarse[i] = true;
            }
        }
        Ok(DetailLand { keys, center_land, starts, refs, segs, coarse })
    }

    pub fn cell_count(&self) -> usize {
        self.keys.len()
    }

    pub fn segment_count(&self) -> usize {
        self.segs.len()
    }

    fn lookup(&self, key: u32) -> Option<usize> {
        self.keys.binary_search(&key).ok()
    }

    fn cell_segs(&self, i: usize) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
        self.refs[self.starts[i] as usize..self.starts[i + 1] as usize]
            .iter()
            .map(|&s| unpack(&self.segs[s as usize]))
    }

    fn state_in(&self, i: usize, p: [f64; 2]) -> bool {
        let c = center_of(self.keys[i]);
        let flips = self
            .cell_segs(i)
            .filter(|(r0, r1)| crate::land::crossing(c, p, *r0, *r1).is_some())
            .count();
        self.center_land[i] ^ (flips % 2 == 1)
    }

    /// Land or water at a point inside the detail zone, `None` outside it.
    /// Longitude must be in [-180, 180).
    pub fn contains(&self, lon: f64, lat: f64) -> Option<bool> {
        let i = self.lookup(key_of(lon, lat)?)?;
        Some(self.state_in(i, [lon, lat]))
    }

    /// True if any part of `a`→`b` (planar, longitudes in [-180, 180]) lies in
    /// the detail zone.
    pub fn touches(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        !self.coarse_pieces(a, b).is_empty()
    }

    fn coarse_pieces(&self, a: [f64; 2], b: [f64; 2]) -> Vec<(f64, f64)> {
        grid_pieces(a, b, 1.0, [-180.0, -90.0])
            .into_iter()
            .filter(|&(t0, t1)| {
                let m = lerp(a, b, (t0 + t1) / 2.0);
                coarse_of(m[0], m[1]).is_some_and(|i| self.coarse[i])
            })
            .collect()
    }

    /// The parts of `a`→`b` inside the detail zone, and the land runs within
    /// them, both as merged `(t0, t1)` fractions of the segment.
    pub fn runs(&self, a: [f64; 2], b: [f64; 2]) -> (Vec<Run>, Vec<Run>) {
        let mut covered = Vec::new();
        let mut land = Vec::new();
        for (c0, c1) in self.coarse_pieces(a, b) {
            let (ca, cb) = (lerp(a, b, c0), lerp(a, b, c1));
            for (f0, f1) in grid_pieces(ca, cb, CELL_DEG, [-180.0, -90.0]) {
                let (t0, t1) = (c0 + f0 * (c1 - c0), c0 + f1 * (c1 - c0));
                let tm = (t0 + t1) / 2.0;
                let m = lerp(a, b, tm);
                let Some(i) = key_of(m[0], m[1]).and_then(|k| self.lookup(k)) else {
                    continue;
                };
                covered.push((t0, t1));
                let mut xs: Vec<f64> = self
                    .cell_segs(i)
                    .filter_map(|(r0, r1)| crate::land::crossing(a, b, r0, r1))
                    .filter(|&t| t >= t0 && t < t1)
                    .collect();
                xs.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                let before_mid = xs.iter().filter(|&&x| x < tm).count();
                let mut on_land = self.state_in(i, m) ^ (before_mid % 2 == 1);
                let mut start = t0;
                for x in xs {
                    if on_land && x > start {
                        land.push((start, x));
                    }
                    on_land = !on_land;
                    start = x;
                }
                if on_land && t1 > start {
                    land.push((start, t1));
                }
            }
        }
        (merge(covered), merge(land))
    }

    /// Build the detail file from the OSM `land-polygons-split-4326` shapefile,
    /// covering cells within `port_km` of a port and `way_km` of a corridor or
    /// canal.
    pub fn build(
        shp_path: &str,
        ports: &[[f64; 2]],
        lines: &[Vec<[f64; 2]>],
        port_km: f64,
        way_km: f64,
        out_path: &str,
    ) -> Result<BuildStats, Box<dyn std::error::Error>> {
        let mut zone: HashSet<u32> = HashSet::new();
        for p in ports {
            add_disk(&mut zone, *p, port_km);
        }
        for line in lines {
            for w in line.windows(2) {
                let km = crate::router::haversine_km(w[0][0], w[0][1], w[1][0], w[1][1]);
                let n = (km / 1.0).ceil().max(1.0) as usize;
                for s in 0..=n {
                    add_disk(&mut zone, lerp(w[0], w[1], s as f64 / n as f64), way_km);
                }
            }
        }
        let rows: HashSet<i64> = zone.iter().map(|&k| k as i64 / COLS).collect();
        let mut row_xs: HashMap<i64, Vec<f64>> = rows.iter().map(|&r| (r, Vec::new())).collect();
        let mut segs: Vec<[i32; 4]> = Vec::new();
        let mut pairs: Vec<(u32, u32)> = Vec::new();

        for_each_ring(shp_path, |ring| {
            for w in ring.windows(2) {
                let (a, b) = (w[0], w[1]);
                if a == b {
                    continue;
                }
                let (y0, y1) = (a[1].min(b[1]), a[1].max(b[1]));
                let r0 = ((y0 + 90.0) / CELL_DEG - 0.5).ceil() as i64;
                let r1 = ((y1 + 90.0) / CELL_DEG - 0.5).floor() as i64;
                for r in r0..=r1 {
                    let y = -90.0 + (r as f64 + 0.5) * CELL_DEG;
                    if y < y0 || y >= y1 {
                        continue;
                    }
                    if let Some(xs) = row_xs.get_mut(&r) {
                        xs.push(a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
                    }
                }
                let ka = key_of(a[0].min(179.999_999_9), a[1]);
                let kb = key_of(b[0].min(179.999_999_9), b[1]);
                let cells: Vec<u32> = if ka == kb {
                    ka.into_iter().collect()
                } else {
                    grid_pieces(a, b, CELL_DEG, [-180.0, -90.0])
                        .into_iter()
                        .filter_map(|(t0, t1)| {
                            let m = lerp(a, b, (t0 + t1) / 2.0);
                            key_of(m[0].min(179.999_999_9), m[1])
                        })
                        .collect()
                };
                let hits: Vec<u32> = cells.into_iter().filter(|k| zone.contains(k)).collect();
                if hits.is_empty() {
                    continue;
                }
                let id = segs.len() as u32;
                let q = |v: f64| (v * SCALE).round() as i32;
                segs.push([q(a[0]), q(a[1]), q(b[0]), q(b[1])]);
                let mut seen = HashSet::new();
                for k in hits {
                    if seen.insert(k) {
                        pairs.push((k, id));
                    }
                }
            }
        })?;

        for xs in row_xs.values_mut() {
            xs.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        }
        let mut keys: Vec<u32> = zone.into_iter().collect();
        keys.sort_unstable();
        pairs.sort_unstable();
        let center_land: Vec<bool> = keys
            .iter()
            .map(|&k| {
                let c = center_of(k);
                let xs = &row_xs[&(k as i64 / COLS)];
                xs.partition_point(|&x| x < c[0]) % 2 == 1
            })
            .collect();
        let mut starts = Vec::with_capacity(keys.len() + 1);
        let mut refs = Vec::with_capacity(pairs.len());
        let mut p = 0usize;
        for &k in &keys {
            starts.push(refs.len() as u32);
            while p < pairs.len() && pairs[p].0 == k {
                refs.push(pairs[p].1);
                p += 1;
            }
        }
        starts.push(refs.len() as u32);

        let tmp = format!("{}.tmp", out_path);
        {
            let mut f = BufWriter::new(fs::File::create(&tmp)?);
            f.write_all(&MAGIC.to_le_bytes())?;
            f.write_all(&VERSION.to_le_bytes())?;
            f.write_all(&(keys.len() as u64).to_le_bytes())?;
            f.write_all(&(refs.len() as u64).to_le_bytes())?;
            f.write_all(&(segs.len() as u64).to_le_bytes())?;
            for k in &keys {
                f.write_all(&k.to_le_bytes())?;
            }
            for &c in &center_land {
                f.write_all(&[c as u8])?;
            }
            for s in &starts {
                f.write_all(&s.to_le_bytes())?;
            }
            for r in &refs {
                f.write_all(&r.to_le_bytes())?;
            }
            for s in &segs {
                for v in s {
                    f.write_all(&v.to_le_bytes())?;
                }
            }
            f.flush()?;
        }
        fs::rename(&tmp, out_path)?;
        Ok(BuildStats {
            cells: keys.len(),
            segments: segs.len(),
            bytes: fs::metadata(out_path)?.len(),
        })
    }
}

fn add_disk(zone: &mut HashSet<u32>, p: [f64; 2], km: f64) {
    let dlat = km / 111.0 + CELL_DEG;
    let dlon = dlat / p[1].to_radians().cos().abs().max(0.05);
    let half_diag = CELL_DEG * 111.0 * 0.75;
    let mut lat = ((p[1] - dlat + 90.0) / CELL_DEG).floor() * CELL_DEG - 90.0;
    while lat <= p[1] + dlat {
        let mut lon = ((p[0] - dlon + 180.0) / CELL_DEG).floor() * CELL_DEG - 180.0;
        while lon <= p[0] + dlon {
            let c = [lon + CELL_DEG / 2.0, lat + CELL_DEG / 2.0];
            let wrapped = (c[0] + 180.0).rem_euclid(360.0) - 180.0;
            if crate::router::haversine_km(p[0], p[1], c[0], c[1]) <= km + half_diag
                && let Some(k) = key_of(wrapped, c[1])
            {
                zone.insert(k);
            }
            lon += CELL_DEG;
        }
        lat += CELL_DEG;
    }
}

/// Stream every ring of a polygon shapefile, closed, as `[lon, lat]` points.
fn for_each_ring(path: &str, mut f: impl FnMut(&[[f64; 2]])) -> Result<(), Box<dyn std::error::Error>> {
    let mut r = BufReader::with_capacity(1 << 23, fs::File::open(path)?);
    let mut header = [0u8; 100];
    r.read_exact(&mut header)?;
    let mut rec = [0u8; 8];
    let mut body = Vec::new();
    let mut ring: Vec<[f64; 2]> = Vec::new();
    loop {
        match r.read_exact(&mut rec) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.into()),
        }
        let words = i32::from_be_bytes(rec[4..8].try_into()?) as usize;
        body.resize(words * 2, 0);
        r.read_exact(&mut body)?;
        let i32_at = |o: usize| i32::from_le_bytes(body[o..o + 4].try_into().unwrap());
        let f64_at = |o: usize| f64::from_le_bytes(body[o..o + 8].try_into().unwrap());
        if i32_at(0) != 5 {
            continue;
        }
        let n_parts = i32_at(36) as usize;
        let n_points = i32_at(40) as usize;
        let parts: Vec<usize> = (0..n_parts).map(|i| i32_at(44 + i * 4) as usize).collect();
        let pts_at = 44 + n_parts * 4;
        for (pi, &start) in parts.iter().enumerate() {
            let end = parts.get(pi + 1).copied().unwrap_or(n_points);
            ring.clear();
            for k in start..end {
                let o = pts_at + k * 16;
                ring.push([f64_at(o), f64_at(o + 8)]);
            }
            if ring.len() >= 3 {
                if ring.first() != ring.last() {
                    ring.push(ring[0]);
                }
                f(&ring);
            }
        }
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn write_shp(path: &std::path::Path, polys: &[Vec<Vec<[f64; 2]>>]) {
        let mut recs = Vec::new();
        for (n, poly) in polys.iter().enumerate() {
            let pts: Vec<[f64; 2]> = poly.iter().flatten().copied().collect();
            let mut body = Vec::new();
            body.extend(5i32.to_le_bytes());
            for _ in 0..4 {
                body.extend(0f64.to_le_bytes());
            }
            body.extend((poly.len() as i32).to_le_bytes());
            body.extend((pts.len() as i32).to_le_bytes());
            let mut at = 0i32;
            for ring in poly {
                body.extend(at.to_le_bytes());
                at += ring.len() as i32;
            }
            for p in &pts {
                body.extend(p[0].to_le_bytes());
                body.extend(p[1].to_le_bytes());
            }
            recs.extend(((n + 1) as i32).to_be_bytes());
            recs.extend(((body.len() / 2) as i32).to_be_bytes());
            recs.extend(body);
        }
        let mut out = vec![0u8; 100];
        out.extend(recs);
        fs::write(path, out).unwrap();
    }

    fn square(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<[f64; 2]> {
        vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
    }

    fn harbour(name: &str) -> DetailLand {
        let dir = std::env::temp_dir().join(format!("marlin_detail_{name}"));
        fs::create_dir_all(&dir).unwrap();
        let shp = dir.join("land.shp");
        let out = dir.join("land-detail.bin");
        write_shp(
            &shp,
            &[
                vec![square(10.0, 50.0, 10.05, 50.1), square(10.02, 50.04, 10.03, 50.05)],
                vec![square(10.0505, 50.0, 10.0507, 50.03)],
            ],
        );
        DetailLand::build(shp.to_str().unwrap(), &[[10.06, 50.02]], &[], 10.0, 0.0, out.to_str().unwrap())
            .unwrap();
        DetailLand::load(out.to_str().unwrap()).unwrap()
    }

    #[test]
    fn a_point_reads_land_water_and_a_dock_basin_as_water() {
        let d = harbour("point");
        assert_eq!(d.contains(10.01, 50.01), Some(true));
        assert_eq!(d.contains(10.06, 50.01), Some(false));
        assert_eq!(d.contains(10.025, 50.045), Some(false), "the basin is a hole in the land");
        assert_eq!(d.contains(10.0506, 50.01), Some(true), "a 15m mole");
        assert_eq!(d.contains(12.0, 50.0), None, "outside the zone");
    }

    #[test]
    fn a_segment_finds_a_mole_and_the_quay() {
        let d = harbour("segment");
        let (covered, land) = d.runs([10.07, 50.02], [10.04, 50.02]);
        assert_eq!(covered, vec![(0.0, 1.0)]);
        assert_eq!(land.len(), 2, "{land:?}");
        assert!(land[1].1 == 1.0 && (land[1].0 - 2.0 / 3.0).abs() < 1e-6, "{land:?}");
        let (_, clear) = d.runs([10.07, 50.035], [10.04, 50.035]);
        assert_eq!(clear.len(), 1, "past the mole's end only the quay is land: {clear:?}");
    }

    #[test]
    fn merge_joins_touching_runs() {
        assert_eq!(merge(vec![(0.5, 0.6), (0.0, 0.2), (0.2, 0.3)]), vec![(0.0, 0.3), (0.5, 0.6)]);
    }
}
