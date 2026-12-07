//! Full-detail OpenStreetMap land around ports and corridors.
//!
//! The simplified land polygons are fine at sea but fill dock basins and drop
//! moles and islets. This holds the full-detail coastline for a zone around
//! every port and corridor, indexed by a fixed grid of cells, so the exact land
//! tests can answer from it there and fall back to the simplified set
//! elsewhere. Each cell stores whether its centre is land and the coastline
//! segments that touch it; a point's state is the centre's state flipped once
//! per segment crossed on the way to it. Outside the zone it also holds the
//! convex hull of every islet the simplified set drops, as extra land.

use rayon::prelude::*;
use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{BufReader, BufWriter, Read, Write};

thread_local! {
    static DETAIL_XS: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
}

/// Grid cell size in degrees, about 3.5km.
pub const CELL_DEG: f64 = 1.0 / 32.0;
const COARSE_COLS: usize = 360;
const COARSE_ROWS: usize = 180;
const SUB: usize = 32;
const COLS: i64 = (COARSE_COLS * SUB) as i64;
const ROWS: i64 = (COARSE_ROWS * SUB) as i64;
const SCALE: f64 = 1e7;
const MAGIC: u64 = 0x3154_4544_4C52_414D;
/// A stretch of a segment as `(t0, t1)` fractions of the way along it.
pub type Run = (f64, f64);
const VERSION: u32 = 2;

const DETAIL_NONE: i32 = -1;
const DETAIL_WATER: i32 = -2;
const DETAIL_LAND: i32 = -3;

const ISLET_SUB: usize = 8;
const ISLET_STEP: f64 = 1.0 / ISLET_SUB as f64;
const ISLET_COLS: usize = COARSE_COLS * ISLET_SUB;
const ISLET_ROWS: usize = COARSE_ROWS * ISLET_SUB;

pub struct DetailLand {
    cell_count: usize,
    center_land: Vec<bool>,
    starts: Vec<u32>,
    refs: Vec<u32>,
    segs: Vec<[i32; 4]>,
    coarse_tile: Vec<i32>,
    fine_code: Vec<i32>,
    islet_count: usize,
    islet_starts: Vec<u32>,
    islet_pts: Vec<[i32; 2]>,
    islet_bbox: Vec<[i32; 4]>,
    islet_coarse: Vec<i32>,
    islet_fine: Vec<i32>,
    islet_bucket_starts: Vec<u32>,
    islet_ids: Vec<u32>,
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn convex_hull(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut p: Vec<[f64; 2]> = points.to_vec();
    p.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    p.dedup();
    if p.len() < 3 {
        return p;
    }
    let mut lower: Vec<[f64; 2]> = Vec::new();
    for &q in &p {
        while lower.len() >= 2 && cross(lower[lower.len() - 2], lower[lower.len() - 1], q) <= 0.0 {
            lower.pop();
        }
        lower.push(q);
    }
    let mut upper: Vec<[f64; 2]> = Vec::new();
    for &q in p.iter().rev() {
        while upper.len() >= 2 && cross(upper[upper.len() - 2], upper[upper.len() - 1], q) <= 0.0 {
            upper.pop();
        }
        upper.push(q);
    }
    lower.pop();
    lower.extend(upper);
    lower
}

#[inline]
fn unpack_pt(p: [i32; 2]) -> [f64; 2] {
    [p[0] as f64 / SCALE, p[1] as f64 / SCALE]
}

fn in_ring_i32(ring: &[[i32; 2]], p: [f64; 2]) -> bool {
    let mut inside = false;
    for w in ring.windows(2) {
        let a = unpack_pt(w[0]);
        let b = unpack_pt(w[1]);
        if (a[1] > p[1]) != (b[1] > p[1])
            && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]
        {
            inside = !inside;
        }
    }
    inside
}

/// What a build produced, for logging.
pub struct BuildStats {
    pub cells: usize,
    pub segments: usize,
    pub islets: usize,
    pub bytes: u64,
}

fn key_of(lon: f64, lat: f64) -> Option<u32> {
    let col = ((lon + 180.0) / CELL_DEG).floor() as i64;
    let row = ((lat + 90.0) / CELL_DEG).floor() as i64;
    ((0..COLS).contains(&col) && (0..ROWS).contains(&row)).then(|| (row * COLS + col) as u32)
}

fn center_of(key: u32) -> [f64; 2] {
    let (row, col) = ((key as i64) / COLS, (key as i64) % COLS);
    [
        -180.0 + (col as f64 + 0.5) * CELL_DEG,
        -90.0 + (row as f64 + 0.5) * CELL_DEG,
    ]
}

#[inline]
fn center_of_rc(fc: usize, fr: usize) -> [f64; 2] {
    [
        -180.0 + (fc as f64 + 0.5) * CELL_DEG,
        -90.0 + (fr as f64 + 0.5) * CELL_DEG,
    ]
}

#[inline]
fn to_i32_lo(v: f64) -> i32 {
    (v.clamp(-190.0, 190.0) * SCALE).floor() as i32 - 2
}

#[inline]
fn to_i32_hi(v: f64) -> i32 {
    (v.clamp(-190.0, 190.0) * SCALE).ceil() as i32 + 2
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

#[inline]
fn push_run(out: &mut Vec<Run>, s: f64, e: f64) {
    if e <= s {
        return;
    }
    if let Some(last) = out.last_mut()
        && s <= last.1 + 1e-12
    {
        last.1 = last.1.max(e);
        return;
    }
    out.push((s, e));
}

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
    if runs.len() <= 1 {
        return runs;
    }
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
        let buf = fs::read(path)?;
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
        let segs_raw = take(n_segs * 16)?;
        let segs: Vec<[i32; 4]> = segs_raw
            .par_chunks_exact(16)
            .map(|c| {
                [
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    i32::from_le_bytes(c[8..12].try_into().unwrap()),
                    i32::from_le_bytes(c[12..16].try_into().unwrap()),
                ]
            })
            .collect();
        let n_islets = u64_at(take(8)?) as usize;
        let sizes: Vec<u32> = take(n_islets * 4)?.chunks_exact(4).map(u32_at).collect();
        let total_pts: usize = sizes.iter().map(|&n| n as usize).sum();
        let pts_raw = take(total_pts * 8)?;
        let islet_pts: Vec<[i32; 2]> = pts_raw
            .par_chunks_exact(8)
            .map(|c| {
                [
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                ]
            })
            .collect();
        drop(buf);

        let mut coarse_tile = vec![-1i32; COARSE_COLS * COARSE_ROWS];
        let mut n_tiles = 0i32;
        for &k in &keys {
            let fr = (k as usize) / (COLS as usize);
            let fc = (k as usize) % (COLS as usize);
            let ci = (fr / SUB) * COARSE_COLS + (fc / SUB);
            if coarse_tile[ci] < 0 {
                coarse_tile[ci] = n_tiles;
                n_tiles += 1;
            }
        }
        let mut fine_code = vec![DETAIL_NONE; n_tiles as usize * SUB * SUB];
        for (i, &k) in keys.iter().enumerate() {
            let fr = (k as usize) / (COLS as usize);
            let fc = (k as usize) % (COLS as usize);
            let tile = coarse_tile[(fr / SUB) * COARSE_COLS + (fc / SUB)] as usize;
            let fidx = tile * (SUB * SUB) + (fr % SUB) * SUB + (fc % SUB);
            fine_code[fidx] = if starts[i] == starts[i + 1] {
                if center_land[i] { DETAIL_LAND } else { DETAIL_WATER }
            } else {
                i as i32
            };
        }
        drop(keys);

        let mut islet_starts = Vec::with_capacity(n_islets + 1);
        let mut islet_bbox = Vec::with_capacity(n_islets);
        let mut islet_pairs: Vec<(u32, u32)> = Vec::with_capacity(n_islets * 2);
        let mut cur = 0u32;
        for (id, &sz) in sizes.iter().enumerate() {
            islet_starts.push(cur);
            let end = cur + sz;
            let pts = &islet_pts[cur as usize..end as usize];
            let (mut lo_x, mut lo_y) = (i32::MAX, i32::MAX);
            let (mut hi_x, mut hi_y) = (i32::MIN, i32::MIN);
            for p in pts {
                if p[0] < lo_x { lo_x = p[0]; }
                if p[0] > hi_x { hi_x = p[0]; }
                if p[1] < lo_y { lo_y = p[1]; }
                if p[1] > hi_y { hi_y = p[1]; }
            }
            islet_bbox.push([lo_x, lo_y, hi_x, hi_y]);
            if !pts.is_empty() {
                let c0 = (((lo_x as f64 / SCALE - 1e-7 + 180.0) / ISLET_STEP).floor() as i64)
                    .clamp(0, ISLET_COLS as i64 - 1) as usize;
                let c1 = (((hi_x as f64 / SCALE + 1e-7 + 180.0) / ISLET_STEP).floor() as i64)
                    .clamp(0, ISLET_COLS as i64 - 1) as usize;
                let r0 = (((lo_y as f64 / SCALE - 1e-7 + 90.0) / ISLET_STEP).floor() as i64)
                    .clamp(0, ISLET_ROWS as i64 - 1) as usize;
                let r1 = (((hi_y as f64 / SCALE + 1e-7 + 90.0) / ISLET_STEP).floor() as i64)
                    .clamp(0, ISLET_ROWS as i64 - 1) as usize;
                for r in r0..=r1 {
                    for c in c0..=c1 {
                        islet_pairs.push(((r * ISLET_COLS + c) as u32, id as u32));
                    }
                }
            }
            cur = end;
        }
        islet_starts.push(cur);

        islet_pairs.par_sort_unstable();
        let mut islet_coarse = vec![-1i32; COARSE_COLS * COARSE_ROWS];
        let mut n_itiles = 0i32;
        let mut prev_k = u32::MAX;
        for &(k, _) in &islet_pairs {
            if k != prev_k {
                prev_k = k;
                let fr = k as usize / ISLET_COLS;
                let fc = k as usize % ISLET_COLS;
                let ci = (fr / ISLET_SUB) * COARSE_COLS + (fc / ISLET_SUB);
                if islet_coarse[ci] < 0 {
                    islet_coarse[ci] = n_itiles;
                    n_itiles += 1;
                }
            }
        }
        let mut islet_fine = vec![-1i32; n_itiles as usize * ISLET_SUB * ISLET_SUB];
        let mut islet_bucket_starts = Vec::new();
        let mut islet_ids = Vec::with_capacity(islet_pairs.len());
        let mut pi = 0usize;
        while pi < islet_pairs.len() {
            let k = islet_pairs[pi].0;
            let fr = k as usize / ISLET_COLS;
            let fc = k as usize % ISLET_COLS;
            let tile = islet_coarse[(fr / ISLET_SUB) * COARSE_COLS + (fc / ISLET_SUB)] as usize;
            let fidx = tile * (ISLET_SUB * ISLET_SUB) + (fr % ISLET_SUB) * ISLET_SUB + (fc % ISLET_SUB);
            islet_fine[fidx] = islet_bucket_starts.len() as i32;
            islet_bucket_starts.push(islet_ids.len() as u32);
            while pi < islet_pairs.len() && islet_pairs[pi].0 == k {
                islet_ids.push(islet_pairs[pi].1);
                pi += 1;
            }
        }
        islet_bucket_starts.push(islet_ids.len() as u32);

        Ok(DetailLand {
            cell_count: n_keys,
            center_land,
            starts,
            refs,
            segs,
            coarse_tile,
            fine_code,
            islet_count: n_islets,
            islet_starts,
            islet_pts,
            islet_bbox,
            islet_coarse,
            islet_fine,
            islet_bucket_starts,
            islet_ids,
        })
    }

    pub fn islet_count(&self) -> usize {
        self.islet_count
    }

    #[inline]
    fn cell_code(&self, fc: usize, fr: usize) -> i32 {
        let tile = self.coarse_tile[(fr / SUB) * COARSE_COLS + (fc / SUB)];
        if tile < 0 {
            return DETAIL_NONE;
        }
        self.fine_code[tile as usize * (SUB * SUB) + (fr % SUB) * SUB + (fc % SUB)]
    }

    #[inline]
    fn islet_bucket(&self, fc: usize, fr: usize) -> i32 {
        let tile = self.islet_coarse[(fr / ISLET_SUB) * COARSE_COLS + (fc / ISLET_SUB)];
        if tile < 0 {
            return -1;
        }
        self.islet_fine[tile as usize * (ISLET_SUB * ISLET_SUB) + (fr % ISLET_SUB) * ISLET_SUB + (fc % ISLET_SUB)]
    }

    pub(crate) fn has_any_at_eighth(&self, fc: usize, fr: usize) -> bool {
        if self.islet_bucket(fc, fr) >= 0 {
            return true;
        }
        let tile = self.coarse_tile[(fr / ISLET_SUB) * COARSE_COLS + (fc / ISLET_SUB)];
        if tile < 0 {
            return false;
        }
        let base = tile as usize * (SUB * SUB);
        let sr0 = (fr % ISLET_SUB) * 4;
        let sc0 = (fc % ISLET_SUB) * 4;
        for dr in 0..4 {
            let row = base + (sr0 + dr) * SUB + sc0;
            if self.fine_code[row] != DETAIL_NONE
                || self.fine_code[row + 1] != DETAIL_NONE
                || self.fine_code[row + 2] != DETAIL_NONE
                || self.fine_code[row + 3] != DETAIL_NONE
            {
                return true;
            }
        }
        false
    }

    /// True if the point lies in the hull of an islet outside the detail zone.
    pub fn in_islet(&self, lon: f64, lat: f64) -> bool {
        let fc = ((lon + 180.0) / ISLET_STEP).floor() as i64;
        let fr = ((lat + 90.0) / ISLET_STEP).floor() as i64;
        if !(0..ISLET_COLS as i64).contains(&fc) || !(0..ISLET_ROWS as i64).contains(&fr) {
            return false;
        }
        let bucket = self.islet_bucket(fc as usize, fr as usize);
        if bucket < 0 {
            return false;
        }
        let b = bucket as usize;
        let px_lo = to_i32_lo(lon);
        let px_hi = to_i32_hi(lon);
        let py_lo = to_i32_lo(lat);
        let py_hi = to_i32_hi(lat);
        for &id in &self.islet_ids[self.islet_bucket_starts[b] as usize..self.islet_bucket_starts[b + 1] as usize] {
            let bb = &self.islet_bbox[id as usize];
            if bb[2] < px_lo || bb[0] > px_hi || bb[3] < py_lo || bb[1] > py_hi {
                continue;
            }
            let ring = &self.islet_pts[self.islet_starts[id as usize] as usize..self.islet_starts[id as usize + 1] as usize];
            if in_ring_i32(ring, [lon, lat]) {
                return true;
            }
        }
        false
    }

    pub(crate) fn has_islet_land(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        DETAIL_XS.with(|cell| {
            let mut xs = cell.borrow_mut();
            let mut hit = false;
            let ax_lo = to_i32_lo(a[0]);
            let ax_hi = to_i32_hi(a[0]);
            let ay_lo = to_i32_lo(a[1]);
            let ay_hi = to_i32_hi(a[1]);
            crate::land::walk_grid(a, b, 1.0, COARSE_COLS as i64, COARSE_ROWS as i64, |cc, cr, c0, c1| {
                if self.islet_coarse[cr * COARSE_COLS + cc] < 0 {
                    return true;
                }
                let ca = lerp(a, b, c0);
                let cb = lerp(a, b, c1);
                let c_span = c1 - c0;
                crate::land::walk_grid(ca, cb, ISLET_STEP, ISLET_COLS as i64, ISLET_ROWS as i64, |fc, fr, f0, f1| {
                    let bucket = self.islet_bucket(fc, fr);
                    if bucket < 0 {
                        return true;
                    }
                    let t0 = c0 + f0 * c_span;
                    let t1 = c0 + f1 * c_span;
                    let p0 = lerp(a, b, t0);
                    let p1 = lerp(a, b, t1);
                    let s_lo_x = to_i32_lo(p0[0].min(p1[0]));
                    let s_hi_x = to_i32_hi(p0[0].max(p1[0]));
                    let s_lo_y = to_i32_lo(p0[1].min(p1[1]));
                    let s_hi_y = to_i32_hi(p0[1].max(p1[1]));
                    let bi = bucket as usize;
                    for &id in &self.islet_ids[self.islet_bucket_starts[bi] as usize..self.islet_bucket_starts[bi + 1] as usize] {
                        let bb = &self.islet_bbox[id as usize];
                        if bb[2] < s_lo_x || bb[0] > s_hi_x || bb[3] < s_lo_y || bb[1] > s_hi_y {
                            continue;
                        }
                        let ring = &self.islet_pts[self.islet_starts[id as usize] as usize..self.islet_starts[id as usize + 1] as usize];
                        xs.clear();
                        for w in ring.windows(2) {
                            if let Some(t) = crate::land::crossing(a, b, unpack_pt(w[0]), unpack_pt(w[1])) {
                                xs.push(t);
                            }
                        }
                        let a_in = !(bb[2] < ax_lo || bb[0] > ax_hi || bb[3] < ay_lo || bb[1] > ay_hi)
                            && in_ring_i32(ring, a);
                        if xs.is_empty() {
                            if a_in {
                                hit = true;
                                return false;
                            }
                            continue;
                        }
                        xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                        let mut on_land = a_in;
                        let mut start = 0.0;
                        for &t in xs.iter() {
                            if on_land && t > start {
                                hit = true;
                                return false;
                            }
                            on_land = !on_land;
                            start = t;
                        }
                        if on_land && 1.0 > start {
                            hit = true;
                            return false;
                        }
                    }
                    true
                });
                !hit
            });
            hit
        })
    }

    /// The stretches of planar `a`→`b` inside an islet hull, merged.
    pub fn islet_runs(&self, a: [f64; 2], b: [f64; 2]) -> Vec<Run> {
        let mut out = Vec::new();
        let mut xs: Vec<f64> = Vec::new();
        let ax_lo = to_i32_lo(a[0]);
        let ax_hi = to_i32_hi(a[0]);
        let ay_lo = to_i32_lo(a[1]);
        let ay_hi = to_i32_hi(a[1]);
        crate::land::walk_grid(a, b, 1.0, COARSE_COLS as i64, COARSE_ROWS as i64, |cc, cr, c0, c1| {
            if self.islet_coarse[cr * COARSE_COLS + cc] < 0 {
                return true;
            }
            let ca = lerp(a, b, c0);
            let cb = lerp(a, b, c1);
            let c_span = c1 - c0;
            crate::land::walk_grid(ca, cb, ISLET_STEP, ISLET_COLS as i64, ISLET_ROWS as i64, |fc, fr, f0, f1| {
                let bucket = self.islet_bucket(fc, fr);
                if bucket < 0 {
                    return true;
                }
                let t0 = c0 + f0 * c_span;
                let t1 = c0 + f1 * c_span;
                let p0 = lerp(a, b, t0);
                let p1 = lerp(a, b, t1);
                let s_lo_x = to_i32_lo(p0[0].min(p1[0]));
                let s_hi_x = to_i32_hi(p0[0].max(p1[0]));
                let s_lo_y = to_i32_lo(p0[1].min(p1[1]));
                let s_hi_y = to_i32_hi(p0[1].max(p1[1]));
                let bi = bucket as usize;
                for &id in &self.islet_ids[self.islet_bucket_starts[bi] as usize..self.islet_bucket_starts[bi + 1] as usize] {
                    let bb = &self.islet_bbox[id as usize];
                    if bb[2] < s_lo_x || bb[0] > s_hi_x || bb[3] < s_lo_y || bb[1] > s_hi_y {
                        continue;
                    }
                    let ring = &self.islet_pts[self.islet_starts[id as usize] as usize..self.islet_starts[id as usize + 1] as usize];
                    xs.clear();
                    for w in ring.windows(2) {
                        if let Some(t) = crate::land::crossing(a, b, unpack_pt(w[0]), unpack_pt(w[1])) {
                            xs.push(t);
                        }
                    }
                    let a_in = !(bb[2] < ax_lo || bb[0] > ax_hi || bb[3] < ay_lo || bb[1] > ay_hi)
                        && in_ring_i32(ring, a);
                    if xs.is_empty() {
                        if a_in {
                            out.push((0.0, 1.0));
                        }
                        continue;
                    }
                    xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                    let mut on_land = a_in;
                    let mut start = 0.0;
                    for &t in &xs {
                        if on_land && t > start {
                            out.push((start, t));
                        }
                        on_land = !on_land;
                        start = t;
                    }
                    if on_land && 1.0 > start {
                        out.push((start, 1.0));
                    }
                }
                true
            });
            true
        });
        merge(out)
    }

    pub fn cell_count(&self) -> usize {
        self.cell_count
    }

    pub fn segment_count(&self) -> usize {
        self.segs.len()
    }

    fn state_in(&self, i: usize, fc: usize, fr: usize, p: [f64; 2]) -> bool {
        let c = center_of_rc(fc, fr);
        let lo_x = to_i32_lo(c[0].min(p[0]));
        let hi_x = to_i32_hi(c[0].max(p[0]));
        let lo_y = to_i32_lo(c[1].min(p[1]));
        let hi_y = to_i32_hi(c[1].max(p[1]));
        let mut flips = 0u32;
        for &r in &self.refs[self.starts[i] as usize..self.starts[i + 1] as usize] {
            let s = &self.segs[r as usize];
            let (sx0, sx1) = if s[0] < s[2] { (s[0], s[2]) } else { (s[2], s[0]) };
            let (sy0, sy1) = if s[1] < s[3] { (s[1], s[3]) } else { (s[3], s[1]) };
            if sx1 >= lo_x && sx0 <= hi_x && sy1 >= lo_y && sy0 <= hi_y {
                let (r0, r1) = unpack(s);
                if crate::land::crossing(c, p, r0, r1).is_some() {
                    flips += 1;
                }
            }
        }
        self.center_land[i] ^ (flips & 1 == 1)
    }

    /// Land or water at a point inside the detail zone, `None` outside it.
    /// Longitude must be in [-180, 180).
    pub fn contains(&self, lon: f64, lat: f64) -> Option<bool> {
        let fc = ((lon + 180.0) / CELL_DEG).floor() as i64;
        let fr = ((lat + 90.0) / CELL_DEG).floor() as i64;
        if !(0..COLS).contains(&fc) || !(0..ROWS).contains(&fr) {
            return None;
        }
        let code = self.cell_code(fc as usize, fr as usize);
        match code {
            DETAIL_NONE => None,
            DETAIL_WATER => Some(false),
            DETAIL_LAND => Some(true),
            i => Some(self.state_in(i as usize, fc as usize, fr as usize, [lon, lat])),
        }
    }

    /// True if any part of `a`→`b` (planar, longitudes in [-180, 180]) lies in
    /// the detail zone.
    pub fn touches(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        let mut hit = false;
        crate::land::walk_grid(a, b, 1.0, COARSE_COLS as i64, COARSE_ROWS as i64, |cc, cr, _, _| {
            if self.coarse_tile[cr * COARSE_COLS + cc] >= 0 {
                hit = true;
                return false;
            }
            true
        });
        hit
    }

    pub(crate) fn runs_into(
        &self,
        a: [f64; 2],
        b: [f64; 2],
        t_range: (f64, f64),
        covered: &mut Vec<Run>,
        land: &mut Vec<Run>,
        stop_on_land: bool,
    ) -> bool {
        let (t_base, t_span) = t_range;
        DETAIL_XS.with(|cell| {
            let mut xs = cell.borrow_mut();
            let mut hit_land = false;
            crate::land::walk_grid(a, b, 1.0, COARSE_COLS as i64, COARSE_ROWS as i64, |cc, cr, c0, c1| {
                if self.coarse_tile[cr * COARSE_COLS + cc] < 0 {
                    return true;
                }
                let ca = lerp(a, b, c0);
                let cb = lerp(a, b, c1);
                let c_span = c1 - c0;
                crate::land::walk_grid(ca, cb, CELL_DEG, COLS, ROWS, |fc, fr, f0, f1| {
                    let code = self.cell_code(fc, fr);
                    if code == DETAIL_NONE {
                        return true;
                    }
                    let t0 = c0 + f0 * c_span;
                    let t1 = c0 + f1 * c_span;
                    let gt0 = t_base + t0 * t_span;
                    let gt1 = t_base + t1 * t_span;
                    if code == DETAIL_WATER {
                        push_run(covered, gt0, gt1);
                        return true;
                    }
                    if code == DETAIL_LAND {
                        if stop_on_land && gt1 > gt0 {
                            hit_land = true;
                            return false;
                        }
                        push_run(covered, gt0, gt1);
                        push_run(land, gt0, gt1);
                        return true;
                    }
                    push_run(covered, gt0, gt1);
                    let bi = code as usize;
                    let tm = (t0 + t1) * 0.5;
                    let m = lerp(a, b, tm);
                    let p0 = lerp(a, b, t0);
                    let p1 = lerp(a, b, t1);
                    let c = center_of_rc(fc, fr);
                    let s_lo_x = to_i32_lo(p0[0].min(p1[0]));
                    let s_hi_x = to_i32_hi(p0[0].max(p1[0]));
                    let s_lo_y = to_i32_lo(p0[1].min(p1[1]));
                    let s_hi_y = to_i32_hi(p0[1].max(p1[1]));
                    let m_lo_x = to_i32_lo(c[0].min(m[0]));
                    let m_hi_x = to_i32_hi(c[0].max(m[0]));
                    let m_lo_y = to_i32_lo(c[1].min(m[1]));
                    let m_hi_y = to_i32_hi(c[1].max(m[1]));
                    xs.clear();
                    let mut flips = 0u32;
                    for &r in &self.refs[self.starts[bi] as usize..self.starts[bi + 1] as usize] {
                        let s = &self.segs[r as usize];
                        let (sx0, sx1) = if s[0] < s[2] { (s[0], s[2]) } else { (s[2], s[0]) };
                        let (sy0, sy1) = if s[1] < s[3] { (s[1], s[3]) } else { (s[3], s[1]) };
                        let hit_s = sx1 >= s_lo_x && sx0 <= s_hi_x && sy1 >= s_lo_y && sy0 <= s_hi_y;
                        let hit_m = sx1 >= m_lo_x && sx0 <= m_hi_x && sy1 >= m_lo_y && sy0 <= m_hi_y;
                        if !hit_s && !hit_m {
                            continue;
                        }
                        let (r0, r1) = unpack(s);
                        if hit_s
                            && let Some(t) = crate::land::crossing(a, b, r0, r1)
                            && t >= t0
                            && t < t1
                        {
                            xs.push(t);
                        }
                        if hit_m && crate::land::crossing(c, m, r0, r1).is_some() {
                            flips += 1;
                        }
                    }
                    let mid_land = self.center_land[bi] ^ (flips & 1 == 1);
                    if xs.is_empty() {
                        if mid_land {
                            if stop_on_land && gt1 > gt0 {
                                hit_land = true;
                                return false;
                            }
                            push_run(land, gt0, gt1);
                        }
                        return true;
                    }
                    xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                    let before_mid = xs.iter().filter(|&&x| x < tm).count();
                    let mut on_land = mid_land ^ (before_mid & 1 == 1);
                    let mut start = t0;
                    for &x in xs.iter() {
                        if on_land && x > start {
                            if stop_on_land {
                                hit_land = true;
                                return false;
                            }
                            push_run(land, t_base + start * t_span, t_base + x * t_span);
                        }
                        on_land = !on_land;
                        start = x;
                    }
                    if on_land && t1 > start {
                        if stop_on_land {
                            hit_land = true;
                            return false;
                        }
                        push_run(land, t_base + start * t_span, t_base + t1 * t_span);
                    }
                    true
                });
                !hit_land
            });
            hit_land
        })
    }

    /// The parts of `a`→`b` inside the detail zone, and the land runs within
    /// them, both as merged `(t0, t1)` fractions of the segment.
    #[allow(dead_code)]
    pub fn runs(&self, a: [f64; 2], b: [f64; 2]) -> (Vec<Run>, Vec<Run>) {
        let mut covered = Vec::new();
        let mut land = Vec::new();
        self.runs_into(a, b, (0.0, 1.0), &mut covered, &mut land, false);
        (covered, land)
    }

    /// Build the detail file from the OSM `land-polygons-split-4326` shapefile,
    /// covering cells within each disk's radius of its centre and each line's
    /// radius of the line, plus the hulls of the `islets` outside that zone.
    pub fn build(
        shp_path: &str,
        disks: &[([f64; 2], f64)],
        lines: &[(Vec<[f64; 2]>, f64)],
        islets: &[Vec<[f64; 2]>],
        out_path: &str,
    ) -> Result<BuildStats, Box<dyn std::error::Error>> {
        let mut zone: HashSet<u32> = HashSet::new();
        for (p, km) in disks {
            add_disk(&mut zone, *p, *km);
        }
        for (line, line_km) in lines {
            for w in line.windows(2) {
                let km = crate::router::haversine_km(w[0][0], w[0][1], w[1][0], w[1][1]);
                let n = (km / 1.0).ceil().max(1.0) as usize;
                for s in 0..=n {
                    add_disk(&mut zone, lerp(w[0], w[1], s as f64 / n as f64), *line_km);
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

        let kept: Vec<&Vec<[f64; 2]>> = islets
            .iter()
            .filter(|r| r.iter().all(|p| key_of(p[0], p[1]).is_none_or(|k| keys.binary_search(&k).is_err())))
            .collect();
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
            f.write_all(&(kept.len() as u64).to_le_bytes())?;
            for r in &kept {
                f.write_all(&(r.len() as u32).to_le_bytes())?;
            }
            for r in &kept {
                for p in r.iter() {
                    for v in p {
                        f.write_all(&((v * SCALE).round() as i32).to_le_bytes())?;
                    }
                }
            }
            f.flush()?;
        }
        fs::rename(&tmp, out_path)?;
        Ok(BuildStats {
            cells: keys.len(),
            segments: segs.len(),
            islets: kept.len(),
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

/// Largest ring, in degrees across, `missing_islets` considers.
pub const ISLET_MAX_DEG: f64 = 0.05;

/// The convex hulls of island-scale rings in the shapefile, at most `max_deg`
/// across, with no land by `is_land` at their first vertex, their vertex mean
/// or anywhere on a circle `clear_km` out from them: islets the simplified
/// land leaves out.
pub fn missing_islets(
    shp_path: &str,
    max_deg: f64,
    clear_km: f64,
    is_land: impl Fn(f64, f64) -> bool,
) -> Result<Vec<Vec<[f64; 2]>>, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    for_each_ring(shp_path, |ring| {
        let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
        let mut sum = [0.0; 2];
        for p in ring {
            for d in 0..2 {
                lo[d] = lo[d].min(p[d]);
                hi[d] = hi[d].max(p[d]);
                sum[d] += p[d];
            }
        }
        if (hi[0] - lo[0]).max(hi[1] - lo[1]) > max_deg {
            return;
        }
        let n = ring.len() as f64;
        let mean = [sum[0] / n, sum[1] / n];
        if is_land(ring[0][0], ring[0][1]) || is_land(mean[0], mean[1]) {
            return;
        }
        let c = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0];
        let r = clear_km / 111.0 + (hi[0] - lo[0]).max(hi[1] - lo[1]) / 2.0;
        let k = c[1].to_radians().cos().max(0.05);
        let open = (0..16).all(|i| {
            let a = i as f64 * std::f64::consts::PI / 8.0;
            !is_land(c[0] + r * a.cos() / k, c[1] + r * a.sin())
        });
        if open {
            out.push(convex_hull(ring));
        }
    })?;
    Ok(out)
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
        DetailLand::build(shp.to_str().unwrap(), &[([10.06, 50.02], 10.0)], &[], &[], out.to_str().unwrap())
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
    fn an_islet_the_simplified_land_drops_blocks_a_line_outside_the_zone() {
        let dir = std::env::temp_dir().join("marlin_detail_islet");
        fs::create_dir_all(&dir).unwrap();
        let shp = dir.join("land.shp");
        let out = dir.join("land-detail.bin");
        let rock = vec![[20.0, 40.0], [20.004, 40.001], [20.002, 40.004], [20.0, 40.0]];
        let near_coast = vec![[30.0, 40.0], [30.004, 40.0], [30.002, 40.004], [30.0, 40.0]];
        write_shp(&shp, &[vec![square(10.0, 50.0, 10.05, 50.1)], vec![rock], vec![near_coast]]);
        let islets = missing_islets(shp.to_str().unwrap(), ISLET_MAX_DEG, 0.3, |lon, _| lon > 30.005).unwrap();
        assert_eq!(islets.len(), 1, "the rock within 0.3km of simplified land is left to it: {islets:?}");
        DetailLand::build(shp.to_str().unwrap(), &[([10.06, 50.02], 10.0)], &[], &islets, out.to_str().unwrap())
            .unwrap();
        let d = DetailLand::load(out.to_str().unwrap()).unwrap();
        assert_eq!(d.islet_count(), 1);
        assert!(d.in_islet(20.002, 40.002));
        assert!(!d.in_islet(20.01, 40.002));
        assert_eq!(d.contains(20.002, 40.002), None, "the islet adds no detail cell");
        assert_eq!(d.islet_runs([19.99, 40.002], [20.01, 40.002]).len(), 1);
        assert!(d.islet_runs([19.99, 40.01], [20.01, 40.01]).is_empty());
    }

    #[test]
    fn merge_joins_touching_runs() {
        assert_eq!(merge(vec![(0.5, 0.6), (0.0, 0.2), (0.2, 0.3)]), vec![(0.0, 0.3), (0.5, 0.6)]);
    }
}
