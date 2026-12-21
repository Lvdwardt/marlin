use rayon::prelude::*;
use rstar::{RTree, RTreeObject, AABB};
use serde::Deserialize;
use std::cell::RefCell;
use std::fs;
use std::hash::{Hash, Hasher};
use std::io::{Read, Write};
use std::sync::atomic::{AtomicU64, Ordering};

type RunScratch = (Vec<(f64, f64)>, Vec<(f64, f64)>);

thread_local! {
    static SIMP_XS: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
    static POLY_COV: RefCell<RunScratch> = const { RefCell::new((Vec::new(), Vec::new())) };
}

// Pre-rasterized land grid.
// 0.02° per cell ≈ 2.2km — fine enough for islands, straits, canals.
// Grid: 18,000 × 9,000 = 162M bits ≈ 20MB.
// Built once via scanline rasterization and cached to disk.
const RASTER_CELL: f64 = 0.02;
const RASTER_COLS: usize = (360.0 / RASTER_CELL) as usize; // 18,000
const RASTER_ROWS: usize = (180.0 / RASTER_CELL) as usize; //  9,000
const RASTER_MAGIC: u64 = 0x5345415F52415354; // "SEA_RAST"
const RASTER_VERSION: u32 = 4;
const DRAWN_KM: f64 = 0.15;
/// Full-detail land near ports and corridors, looked up next to the land file.
pub const DETAIL_FILE: &str = "land-detail.bin";

#[derive(Clone, Copy, PartialEq)]
enum Width {
    Carved,
    Decree,
    Drawn,
}

const SIMP_COARSE_COLS: usize = 360;
const SIMP_COARSE_ROWS: usize = 180;
const SIMP_SUB: usize = 8;
const SIMP_STEP: f64 = 1.0 / SIMP_SUB as f64;
const SIMP_COLS: usize = SIMP_COARSE_COLS * SIMP_SUB;
const SIMP_ROWS: usize = SIMP_COARSE_ROWS * SIMP_SUB;
const CELL_WATER: i32 = -1;
const CELL_LAND: i32 = -2;

struct SimplifiedGrid {
    coarse: Vec<i32>,
    fine: Vec<i32>,
    center_land: Vec<bool>,
    starts: Vec<u32>,
    segs: Vec<[f64; 4]>,
}

#[inline]
pub(crate) fn walk_grid(
    a: [f64; 2],
    b: [f64; 2],
    step: f64,
    cols: i64,
    rows: i64,
    mut visit: impl FnMut(usize, usize, f64, f64) -> bool,
) {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let gx0 = (a[0] + 180.0) / step;
    let gy0 = (a[1] + 90.0) / step;
    let mut col = if dx < 0.0 && gx0 == gx0.floor() {
        gx0 as i64 - 1
    } else {
        gx0.floor() as i64
    };
    let mut row = if dy < 0.0 && gy0 == gy0.floor() {
        gy0 as i64 - 1
    } else {
        gy0.floor() as i64
    };
    let step_col: i64 = if dx > 0.0 { 1 } else if dx < 0.0 { -1 } else { 0 };
    let step_row: i64 = if dy > 0.0 { 1 } else if dy < 0.0 { -1 } else { 0 };
    let mut t_max_x = if step_col > 0 {
        ((col + 1) as f64 * step - (a[0] + 180.0)) / dx
    } else if step_col < 0 {
        (col as f64 * step - (a[0] + 180.0)) / dx
    } else {
        f64::INFINITY
    };
    let mut t_max_y = if step_row > 0 {
        ((row + 1) as f64 * step - (a[1] + 90.0)) / dy
    } else if step_row < 0 {
        (row as f64 * step - (a[1] + 90.0)) / dy
    } else {
        f64::INFINITY
    };
    let mut t = 0.0_f64;
    loop {
        let t_next = t_max_x.min(t_max_y).min(1.0);
        if t_next > t
            && (0..cols).contains(&col)
            && (0..rows).contains(&row)
            && !visit(col as usize, row as usize, t, t_next)
        {
            return;
        }
        if t_next >= 1.0 {
            break;
        }
        t = t_next;
        if step_col != 0 && (step_row == 0 || t_max_x <= t_max_y) {
            col += step_col;
            t_max_x = if step_col > 0 {
                ((col + 1) as f64 * step - (a[0] + 180.0)) / dx
            } else {
                (col as f64 * step - (a[0] + 180.0)) / dx
            };
        } else if step_row != 0 {
            row += step_row;
            t_max_y = if step_row > 0 {
                ((row + 1) as f64 * step - (a[1] + 90.0)) / dy
            } else {
                (row as f64 * step - (a[1] + 90.0)) / dy
            };
        } else {
            break;
        }
    }
}

#[inline]
fn push_run(out: &mut Vec<(f64, f64)>, s: f64, e: f64) {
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

struct BitGrid {
    coarse: Vec<u64>,
    fine: Vec<u64>,
}

impl BitGrid {
    fn new() -> Self {
        BitGrid {
            coarse: vec![0u64; (SIMP_COARSE_COLS * SIMP_COARSE_ROWS).div_ceil(64)],
            fine: vec![0u64; (SIMP_COLS * SIMP_ROWS).div_ceil(64)],
        }
    }

    #[inline]
    fn fine_set(&mut self, fc: usize, fr: usize) {
        let idx = fr * SIMP_COLS + fc;
        self.fine[idx >> 6] |= 1u64 << (idx & 63);
        let ci = (fr / SIMP_SUB) * SIMP_COARSE_COLS + (fc / SIMP_SUB);
        self.coarse[ci >> 6] |= 1u64 << (ci & 63);
    }

    #[inline]
    fn fine_get(&self, fc: usize, fr: usize) -> bool {
        let idx = fr * SIMP_COLS + fc;
        (self.fine[idx >> 6] >> (idx & 63)) & 1 != 0
    }

    #[inline]
    fn coarse_get(&self, cc: usize, cr: usize) -> bool {
        let idx = cr * SIMP_COARSE_COLS + cc;
        (self.coarse[idx >> 6] >> (idx & 63)) & 1 != 0
    }

    fn from_corridors(entries: &[CorridorSeg]) -> Self {
        let mut grid = Self::new();
        for seg in entries {
            let r0 = (((seg.min_lat + 90.0) / SIMP_STEP).floor() as i64)
                .clamp(0, SIMP_ROWS as i64 - 1) as usize;
            let r1 = (((seg.max_lat + 90.0) / SIMP_STEP).floor() as i64)
                .clamp(0, SIMP_ROWS as i64 - 1) as usize;
            let c0 = ((seg.min_lon + 180.0) / SIMP_STEP).floor() as i64;
            let c1 = ((seg.max_lon + 180.0) / SIMP_STEP).floor() as i64;
            for r in r0..=r1 {
                for c in c0..=c1 {
                    let fc = c.rem_euclid(SIMP_COLS as i64) as usize;
                    grid.fine_set(fc, r);
                }
            }
        }
        grid
    }

    fn build_open_water_blocked(
        simplified: &SimplifiedGrid,
        corridor_grid: &BitGrid,
        detail: Option<&crate::detail::DetailLand>,
        raster: &[u64],
    ) -> Self {
        const PAD_DEG: f64 = 0.032;
        let row_words = SIMP_COLS.div_ceil(64);
        let fine_rows: Vec<Vec<u64>> = (0..SIMP_ROWS)
            .into_par_iter()
            .map(|fr| {
                let mut row_bits = vec![0u64; row_words];
                let lat0 = -90.0 + fr as f64 * SIMP_STEP;
                let lat1 = lat0 + SIMP_STEP;
                let rr0 = (((lat0 - PAD_DEG + 90.0) / RASTER_CELL).floor() as i64)
                    .clamp(0, RASTER_ROWS as i64 - 1) as usize;
                let rr1 = (((lat1 + PAD_DEG + 90.0) / RASTER_CELL).floor() as i64)
                    .clamp(0, RASTER_ROWS as i64 - 1) as usize;
                for fc in 0..SIMP_COLS {
                    let mut blocked = simplified.cell_code(fc, fr) != CELL_WATER
                        || corridor_grid.fine_get(fc, fr)
                        || detail.is_some_and(|d| d.has_any_at_eighth(fc, fr));
                    if !blocked {
                        let lon0 = -180.0 + fc as f64 * SIMP_STEP;
                        let lon1 = lon0 + SIMP_STEP;
                        let rc0 = ((lon0 - PAD_DEG + 180.0) / RASTER_CELL).floor() as i64;
                        let rc1 = ((lon1 + PAD_DEG + 180.0) / RASTER_CELL).floor() as i64;
                        'rows: for rr in rr0..=rr1 {
                            let row_base = rr * RASTER_COLS;
                            if rc0 >= 0 && rc1 < RASTER_COLS as i64 {
                                let b0 = row_base + rc0 as usize;
                                let b1 = row_base + rc1 as usize;
                                let w0 = b0 >> 6;
                                let w1 = b1 >> 6;
                                if w0 == w1 {
                                    let len = b1 - b0 + 1;
                                    let mask = if len >= 64 { u64::MAX } else { (1u64 << len) - 1 } << (b0 & 63);
                                    if raster[w0] & mask != 0 {
                                        blocked = true;
                                        break 'rows;
                                    }
                                } else {
                                    if raster[w0] & (u64::MAX << (b0 & 63)) != 0 {
                                        blocked = true;
                                        break 'rows;
                                    }
                                    for &word in &raster[(w0 + 1)..w1] {
                                        if word != 0 {
                                            blocked = true;
                                            break 'rows;
                                        }
                                    }
                                    let end_bits = (b1 & 63) + 1;
                                    let end_mask = if end_bits >= 64 { u64::MAX } else { (1u64 << end_bits) - 1 };
                                    if raster[w1] & end_mask != 0 {
                                        blocked = true;
                                        break 'rows;
                                    }
                                }
                            } else {
                                for rc in rc0..=rc1 {
                                    let col = rc.rem_euclid(RASTER_COLS as i64) as usize;
                                    let bit = row_base + col;
                                    if (raster[bit >> 6] >> (bit & 63)) & 1 != 0 {
                                        blocked = true;
                                        break 'rows;
                                    }
                                }
                            }
                        }
                    }
                    if blocked {
                        row_bits[fc >> 6] |= 1u64 << (fc & 63);
                    }
                }
                row_bits
            })
            .collect();

        let mut grid = Self::new();
        for (fr, row_bits) in fine_rows.into_iter().enumerate() {
            let base = fr * SIMP_COLS;
            for (wi, mut w) in row_bits.into_iter().enumerate() {
                if w == 0 {
                    continue;
                }
                let fc_base = wi * 64;
                if base & 63 == 0 {
                    grid.fine[(base + fc_base) >> 6] |= w;
                } else {
                    let mut tmp = w;
                    while tmp != 0 {
                        let bit = tmp.trailing_zeros() as usize;
                        tmp &= tmp - 1;
                        let idx = base + fc_base + bit;
                        grid.fine[idx >> 6] |= 1u64 << (idx & 63);
                    }
                }
                while w != 0 {
                    let bit = w.trailing_zeros() as usize;
                    w &= w - 1;
                    let fc = fc_base + bit;
                    let ci = (fr / SIMP_SUB) * SIMP_COARSE_COLS + (fc / SIMP_SUB);
                    grid.coarse[ci >> 6] |= 1u64 << (ci & 63);
                }
            }
        }
        grid
    }

    #[inline]
    fn planar_hits(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        let mut hit = false;
        walk_grid(a, b, 1.0, SIMP_COARSE_COLS as i64, SIMP_COARSE_ROWS as i64, |cc, cr, c0, c1| {
            if !self.coarse_get(cc, cr) {
                return true;
            }
            let ca = lerp(a, b, c0);
            let cb = lerp(a, b, c1);
            walk_grid(ca, cb, SIMP_STEP, SIMP_COLS as i64, SIMP_ROWS as i64, |fc, fr, _, _| {
                if self.fine_get(fc, fr) {
                    hit = true;
                    return false;
                }
                true
            });
            !hit
        });
        hit
    }

    #[inline]
    fn segment_hits(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        planar_pieces(a, b).iter().any(|(pa, pb, _, _)| self.planar_hits(pa, pb))
    }

    fn hit_t_range(&self, a: [f64; 2], b: [f64; 2]) -> Option<(f64, f64)> {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for (pa, pb, pt0, pt1) in planar_pieces(a, b).iter() {
            let pspan = pt1 - pt0;
            walk_grid(pa, pb, 1.0, SIMP_COARSE_COLS as i64, SIMP_COARSE_ROWS as i64, |cc, cr, c0, c1| {
                if !self.coarse_get(cc, cr) {
                    return true;
                }
                let ca = lerp(pa, pb, c0);
                let cb = lerp(pa, pb, c1);
                let c_span = c1 - c0;
                walk_grid(ca, cb, SIMP_STEP, SIMP_COLS as i64, SIMP_ROWS as i64, |fc, fr, f0, f1| {
                    if self.fine_get(fc, fr) {
                        let t0 = pt0 + (c0 + f0 * c_span) * pspan;
                        let t1 = pt0 + (c0 + f1 * c_span) * pspan;
                        if t0 < lo { lo = t0; }
                        if t1 > hi { hi = t1; }
                    }
                    true
                });
                true
            });
        }
        (lo <= hi).then_some((lo, hi))
    }
}

type BuildChunk = (Vec<Vec<f64>>, Vec<[f64; 4]>, Vec<(u32, u32)>);

impl SimplifiedGrid {
    fn build(rings: &[Ring]) -> Self {
        let chunks: Vec<BuildChunk> = rings
            .par_iter()
            .fold(
                || ((0..SIMP_ROWS).map(|_| Vec::new()).collect::<Vec<Vec<f64>>>(), Vec::new(), Vec::new()),
                |mut acc, ring| {
                    let (ref mut local_row_xs, ref mut local_segs, ref mut local_pairs) = acc;
                    let n = ring.len();
                    if n < 3 {
                        return acc;
                    }
                    let closed = ring[0] == ring[n - 1];
                    let edge_count = if closed { n - 1 } else { n };
                    for i in 0..edge_count {
                        let a = ring[i];
                        let b = ring[(i + 1) % n];
                        if a == b || (a[0] - b[0]).abs() > 180.0 {
                            continue;
                        }
                        let (y0, y1) = (a[1].min(b[1]), a[1].max(b[1]));
                        let r0 = (((y0 + 90.0) / SIMP_STEP - 0.5).floor() as i64).max(0) as usize;
                        let r1 = (((y1 + 90.0) / SIMP_STEP - 0.5).ceil() as i64).min(SIMP_ROWS as i64 - 1) as usize;
                        for (r, xs) in local_row_xs.iter_mut().enumerate().take(r1 + 1).skip(r0) {
                            let y = -90.0 + (r as f64 + 0.5) * SIMP_STEP;
                            if (a[1] > y) != (b[1] > y) {
                                xs.push(a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
                            }
                        }
                        let seg_id = local_segs.len() as u32;
                        local_segs.push([a[0], a[1], b[0], b[1]]);
                        let x_lo = a[0].min(b[0]).clamp(-180.0, 179.999_999_999);
                        let x_hi = a[0].max(b[0]).clamp(-180.0, 179.999_999_999);
                        let y_lo = y0.clamp(-90.0, 89.999_999_999);
                        let y_hi = y1.clamp(-90.0, 89.999_999_999);
                        let mut c0 = ((x_lo + 180.0) / SIMP_STEP).floor() as i64;
                        let c1 = ((x_hi + 180.0) / SIMP_STEP).floor() as i64;
                        let mut cr0 = ((y_lo + 90.0) / SIMP_STEP).floor() as i64;
                        let cr1 = ((y_hi + 90.0) / SIMP_STEP).floor() as i64;
                        if a[0] == b[0] && ((x_lo + 180.0) / SIMP_STEP).fract() == 0.0 && c0 > 0 {
                            c0 -= 1;
                        }
                        if a[1] == b[1] && ((y_lo + 90.0) / SIMP_STEP).fract() == 0.0 && cr0 > 0 {
                            cr0 -= 1;
                        }
                        if (c1 - c0) <= 1 && (cr1 - cr0) <= 1 {
                            for r in cr0..=cr1 {
                                for c in c0..=c1 {
                                    local_pairs.push(((r as usize * SIMP_COLS + c as usize) as u32, seg_id));
                                }
                            }
                        } else {
                            walk_grid(a, b, SIMP_STEP, SIMP_COLS as i64, SIMP_ROWS as i64, |c, r, _, _| {
                                local_pairs.push(((r * SIMP_COLS + c) as u32, seg_id));
                                true
                            });
                        }
                    }
                    acc
                },
            )
            .collect();

        let total_segs: usize = chunks.iter().map(|c| c.1.len()).sum();
        let total_pairs: usize = chunks.iter().map(|c| c.2.len()).sum();
        let mut row_xs: Vec<Vec<f64>> = (0..SIMP_ROWS).map(|_| Vec::new()).collect();
        let mut raw_segs: Vec<[f64; 4]> = Vec::with_capacity(total_segs);
        let mut pairs: Vec<(u32, u32)> = Vec::with_capacity(total_pairs);
        for (l_rows, l_segs, l_pairs) in chunks {
            let base = raw_segs.len() as u32;
            raw_segs.extend(l_segs);
            for (r, xs) in l_rows.into_iter().enumerate() {
                if !xs.is_empty() {
                    row_xs[r].extend(xs);
                }
            }
            for (k, s) in l_pairs {
                pairs.push((k, s + base));
            }
        }

        row_xs.par_iter_mut().for_each(|xs| {
            xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        });
        pairs.par_sort_unstable();
        pairs.dedup();

        let mut coarse_has_boundary = vec![false; SIMP_COARSE_COLS * SIMP_COARSE_ROWS];
        let mut prev_key = u32::MAX;
        for &(k, _) in &pairs {
            if k != prev_key {
                prev_key = k;
                let r = k as usize / SIMP_COLS;
                let c = k as usize % SIMP_COLS;
                coarse_has_boundary[(r / SIMP_SUB) * SIMP_COARSE_COLS + (c / SIMP_SUB)] = true;
            }
        }

        let mut coarse = vec![CELL_WATER; SIMP_COARSE_COLS * SIMP_COARSE_ROWS];
        let mut fine = Vec::new();
        for cr in 0..SIMP_COARSE_ROWS {
            let fr_base = cr * SIMP_SUB;
            let xs = &row_xs[fr_base];
            for cc in 0..SIMP_COARSE_COLS {
                let idx = cr * SIMP_COARSE_COLS + cc;
                if coarse_has_boundary[idx] {
                    let tile_id = (fine.len() / (SIMP_SUB * SIMP_SUB)) as i32;
                    coarse[idx] = tile_id;
                    fine.resize(fine.len() + SIMP_SUB * SIMP_SUB, CELL_WATER);
                } else {
                    let cx = -180.0 + ((cc * SIMP_SUB) as f64 + 0.5) * SIMP_STEP;
                    let is_land = xs.partition_point(|&x| x < cx) & 1 == 1;
                    coarse[idx] = if is_land { CELL_LAND } else { CELL_WATER };
                }
            }
        }

        for cr in 0..SIMP_COARSE_ROWS {
            for cc in 0..SIMP_COARSE_COLS {
                let cv = coarse[cr * SIMP_COARSE_COLS + cc];
                if cv < 0 {
                    continue;
                }
                let base = cv as usize * (SIMP_SUB * SIMP_SUB);
                for sr in 0..SIMP_SUB {
                    let fr = cr * SIMP_SUB + sr;
                    let xs = &row_xs[fr];
                    let mut p = xs.partition_point(|&x| {
                        x < -180.0 + ((cc * SIMP_SUB) as f64 + 0.5) * SIMP_STEP
                    });
                    for sc in 0..SIMP_SUB {
                        let fc = cc * SIMP_SUB + sc;
                        let cx = -180.0 + (fc as f64 + 0.5) * SIMP_STEP;
                        while p < xs.len() && xs[p] < cx {
                            p += 1;
                        }
                        fine[base + sr * SIMP_SUB + sc] = if p & 1 == 1 { CELL_LAND } else { CELL_WATER };
                    }
                }
            }
        }

        let mut center_land = Vec::new();
        let mut starts = Vec::new();
        let mut segs = Vec::with_capacity(pairs.len());
        let mut pi = 0usize;
        while pi < pairs.len() {
            let k = pairs[pi].0;
            let fr = k as usize / SIMP_COLS;
            let fc = k as usize % SIMP_COLS;
            let cv = coarse[(fr / SIMP_SUB) * SIMP_COARSE_COLS + (fc / SIMP_SUB)] as usize;
            let fidx = cv * (SIMP_SUB * SIMP_SUB) + (fr % SIMP_SUB) * SIMP_SUB + (fc % SIMP_SUB);
            let is_land = fine[fidx] == CELL_LAND;
            let b = center_land.len() as i32;
            fine[fidx] = b;
            center_land.push(is_land);
            starts.push(segs.len() as u32);
            while pi < pairs.len() && pairs[pi].0 == k {
                segs.push(raw_segs[pairs[pi].1 as usize]);
                pi += 1;
            }
        }
        starts.push(segs.len() as u32);

        SimplifiedGrid { coarse, fine, center_land, starts, segs }
    }

    #[inline]
    fn cell_code(&self, fc: usize, fr: usize) -> i32 {
        let cv = self.coarse[(fr / SIMP_SUB) * SIMP_COARSE_COLS + (fc / SIMP_SUB)];
        if cv < 0 {
            return cv;
        }
        self.fine[cv as usize * (SIMP_SUB * SIMP_SUB) + (fr % SIMP_SUB) * SIMP_SUB + (fc % SIMP_SUB)]
    }

    #[inline]
    fn contains(&self, lon: f64, lat: f64) -> bool {
        let fc = ((lon + 180.0) / SIMP_STEP).floor() as i64;
        let fr = ((lat + 90.0) / SIMP_STEP).floor() as i64;
        if !(0..SIMP_COLS as i64).contains(&fc) || !(0..SIMP_ROWS as i64).contains(&fr) {
            return false;
        }
        let code = self.cell_code(fc as usize, fr as usize);
        if code == CELL_WATER {
            return false;
        }
        if code == CELL_LAND {
            return true;
        }
        let b = code as usize;
        let c = [
            -180.0 + (fc as f64 + 0.5) * SIMP_STEP,
            -90.0 + (fr as f64 + 0.5) * SIMP_STEP,
        ];
        let (min_x, max_x) = (c[0].min(lon), c[0].max(lon));
        let (min_y, max_y) = (c[1].min(lat), c[1].max(lat));
        let mut flips = 0u32;
        for s in &self.segs[self.starts[b] as usize..self.starts[b + 1] as usize] {
            if s[0].max(s[2]) < min_x
                || s[0].min(s[2]) > max_x
                || s[1].max(s[3]) < min_y
                || s[1].min(s[3]) > max_y
            {
                continue;
            }
            if crossing(c, [lon, lat], [s[0], s[1]], [s[2], s[3]]).is_some() {
                flips += 1;
            }
        }
        self.center_land[b] ^ (flips & 1 == 1)
    }

    fn planar_runs(&self, a: [f64; 2], b: [f64; 2], out: &mut Vec<(f64, f64)>, t_base: f64, t_span: f64) {
        let mut xs: Vec<f64> = Vec::new();
        walk_grid(a, b, 1.0, SIMP_COARSE_COLS as i64, SIMP_COARSE_ROWS as i64, |cc, cr, c0, c1| {
            let cv = self.coarse[cr * SIMP_COARSE_COLS + cc];
            if cv == CELL_WATER {
                return true;
            }
            if cv == CELL_LAND {
                push_run(out, t_base + c0 * t_span, t_base + c1 * t_span);
                return true;
            }
            let ca = lerp(a, b, c0);
            let cb = lerp(a, b, c1);
            let c_span = c1 - c0;
            walk_grid(ca, cb, SIMP_STEP, SIMP_COLS as i64, SIMP_ROWS as i64, |fc, fr, f0, f1| {
                let t0 = c0 + f0 * c_span;
                let t1 = c0 + f1 * c_span;
                let code = self.cell_code(fc, fr);
                if code == CELL_WATER {
                    return true;
                }
                if code == CELL_LAND {
                    push_run(out, t_base + t0 * t_span, t_base + t1 * t_span);
                    return true;
                }
                let bi = code as usize;
                let tm = (t0 + t1) * 0.5;
                let m = lerp(a, b, tm);
                let p0 = lerp(a, b, t0);
                let p1 = lerp(a, b, t1);
                let c = [
                    -180.0 + (fc as f64 + 0.5) * SIMP_STEP,
                    -90.0 + (fr as f64 + 0.5) * SIMP_STEP,
                ];
                let (s_min_x, s_max_x) = (p0[0].min(p1[0]), p0[0].max(p1[0]));
                let (s_min_y, s_max_y) = (p0[1].min(p1[1]), p0[1].max(p1[1]));
                let (m_min_x, m_max_x) = (c[0].min(m[0]), c[0].max(m[0]));
                let (m_min_y, m_max_y) = (c[1].min(m[1]), c[1].max(m[1]));
                xs.clear();
                let mut flips = 0u32;
                for s in &self.segs[self.starts[bi] as usize..self.starts[bi + 1] as usize] {
                    let (lo_x, hi_x) = if s[0] < s[2] { (s[0], s[2]) } else { (s[2], s[0]) };
                    let (lo_y, hi_y) = if s[1] < s[3] { (s[1], s[3]) } else { (s[3], s[1]) };
                    if hi_x >= s_min_x
                        && lo_x <= s_max_x
                        && hi_y >= s_min_y
                        && lo_y <= s_max_y
                        && let Some(t) = crossing(a, b, [s[0], s[1]], [s[2], s[3]])
                        && t >= t0
                        && t < t1
                    {
                        xs.push(t);
                    }
                    if hi_x >= m_min_x
                        && lo_x <= m_max_x
                        && hi_y >= m_min_y
                        && lo_y <= m_max_y
                        && crossing(c, m, [s[0], s[1]], [s[2], s[3]]).is_some()
                    {
                        flips += 1;
                    }
                }
                let mid_land = self.center_land[bi] ^ (flips & 1 == 1);
                if xs.is_empty() {
                    if mid_land {
                        push_run(out, t_base + t0 * t_span, t_base + t1 * t_span);
                    }
                    return true;
                }
                xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                let before_mid = xs.iter().filter(|&&x| x < tm).count();
                let mut on_land = mid_land ^ (before_mid & 1 == 1);
                let mut start = t0;
                for &x in &xs {
                    if on_land && x > start {
                        push_run(out, t_base + start * t_span, t_base + x * t_span);
                    }
                    on_land = !on_land;
                    start = x;
                }
                if on_land && t1 > start {
                    push_run(out, t_base + start * t_span, t_base + t1 * t_span);
                }
                true
            });
            true
        });
    }

    fn has_planar_land(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        SIMP_XS.with(|cell| {
            let mut xs = cell.borrow_mut();
            let mut hit = false;
            walk_grid(a, b, 1.0, SIMP_COARSE_COLS as i64, SIMP_COARSE_ROWS as i64, |cc, cr, c0, c1| {
                let cv = self.coarse[cr * SIMP_COARSE_COLS + cc];
                if cv == CELL_WATER {
                    return true;
                }
                if cv == CELL_LAND {
                    if c1 > c0 {
                        hit = true;
                        return false;
                    }
                    return true;
                }
                let ca = lerp(a, b, c0);
                let cb = lerp(a, b, c1);
                let c_span = c1 - c0;
                walk_grid(ca, cb, SIMP_STEP, SIMP_COLS as i64, SIMP_ROWS as i64, |fc, fr, f0, f1| {
                    let code = self.cell_code(fc, fr);
                    if code == CELL_WATER {
                        return true;
                    }
                    let t0 = c0 + f0 * c_span;
                    let t1 = c0 + f1 * c_span;
                    if code == CELL_LAND {
                        if t1 > t0 {
                            hit = true;
                            return false;
                        }
                        return true;
                    }
                    let bi = code as usize;
                    let tm = (t0 + t1) * 0.5;
                    let m = lerp(a, b, tm);
                    let p0 = lerp(a, b, t0);
                    let p1 = lerp(a, b, t1);
                    let c = [
                        -180.0 + (fc as f64 + 0.5) * SIMP_STEP,
                        -90.0 + (fr as f64 + 0.5) * SIMP_STEP,
                    ];
                    let (s_min_x, s_max_x) = (p0[0].min(p1[0]), p0[0].max(p1[0]));
                    let (s_min_y, s_max_y) = (p0[1].min(p1[1]), p0[1].max(p1[1]));
                    let (m_min_x, m_max_x) = (c[0].min(m[0]), c[0].max(m[0]));
                    let (m_min_y, m_max_y) = (c[1].min(m[1]), c[1].max(m[1]));
                    xs.clear();
                    let mut flips = 0u32;
                    for s in &self.segs[self.starts[bi] as usize..self.starts[bi + 1] as usize] {
                        let (lo_x, hi_x) = if s[0] < s[2] { (s[0], s[2]) } else { (s[2], s[0]) };
                        let (lo_y, hi_y) = if s[1] < s[3] { (s[1], s[3]) } else { (s[3], s[1]) };
                        if hi_x >= s_min_x
                            && lo_x <= s_max_x
                            && hi_y >= s_min_y
                            && lo_y <= s_max_y
                            && let Some(t) = crossing(a, b, [s[0], s[1]], [s[2], s[3]])
                            && t >= t0
                            && t < t1
                        {
                            xs.push(t);
                        }
                        if hi_x >= m_min_x
                            && lo_x <= m_max_x
                            && hi_y >= m_min_y
                            && lo_y <= m_max_y
                            && crossing(c, m, [s[0], s[1]], [s[2], s[3]]).is_some()
                        {
                            flips += 1;
                        }
                    }
                    let mid_land = self.center_land[bi] ^ (flips & 1 == 1);
                    if xs.is_empty() {
                        if mid_land && t1 > t0 {
                            hit = true;
                            return false;
                        }
                        return true;
                    }
                    xs.sort_unstable_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                    let before_mid = xs.iter().filter(|&&x| x < tm).count();
                    let mut on_land = mid_land ^ (before_mid & 1 == 1);
                    let mut start = t0;
                    for &x in xs.iter() {
                        if on_land && x > start {
                            hit = true;
                            return false;
                        }
                        on_land = !on_land;
                        start = x;
                    }
                    if on_land && t1 > start {
                        hit = true;
                        return false;
                    }
                    true
                });
                !hit
            });
            hit
        })
    }
}

pub struct LandClassifier {
    tree: RTree<RingEntry>,
    raster: Vec<u64>,
    simplified: SimplifiedGrid,
    corridor_segs: RTree<CorridorSeg>,
    corridor_grid: BitGrid,
    open_water: BitGrid,
    corridor_lines: Vec<Vec<[f64; 2]>>,
    detail: Option<crate::detail::DetailLand>,
}

/// One segment of a carved corridor centerline, with the corridor's half-width.
pub struct CorridorSeg {
    pub a: [f64; 2],
    pub b: [f64; 2],
    pub half_width_deg_lat: f64,
    /// The half-width the corridor file declares, without the raster padding.
    pub declared_half_width_deg_lat: f64,
    /// The centreline runs on water in the full-detail land, so the polygons
    /// already model this stretch and the band must not overrule them.
    pub sea: bool,
    min_lon: f64,
    min_lat: f64,
    max_lon: f64,
    max_lat: f64,
}

impl RTreeObject for CorridorSeg {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners([self.min_lon, self.min_lat], [self.max_lon, self.max_lat])
    }
}

pub struct RingEntry {
    pub min_lon: f64,
    pub min_lat: f64,
    pub max_lon: f64,
    pub max_lat: f64,
}

impl RTreeObject for RingEntry {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners([self.min_lon, self.min_lat], [self.max_lon, self.max_lat])
    }
}

#[derive(Deserialize)]
struct GeoJson {
    features: Vec<Feature>,
}

#[derive(Deserialize)]
struct Feature {
    geometry: Geometry,
}

#[derive(Deserialize)]
#[serde(tag = "type")]
enum Geometry {
    Polygon { coordinates: Vec<Vec<[f64; 2]>> },
    MultiPolygon { coordinates: Vec<Vec<Vec<[f64; 2]>>> },
}

/// A ring is just a list of (lon, lat) coordinates (closed polygon ring).
type Ring = Vec<[f64; 2]>;

impl LandClassifier {
    pub fn load(path: &str) -> Result<Self, Box<dyn std::error::Error>> {
        let detail_path = std::path::Path::new(path).with_file_name(DETAIL_FILE);
        let detail_str = detail_path.to_string_lossy().into_owned();
        let has_detail = detail_path.exists();

        let (base_res, detail_res) = rayon::join(
            || -> Result<_, String> {
                let data = fs::read_to_string(path).map_err(|e| e.to_string())?;
                let geojson: GeoJson = serde_json::from_str(&data).map_err(|e| e.to_string())?;
                drop(data);

                let mut all_rings: Vec<Ring> = Vec::new();
                let mut entries = Vec::new();

                for feature in geojson.features {
                    let polygon_groups = match feature.geometry {
                        Geometry::Polygon { coordinates } => vec![coordinates],
                        Geometry::MultiPolygon { coordinates } => coordinates,
                    };

                    for poly_coords in polygon_groups {
                        for ring_coords in poly_coords {
                            if ring_coords.len() < 3 { continue; }

                            let (mut min_lon, mut min_lat) = (f64::MAX, f64::MAX);
                            let (mut max_lon, mut max_lat) = (f64::MIN, f64::MIN);
                            for c in &ring_coords {
                                if c[0] < min_lon { min_lon = c[0]; }
                                if c[1] < min_lat { min_lat = c[1]; }
                                if c[0] > max_lon { max_lon = c[0]; }
                                if c[1] > max_lat { max_lat = c[1]; }
                            }

                            entries.push(RingEntry { min_lon, min_lat, max_lon, max_lat });
                            all_rings.push(ring_coords);
                        }
                    }
                }

                let (tree, simplified) = rayon::join(
                    || RTree::bulk_load(entries),
                    || SimplifiedGrid::build(&all_rings),
                );

                let ways_path = std::path::Path::new(path)
                    .parent()
                    .map(|d| d.join("waterways.geojson").to_string_lossy().into_owned())
                    .unwrap_or_else(|| "waterways.geojson".into());
                let ways = crate::waterways::load(&ways_path).unwrap_or_default();
                let ways_fp = crate::waterways::fingerprint(&ways_path);

                let cache_paths = raster_cache_paths(path);
                let cached = cache_paths
                    .iter()
                    .find_map(|p| Self::load_raster_cache(p, ways_fp).ok());
                let raster = if let Some(cached) = cached {
                    println!("  Land raster loaded from cache ({} MB).",
                        (cached.len() * 8) / 1_048_576);
                    cached
                } else {
                    println!("  Building land raster {}×{} = {}M cells via scanline (one-time, ~5-15s)...",
                        RASTER_COLS, RASTER_ROWS, (RASTER_COLS * RASTER_ROWS) / 1_000_000);

                    let mut raster = Self::build_raster_scanline(&all_rings);

                    if !ways.is_empty() {
                        let cleared = Self::carve_waterways(&mut raster, &ways);
                        println!(
                            "  {} waterway corridors carved ({} raster cells opened)",
                            ways.len(), cleared
                        );
                    }

                    let mut errors = Vec::new();
                    match cache_paths.iter().find(|p| match Self::save_raster_cache(p, &raster, ways_fp) {
                        Ok(()) => true,
                        Err(e) => {
                            errors.push(format!("{}: {}", p, e));
                            false
                        }
                    }) {
                        Some(p) => println!("  Raster cached to: {}", p),
                        None => eprintln!("  Warning: could not save raster cache: {}", errors.join("; ")),
                    }
                    raster
                };
                drop(all_rings);
                Ok((tree, simplified, ways, raster))
            },
            || -> Result<Option<crate::detail::DetailLand>, String> {
                if !has_detail {
                    return Ok(None);
                }
                let d = crate::detail::DetailLand::load(&detail_str).map_err(|e| e.to_string())?;
                println!(
                    "  Full-detail land: {} cells, {} segments, {} islets",
                    d.cell_count(), d.segment_count(), d.islet_count()
                );
                Ok(Some(d))
            },
        );

        let (tree, simplified, ways, raster) = base_res?;
        let detail = detail_res?;

        let mut corridor_entries: Vec<CorridorSeg> = Vec::new();
        for w in &ways {
            let hw = (w.half_width_km + RASTER_CELL * 111.0 / 2.0) / 111.0;
            for seg in w.points.windows(2) {
                let (a, b) = (seg[0], seg[1]);
                corridor_entries.push(CorridorSeg {
                    a, b,
                    half_width_deg_lat: hw,
                    declared_half_width_deg_lat: w.half_width_km / 111.0,
                    sea: false,
                    min_lon: a[0].min(b[0]) - hw * 4.0,
                    min_lat: a[1].min(b[1]) - hw,
                    max_lon: a[0].max(b[0]) + hw * 4.0,
                    max_lat: a[1].max(b[1]) + hw,
                });
            }
        }
        let corridor_lines = ways.iter().map(|w| w.points.clone()).collect();

        println!(
            "  Simplified land grid: {} boundary cells, {} segments",
            simplified.center_land.len(), simplified.segs.len()
        );
        let corridor_grid = BitGrid::from_corridors(&corridor_entries);
        let open_water = BitGrid::build_open_water_blocked(
            &simplified,
            &corridor_grid,
            detail.as_ref(),
            &raster,
        );
        let mut classifier = LandClassifier {
            tree,
            raster,
            simplified,
            corridor_segs: RTree::new(),
            corridor_grid,
            open_water,
            corridor_lines,
            detail,
        };
        corridor_entries.par_iter_mut().for_each(|seg| {
            seg.sea = classifier.centreline_on_water(seg.a, seg.b);
        });
        let sea = corridor_entries.iter().filter(|s| s.sea).count();
        if sea > 0 {
            println!("  {} of {} corridor segments run on mapped water", sea, corridor_entries.len());
        }
        classifier.corridor_segs = RTree::bulk_load(corridor_entries);
        Ok(classifier)
    }

    /// True when the full-detail land covers `a`→`b` and has at most 30% of it
    /// on land: a fjord, strait or harbour the coastline already maps.
    fn centreline_on_water(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        let Some(detail) = &self.detail else {
            return false;
        };
        let km = crate::router::haversine_km(a[0], a[1], b[0], b[1]);
        let n = ((km / 0.1).ceil() as usize).max(1);
        let mut land = 0usize;
        for i in 0..=n {
            let p = lerp(a, b, i as f64 / n as f64);
            match detail.contains(wrap_lon(p[0]), p[1]) {
                Some(true) => land += 1,
                Some(false) => {}
                None => return false,
            }
        }
        (land as f64) <= 0.3 * (n + 1) as f64
    }

    /// Scanline rasterization using even-odd rule.
    ///
    /// For each ring, scan each row in its bbox.
    /// For each row, find all x-crossings of the ring's edges at that row's latitude.
    /// Sort crossings, then fill between pairs (even-odd: toggle land/water).
    /// This is O(total_edges × avg_rows_per_edge) — much faster than per-cell PiP.
    fn build_raster_scanline(rings: &[Ring]) -> Vec<u64> {
        let total_cells = RASTER_COLS * RASTER_ROWS;
        let num_words = (total_cells + 63) / 64;
        let atomic: Vec<AtomicU64> = (0..num_words).map(|_| AtomicU64::new(0)).collect();

        // Process rings in parallel — each ring is independent
        rings.par_iter().for_each(|ring| {
            // Bbox in grid coords
            let (mut min_lat, mut max_lat) = (f64::MAX, f64::MIN);
            for c in ring.iter() {
                if c[1] < min_lat { min_lat = c[1]; }
                if c[1] > max_lat { max_lat = c[1]; }
            }

            let row_start = (((min_lat + 90.0) / RASTER_CELL) as usize).saturating_sub(1);
            let row_end = (((max_lat + 90.0) / RASTER_CELL) as usize + 2).min(RASTER_ROWS);

            for row in row_start..row_end {
                // Latitude of cell center
                let lat = -90.0 + (row as f64 + 0.5) * RASTER_CELL;

                // Find all x-crossings of ring edges at this latitude
                let mut crossings: Vec<f64> = Vec::new();
                let n = ring.len();
                for i in 0..n {
                    let (x0, y0) = (ring[i][0], ring[i][1]);
                    let j = (i + 1) % n;
                    let (x1, y1) = (ring[j][0], ring[j][1]);

                    // Edge crosses this scanline?
                    if (y0 <= lat && y1 > lat) || (y1 <= lat && y0 > lat) {
                        // Linear interpolation of x at lat
                        let t = (lat - y0) / (y1 - y0);
                        crossings.push(x0 + t * (x1 - x0));
                    }
                }

                if crossings.is_empty() { continue; }

                // Sort crossings, fill between pairs (even-odd rule)
                crossings.sort_by(|a, b| a.partial_cmp(b).unwrap());

                for pair in crossings.chunks(2) {
                    if pair.len() < 2 { break; }
                    let col_start = (((pair[0] + 180.0) / RASTER_CELL) as usize).min(RASTER_COLS);
                    let col_end   = (((pair[1] + 180.0) / RASTER_CELL) as usize + 1).min(RASTER_COLS);

                    for col in col_start..col_end {
                        let bit_idx = row * RASTER_COLS + col;
                        // XOR toggle for even-odd fill: holes cancel exterior
                        atomic[bit_idx / 64].fetch_xor(1u64 << (bit_idx % 64), Ordering::Relaxed);
                    }
                }
            }
        });

        atomic.into_iter().map(|a| a.into_inner()).collect()
    }

    fn load_raster_cache(path: &str, want_fp: u64) -> Result<Vec<u64>, Box<dyn std::error::Error>> {
        let mut f = fs::File::open(path)?;
        let mut buf = Vec::new();
        f.read_to_end(&mut buf)?;

        if buf.len() < 24 { return Err("too small".into()); }
        let magic   = u64::from_le_bytes(buf[0..8].try_into()?);
        let version = u32::from_le_bytes(buf[8..12].try_into()?);
        let wcount  = u32::from_le_bytes(buf[12..16].try_into()?) as usize;
        let fp      = u64::from_le_bytes(buf[16..24].try_into()?);

        if magic != RASTER_MAGIC  { return Err("magic mismatch".into()); }
        if version != RASTER_VERSION { return Err("version mismatch".into()); }
        // Editing waterways.geojson must not silently reuse a raster painted
        // from the old corridors.
        if fp != want_fp { return Err("waterway fingerprint mismatch".into()); }
        if buf.len() != 24 + wcount * 8 { return Err("size mismatch".into()); }

        let mut raster = vec![0u64; wcount];
        for (i, chunk) in buf[24..].chunks_exact(8).enumerate() {
            raster[i] = u64::from_le_bytes(chunk.try_into()?);
        }
        Ok(raster)
    }

    fn save_raster_cache(path: &str, raster: &[u64], fp: u64) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(dir) = std::path::Path::new(path).parent() {
            fs::create_dir_all(dir)?;
        }
        let tmp = format!("{}.{}.tmp", path, std::process::id());
        Self::write_raster(&tmp, raster, fp)?;
        fs::rename(&tmp, path)?;
        Ok(())
    }

    fn write_raster(path: &str, raster: &[u64], fp: u64) -> Result<(), Box<dyn std::error::Error>> {
        let mut f = std::io::BufWriter::new(fs::File::create(path)?);
        f.write_all(&RASTER_MAGIC.to_le_bytes())?;
        f.write_all(&RASTER_VERSION.to_le_bytes())?;
        f.write_all(&(raster.len() as u32).to_le_bytes())?;
        f.write_all(&fp.to_le_bytes())?;
        for &word in raster { f.write_all(&word.to_le_bytes())?; }
        f.flush()?;
        Ok(())
    }

    /// Paint each corridor into the raster as water, clearing the land bits in
    /// a band around its centerline. Runs after rasterization so it always
    /// wins: a corridor is an explicit statement that ships pass here.
    fn carve_waterways(raster: &mut [u64], ways: &[crate::waterways::Waterway]) -> usize {
        let mut cleared = 0usize;
        for w in ways {
            for seg in w.points.windows(2) {
                let (a, b) = (seg[0], seg[1]);
                // Step along the segment in units well under one raster cell so
                // the painted band has no gaps.
                let span_deg = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
                let steps = ((span_deg / (RASTER_CELL * 0.4)).ceil() as usize).max(1);
                for i in 0..=steps {
                    let t = i as f64 / steps as f64;
                    let lon = a[0] + t * (b[0] - a[0]);
                    let lat = a[1] + t * (b[1] - a[1]);
                    // Convert the half-width to degrees; longitude degrees
                    // shrink with latitude, so widen the column span to match.
                    let half_lat = w.half_width_km / 111.0;
                    let half_lon = half_lat / lat.to_radians().cos().abs().max(0.05);
                    let r0 = (((lat - half_lat + 90.0) / RASTER_CELL) as isize).max(0) as usize;
                    let r1 = (((lat + half_lat + 90.0) / RASTER_CELL) as usize + 1).min(RASTER_ROWS);
                    let c0 = (((lon - half_lon + 180.0) / RASTER_CELL) as isize).max(0) as usize;
                    let c1 = (((lon + half_lon + 180.0) / RASTER_CELL) as usize + 1).min(RASTER_COLS);
                    for row in r0..r1 {
                        for col in c0..c1 {
                            let bit = row * RASTER_COLS + col;
                            let word = &mut raster[bit / 64];
                            let mask = 1u64 << (bit % 64);
                            if *word & mask != 0 {
                                *word &= !mask;
                                cleared += 1;
                            }
                        }
                    }
                }
            }
        }
        cleared
    }

    pub fn ring_count(&self) -> usize { 0 }

    /// True if any carved corridor passes through this cell. The quadtree uses
    /// this to force subdivision: a corridor is ~2.4km wide, far below the
    /// ~19km grid spacing `classify_cell` samples a shallow cell at, so without
    /// it a depth-10 cell over the Amazon reads as solid land, becomes a leaf,
    /// and the corridor inside it is never resolved.
    pub fn overlaps_corridor(&self, min_lon: f64, min_lat: f64, max_lon: f64, max_lat: f64) -> bool {
        let env = AABB::from_corners([min_lon, min_lat], [max_lon, max_lat]);
        self.corridor_segs.locate_in_envelope_intersecting(&env).next().is_some()
    }

    /// True if the point is water only because a corridor was carved there:
    /// inside the carved band and on polygon land.
    pub fn carved_only(&self, lon: f64, lat: f64) -> bool {
        self.in_corridor(lon, lat) && self.in_polygons(wrap_lon(lon), lat)
    }

    /// Centrelines of the carved corridors, mouth first.
    pub fn corridor_lines(&self) -> &[Vec<[f64; 2]>] {
        &self.corridor_lines
    }

    /// True if the point lies inside a carved corridor, i.e. water we declared
    /// navigable even though the land polygons disagree.
    pub fn in_corridor(&self, lon: f64, lat: f64) -> bool {
        self.in_corridor_width(lon, lat, Width::Carved)
    }

    fn in_corridor_width(&self, lon: f64, lat: f64, width: Width) -> bool {
        let env = AABB::from_corners([lon, lat], [lon, lat]);
        for seg in self.corridor_segs.locate_in_envelope_intersecting(&env) {
            // Distance in degrees, with longitude scaled by cos(lat) so the
            // corridor is the stated width on the ground rather than on the
            // lon/lat plane.
            let k = lat.to_radians().cos().abs().max(0.05);
            let (px, py) = ((lon - seg.a[0]) * k, lat - seg.a[1]);
            let (dx, dy) = ((seg.b[0] - seg.a[0]) * k, seg.b[1] - seg.a[1]);
            let len2 = dx * dx + dy * dy;
            let t = if len2 == 0.0 { 0.0 } else { ((px * dx + py * dy) / len2).clamp(0.0, 1.0) };
            let (qx, qy) = (px - t * dx, py - t * dy);
            if seg.sea && width != Width::Carved {
                continue;
            }
            let hw = match width {
                Width::Carved | Width::Decree => seg.half_width_deg_lat,
                Width::Drawn => seg.declared_half_width_deg_lat.min(DRAWN_KM / 111.0),
            };
            if (qx * qx + qy * qy).sqrt() <= hw {
                return true;
            }
        }
        false
    }

    /// O(1) bitmap lookup — ~1ns per call.
    /// Longitude is normalized into [-180, 180) so callers may pass
    /// "unwrapped" antimeridian-crossing coordinates (e.g. 181° → -179°).
    #[inline]
    pub fn is_land(&self, lon: f64, lat: f64) -> bool {
        let mut lon = lon;
        while lon >= 180.0 { lon -= 360.0; }
        while lon < -180.0 { lon += 360.0; }
        let col = ((lon + 180.0) / RASTER_CELL) as usize;
        let row = ((lat + 90.0)  / RASTER_CELL) as usize;
        if col >= RASTER_COLS || row >= RASTER_ROWS { return false; }
        let bit_idx = row * RASTER_COLS + col;
        (self.raster[bit_idx / 64] >> (bit_idx % 64)) & 1 == 1
    }

    /// R-tree bbox overlap check — used for the open-ocean fast-path in LOS.
    #[inline]
    pub fn overlaps_land(&self, min_lon: f64, min_lat: f64, max_lon: f64, max_lat: f64) -> bool {
        if max_lon - min_lon >= 360.0 {
            return self.overlaps_land_planar(-180.0, min_lat, 180.0, max_lat);
        }
        let shift = ((min_lon + 180.0) / 360.0).floor() * 360.0;
        let (min_lon, max_lon) = (min_lon - shift, max_lon - shift);
        self.overlaps_land_planar(min_lon, min_lat, max_lon.min(180.0), max_lat)
            || (max_lon > 180.0 && self.overlaps_land_planar(-180.0, min_lat, max_lon - 360.0, max_lat))
    }

    fn overlaps_land_planar(&self, min_lon: f64, min_lat: f64, max_lon: f64, max_lat: f64) -> bool {
        let envelope = AABB::from_corners([min_lon, min_lat], [max_lon, max_lat]);
        self.tree.locate_in_envelope_intersecting(&envelope).next().is_some()
    }

    /// Land test that is precise near small islands and raster-backed elsewhere.
    ///
    /// Tiny islands (Bermuda) are smeared by the 0.02° (~2.2km) raster, which
    /// breaks short port connectors. Here we run an exact even-odd
    /// point-in-polygon against the kept island-scale rings; if the point sits
    /// inside one it's land. If no island ring covers the point we fall back to
    /// the raster `is_land` — accurate enough away from tiny features (e.g. on
    /// continental coasts) and cheap. Holes cancel exterior rings via the shared
    /// even-odd toggle, matching the raster fill.
    pub fn is_land_precise(&self, lon: f64, lat: f64) -> bool {
        let lon = wrap_lon(lon);
        // A carved corridor is water by decree. Exact ring geometry would say
        // land here (rivers are land in the source polygons), so this has to be
        // checked before anything else or port connectors up a river fail.
        if self.in_corridor_width(lon, lat, Width::Decree) {
            return false;
        }
        self.in_polygons(lon, lat)
    }

    fn in_polygons(&self, lon: f64, lat: f64) -> bool {
        if let Some(land) = self.detail.as_ref().and_then(|d| d.contains(lon, lat)) {
            return land;
        }
        self.in_simplified(lon, lat) || self.detail.as_ref().is_some_and(|d| d.in_islet(lon, lat))
    }

    /// The exact land test against the simplified polygons alone, ignoring
    /// full-detail land and corridors.
    pub fn in_simplified(&self, lon: f64, lat: f64) -> bool {
        self.simplified.contains(lon, lat)
    }

    /// The stretches of the straight segment `a`→`b` that lie on land, as
    /// fractions `(t0, t1)` of the way from `a` to `b`, in order. Exact: built
    /// from the segment's crossings with every ring edge plus one containment
    /// test at `a`, so a 50m causeway counts the same as a continent. Corridor
    /// water counts at drawn width, so on a river the coastline maps as land
    /// edges keep to the centreline chain. Longitudes may be unwrapped past ±180.
    pub fn land_runs(&self, a: [f64; 2], b: [f64; 2]) -> Vec<(f64, f64)> {
        self.runs(a, b, Width::Drawn)
    }

    /// Length in km of the segment `a`→`b` that `land_runs` calls land.
    pub fn land_km(&self, a: [f64; 2], b: [f64; 2]) -> f64 {
        let total = crate::router::haversine_km(a[0], a[1], b[0], b[1]);
        self.land_runs(a, b).iter().map(|(t0, t1)| (t1 - t0) * total).sum()
    }

    /// True if the segment `a`→`b` stays strictly in open water clear of all land,
    /// detail zones, islets, corridors, and the raster coastal buffer.
    #[inline]
    pub fn is_open_water_segment(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        !self.open_water.segment_hits(a, b)
    }

    /// True if the segment `a`→`b` passes near a carved corridor.
    pub fn near_corridor(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        self.corridor_grid.segment_hits(a, b)
    }

    /// Length in km of the segment `a`→`b` that lies inside the land polygons,
    /// counting corridor water as land.
    pub fn polygon_land_km(&self, a: [f64; 2], b: [f64; 2]) -> f64 {
        if self.is_open_water_segment(a, b) {
            return 0.0;
        }
        let total = crate::router::haversine_km(a[0], a[1], b[0], b[1]);
        self.polygon_runs(a, b).iter().map(|(t0, t1)| (t1 - t0) * total).sum()
    }

    fn islet_runs(&self, a: [f64; 2], b: [f64; 2]) -> Vec<(f64, f64)> {
        let Some(detail) = &self.detail else {
            return Vec::new();
        };
        let pieces = planar_pieces(a, b);
        if pieces.1.is_none() {
            return detail.islet_runs(pieces.0.0, pieces.0.1);
        }
        let mut out = Vec::new();
        for (pa, pb, t0, t1) in pieces.iter() {
            let map = |(u0, u1): (f64, f64)| (t0 + u0 * (t1 - t0), t0 + u1 * (t1 - t0));
            out.extend(detail.islet_runs(pa, pb).into_iter().map(map));
        }
        crate::detail::merge(out)
    }

    fn has_islet_land(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        let Some(detail) = &self.detail else {
            return false;
        };
        planar_pieces(a, b)
            .iter()
            .any(|(pa, pb, _, _)| detail.has_islet_land(pa, pb))
    }

    fn has_simplified_land(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        planar_pieces(a, b)
            .iter()
            .any(|(pa, pb, _, _)| self.simplified.has_planar_land(pa, pb))
    }

    fn has_polygon_land(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        let Some(detail) = &self.detail else {
            return self.has_simplified_land(a, b);
        };
        let pieces = planar_pieces(a, b);
        let touches_detail = pieces.iter().any(|(pa, pb, _, _)| detail.touches(pa, pb));
        if !touches_detail {
            return self.has_simplified_land(a, b) || self.has_islet_land(a, b);
        }
        POLY_COV.with(|cell| {
            let mut guard = cell.borrow_mut();
            let (covered, land) = &mut *guard;
            covered.clear();
            land.clear();
            for (pa, pb, t0, t1) in pieces.iter() {
                if detail.runs_into(pa, pb, (t0, t1 - t0), covered, land, true) {
                    return true;
                }
            }
            if covered.is_empty() {
                return self.has_simplified_land(a, b) || self.has_islet_land(a, b);
            }
            if covered.len() == 1 && covered[0].0 <= 1e-12 && covered[0].1 >= 1.0 - 1e-12 {
                return false;
            }
            let mut cursor = 0.0;
            for &(c0, c1) in covered.iter() {
                if c0 > cursor + 1e-12 {
                    let ga = lerp(a, b, cursor);
                    let gb = lerp(a, b, c0);
                    if self.has_simplified_land(ga, gb) || self.has_islet_land(ga, gb) {
                        return true;
                    }
                }
                cursor = cursor.max(c1);
            }
            if cursor < 1.0 - 1e-12 {
                let ga = lerp(a, b, cursor);
                let gb = b;
                if self.has_simplified_land(ga, gb) || self.has_islet_land(ga, gb) {
                    return true;
                }
            }
            false
        })
    }

    fn runs(&self, a: [f64; 2], b: [f64; 2], width: Width) -> Vec<(f64, f64)> {
        if self.is_open_water_segment(a, b) {
            return Vec::new();
        }
        let near_corridor = self.corridor_grid.segment_hits(a, b);
        let mut runs = self.polygon_runs(a, b);
        if near_corridor && !runs.is_empty() {
            runs = self.subtract_corridors(a, b, &runs, width);
        }
        runs
    }

    fn polygon_runs(&self, a: [f64; 2], b: [f64; 2]) -> Vec<(f64, f64)> {
        let Some(detail) = &self.detail else {
            return self.simplified_runs(a, b);
        };
        let pieces = planar_pieces(a, b);
        let mut covered = Vec::new();
        let mut land = Vec::new();
        for (pa, pb, t0, t1) in pieces.iter() {
            detail.runs_into(pa, pb, (t0, t1 - t0), &mut covered, &mut land, false);
        }
        if covered.len() == 1 && covered[0].0 <= 1e-12 && covered[0].1 >= 1.0 - 1e-12 {
            return land;
        }
        if covered.is_empty() {
            let mut simplified = self.simplified_runs(a, b);
            let islets = self.islet_runs(a, b);
            if !islets.is_empty() {
                simplified.extend(islets);
                simplified = crate::detail::merge(simplified);
            }
            return simplified;
        }
        let mut simplified = self.simplified_runs(a, b);
        let islets = self.islet_runs(a, b);
        if !islets.is_empty() {
            simplified.extend(islets);
            simplified = crate::detail::merge(simplified);
        }
        land.extend(outside(&simplified, &covered));
        crate::detail::merge(land)
    }

    fn simplified_runs(&self, a: [f64; 2], b: [f64; 2]) -> Vec<(f64, f64)> {
        let mut runs = Vec::new();
        for (pa, pb, t0, t1) in planar_pieces(a, b).iter() {
            self.simplified.planar_runs(pa, pb, &mut runs, t0, t1 - t0);
        }
        runs
    }

    /// True when the straight segment `a`→`b` touches no land at all.
    pub fn segment_clear(&self, a: [f64; 2], b: [f64; 2]) -> bool {
        self.drawn_segment_clear(a, b, false, false, 0.0)
    }

    /// If `port`→`node` is clear except for an origin berth up to `berth_km`,
    /// returns the land length in km; otherwise `None`.
    pub fn connector_land_km(&self, port: [f64; 2], node: [f64; 2], berth_km: f64) -> Option<f64> {
        if port == node || self.is_open_water_segment(port, node) {
            return Some(0.0);
        }
        let runs = self.runs(port, node, Width::Drawn);
        if runs.is_empty() {
            return Some(0.0);
        }
        let total = crate::router::haversine_km(port[0], port[1], node[0], node[1]);
        let berth_t = if total > 0.0 { berth_km / total } else { 1.0 };
        if runs.iter().all(|&(t0, t1)| t0 <= 0.0 && t1 <= berth_t) {
            Some(runs.iter().map(|(t0, t1)| (t1 - t0) * total).sum())
        } else {
            None
        }
    }

    /// True when the segment `a`→`b`, a line that will be drawn as it is, is
    /// in water except for a berth at either end: a port pin sits on its quay,
    /// so the land run that starts at a flagged end may be up to `berth_km`
    /// long. Any other land, such as a mole the line crosses after leaving the
    /// quay, fails it. Corridor water counts only within 150m of the
    /// centreline, since a straight line anywhere else in the band cuts the
    /// bends of the fjord or river the corridor follows.
    pub fn drawn_segment_clear(
        &self,
        a: [f64; 2],
        b: [f64; 2],
        a_berth: bool,
        b_berth: bool,
        berth_km: f64,
    ) -> bool {
        if self.is_open_water_segment(a, b) {
            return true;
        }
        let near_corridor = self.corridor_grid.segment_hits(a, b);
        if !a_berth && !b_berth && !near_corridor {
            return !self.has_polygon_land(a, b);
        }
        let runs = self.polygon_runs(a, b);
        if runs.is_empty() {
            return true;
        }
        if !near_corridor {
            return berths_only(&runs, a, b, a_berth, b_berth, berth_km);
        }
        self.corridor_subtracted_berths_only(a, b, &runs, Width::Drawn, (a_berth, b_berth, berth_km))
    }

    fn collect_corridor_segs(&self, a: [f64; 2], b: [f64; 2], width: Width) -> Vec<&CorridorSeg> {
        let mut segs = Vec::new();
        for (pa, pb, _, _) in planar_pieces(a, b).iter() {
            let env = AABB::from_corners(
                [pa[0].min(pb[0]), pa[1].min(pb[1])],
                [pa[0].max(pb[0]), pa[1].max(pb[1])],
            );
            for seg in self.corridor_segs.locate_in_envelope_intersecting(&env) {
                if seg.sea && width != Width::Carved {
                    continue;
                }
                segs.push(seg);
            }
        }
        segs
    }

    fn point_in_segs(segs: &[&CorridorSeg], lon: f64, lat: f64, width: Width) -> bool {
        let k = lat.to_radians().cos().abs().max(0.05);
        for seg in segs {
            if lon < seg.min_lon || lon > seg.max_lon || lat < seg.min_lat || lat > seg.max_lat {
                continue;
            }
            let (px, py) = ((lon - seg.a[0]) * k, lat - seg.a[1]);
            let (dx, dy) = ((seg.b[0] - seg.a[0]) * k, seg.b[1] - seg.a[1]);
            let len2 = dx * dx + dy * dy;
            let t = if len2 == 0.0 { 0.0 } else { ((px * dx + py * dy) / len2).clamp(0.0, 1.0) };
            let (qx, qy) = (px - t * dx, py - t * dy);
            let hw = match width {
                Width::Carved | Width::Decree => seg.half_width_deg_lat,
                Width::Drawn => seg.declared_half_width_deg_lat.min(DRAWN_KM / 111.0),
            };
            if qx * qx + qy * qy <= hw * hw {
                return true;
            }
        }
        false
    }

    fn corridor_subtracted_berths_only(
        &self,
        a: [f64; 2],
        b: [f64; 2],
        runs: &[(f64, f64)],
        width: Width,
        berth: (bool, bool, f64),
    ) -> bool {
        let (a_berth, b_berth, berth_km) = berth;
        const STEP_KM: f64 = 0.025;
        let total = crate::router::haversine_km(a[0], a[1], b[0], b[1]);
        let berth_t = if total > 0.0 { berth_km / total } else { 1.0 };
        let total = total.max(1e-9);
        let ok_run = |s: f64, e: f64| {
            (a_berth && s <= 0.0 && e <= berth_t) || (b_berth && e >= 1.0 && s >= 1.0 - berth_t)
        };
        for &(t0, t1) in runs {
            let p0 = lerp(a, b, t0);
            let p1 = lerp(a, b, t1);
            let Some((h0, h1)) = self.corridor_grid.hit_t_range(p0, p1) else {
                if !ok_run(t0, t1) {
                    return false;
                }
                continue;
            };
            let span = t1 - t0;
            let tc0 = t0 + h0 * span;
            let tc1 = t0 + h1 * span;
            if tc0 > t0 && !ok_run(t0, tc0) {
                return false;
            }
            if tc1 < t1 && !ok_run(tc1, t1) {
                return false;
            }
            let segs = self.collect_corridor_segs(lerp(a, b, tc0), lerp(a, b, tc1), width);
            if segs.is_empty() {
                if !ok_run(t0, t1) {
                    return false;
                }
                continue;
            }
            let n = ((span * total / STEP_KM).ceil() as usize).max(1);
            let i0 = ((h0 * n as f64).floor() as usize).min(n);
            let i1 = ((h1 * n as f64).ceil() as usize).min(n);
            let mut open: Option<f64> = if i0 > 0 { Some(t0) } else { None };
            for i in i0..=i1 {
                let t = t0 + span * i as f64 / n as f64;
                let p = lerp(a, b, t);
                let land = !Self::point_in_segs(&segs, wrap_lon(p[0]), p[1], width);
                match (land, open) {
                    (true, None) => {
                        if !((a_berth && t <= 0.0) || (b_berth && t >= 1.0 - berth_t)) {
                            return false;
                        }
                        open = Some(t);
                    }
                    (false, Some(s)) => {
                        if !ok_run(s, t) {
                            return false;
                        }
                        open = None;
                    }
                    _ => {}
                }
            }
            if let Some(s) = open {
                if !ok_run(s, t1) {
                    return false;
                }
            } else if i1 < n && !ok_run(t0 + span * i1 as f64 / n as f64, t1) {
                return false;
            }
        }
        true
    }

    fn subtract_corridors(&self, a: [f64; 2], b: [f64; 2], runs: &[(f64, f64)], width: Width) -> Vec<(f64, f64)> {
        const STEP_KM: f64 = 0.025;
        let total = crate::router::haversine_km(a[0], a[1], b[0], b[1]).max(1e-9);
        let mut out = Vec::new();
        for &(t0, t1) in runs {
            let p0 = lerp(a, b, t0);
            let p1 = lerp(a, b, t1);
            let Some((h0, h1)) = self.corridor_grid.hit_t_range(p0, p1) else {
                out.push((t0, t1));
                continue;
            };
            let span = t1 - t0;
            let tc0 = t0 + h0 * span;
            let tc1 = t0 + h1 * span;
            let segs = self.collect_corridor_segs(lerp(a, b, tc0), lerp(a, b, tc1), width);
            if segs.is_empty() {
                out.push((t0, t1));
                continue;
            }
            let n = ((span * total / STEP_KM).ceil() as usize).max(1);
            let i0 = ((h0 * n as f64).floor() as usize).min(n);
            let i1 = ((h1 * n as f64).ceil() as usize).min(n);
            let mut open: Option<f64> = if i0 > 0 { Some(t0) } else { None };
            for i in i0..=i1 {
                let t = t0 + span * i as f64 / n as f64;
                let p = lerp(a, b, t);
                let land = !Self::point_in_segs(&segs, wrap_lon(p[0]), p[1], width);
                match (land, open) {
                    (true, None) => open = Some(t),
                    (false, Some(s)) => {
                        out.push((s, t));
                        open = None;
                    }
                    _ => {}
                }
            }
            if let Some(s) = open {
                out.push((s, t1));
            } else if i1 < n {
                out.push((t0 + span * i1 as f64 / n as f64, t1));
            }
        }
        out
    }

    /// True if a *small* (island-scale) land ring intersects the cell — i.e. a
    /// ring whose own bounding box is at most `max_feature_deg` across. Used by
    /// the quadtree to force subdivision around small islands (e.g. Bermuda)
    /// that the coarse grid-sampling in `classify_cell` would otherwise step
    /// over and swallow into open ocean. Big continental rings are ignored here
    /// (their large bbox exceeds the threshold), so this never over-subdivides
    /// open water that merely clips a continent's bbox corner.
    pub fn has_island_feature(
        &self,
        min_lon: f64, min_lat: f64,
        max_lon: f64, max_lat: f64,
        max_feature_deg: f64,
    ) -> bool {
        let envelope = AABB::from_corners([min_lon, min_lat], [max_lon, max_lat]);
        self.tree
            .locate_in_envelope_intersecting(&envelope)
            .any(|e| (e.max_lon - e.min_lon).max(e.max_lat - e.min_lat) <= max_feature_deg)
    }
}

/// Where the raster cache may live: next to the land file, then in
/// `MARLIN_CACHE_DIR` or the system temp dir for a read-only data dir.
fn raster_cache_paths(land_path: &str) -> Vec<String> {
    let name = std::path::Path::new(land_path)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "land".into());
    let dir = std::env::var_os("MARLIN_CACHE_DIR")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| std::env::temp_dir().join("marlin"));
    let mut source = std::collections::hash_map::DefaultHasher::new();
    std::fs::canonicalize(land_path).unwrap_or_else(|_| land_path.into()).hash(&mut source);
    if let Ok(meta) = std::fs::metadata(land_path) {
        meta.len().hash(&mut source);
        meta.modified().ok().hash(&mut source);
    }
    vec![
        format!("{}.raster", land_path),
        dir.join(format!("{}-{:016x}.raster", name, source.finish())).to_string_lossy().into_owned(),
    ]
}

#[inline]
fn wrap_lon(lon: f64) -> f64 {
    (lon + 180.0).rem_euclid(360.0) - 180.0
}

fn berths_only(runs: &[(f64, f64)], a: [f64; 2], b: [f64; 2], a_berth: bool, b_berth: bool, berth_km: f64) -> bool {
    if runs.is_empty() {
        return true;
    }
    let total = crate::router::haversine_km(a[0], a[1], b[0], b[1]);
    let berth_t = if total > 0.0 { berth_km / total } else { 1.0 };
    runs.iter().all(|&(t0, t1)| {
        (a_berth && t0 <= 0.0 && t1 <= berth_t) || (b_berth && t1 >= 1.0 && t0 >= 1.0 - berth_t)
    })
}

#[inline]
fn lerp(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

type PlanarPiece = ([f64; 2], [f64; 2], f64, f64);

struct PlanarPieces(PlanarPiece, Option<PlanarPiece>);

impl PlanarPieces {
    #[inline]
    fn iter(&self) -> impl Iterator<Item = PlanarPiece> {
        std::iter::once(self.0).chain(self.1)
    }
}

#[inline]
fn planar_pieces(a: [f64; 2], b: [f64; 2]) -> PlanarPieces {
    let shift = wrap_lon(a[0]) - a[0];
    let (pa, pb) = ([a[0] + shift, a[1]], [b[0] + shift, b[1]]);
    let edge = if pb[0] > 180.0 { 180.0 } else if pb[0] < -180.0 { -180.0 } else {
        return PlanarPieces((pa, pb, 0.0, 1.0), None);
    };
    let t = (edge - pa[0]) / (pb[0] - pa[0]);
    let mid = lerp(pa, pb, t);
    let wrap = if edge > 0.0 { -360.0 } else { 360.0 };
    PlanarPieces(
        (pa, mid, 0.0, t),
        Some(([mid[0] + wrap, mid[1]], [pb[0] + wrap, pb[1]], t, 1.0)),
    )
}

/// The parts of `runs` outside every interval in `covered`; both sorted.
fn outside(runs: &[(f64, f64)], covered: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for &(s, e) in runs {
        let mut start = s;
        for &(c0, c1) in covered {
            if c1 <= start || c0 >= e {
                continue;
            }
            if c0 > start {
                out.push((start, c0));
            }
            start = start.max(c1);
        }
        if e > start {
            out.push((start, e));
        }
    }
    out
}

#[inline]
pub(crate) fn crossing(p: [f64; 2], q: [f64; 2], r0: [f64; 2], r1: [f64; 2]) -> Option<f64> {
    let (rx, ry) = (q[0] - p[0], q[1] - p[1]);
    let (sx, sy) = (r1[0] - r0[0], r1[1] - r0[1]);
    let denom = rx * sy - ry * sx;
    if denom.abs() < 1e-18 {
        return None;
    }
    let (wx, wy) = (r0[0] - p[0], r0[1] - p[1]);
    let t = (wx * sy - wy * sx) / denom;
    let u = (wx * ry - wy * rx) / denom;
    ((0.0..=1.0).contains(&t) && (0.0..1.0).contains(&u)).then_some(t)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::fs;

    /// A file of its own per call: test processes run side by side, and the
    /// raster cache written next to a shared name raced between them.
    fn temp_file(name: &str, contents: &str) -> String {
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut path = std::env::temp_dir().join(format!("marlin-land-{}-{}", std::process::id(), call));
        fs::create_dir_all(&path).unwrap();
        path.push(name);
        fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_string()
    }

    pub(crate) fn fixture(dir: &str, land: &str, ways: Option<&str>) -> LandClassifier {
        let mut d = std::env::temp_dir();
        d.push(dir);
        fs::create_dir_all(&d).unwrap();
        let land_path = d.join("land.geojson.json");
        fs::write(&land_path, land).unwrap();
        let _ = fs::remove_file(d.join("land.geojson.json.raster"));
        let ways_path = d.join("waterways.geojson");
        match ways {
            Some(w) => fs::write(&ways_path, w).unwrap(),
            None => { let _ = fs::remove_file(&ways_path); }
        }
        LandClassifier::load(land_path.to_str().unwrap()).unwrap()
    }

    #[test]
    fn a_read_only_data_dir_caches_the_raster_elsewhere() {
        use std::os::unix::fs::PermissionsExt;
        let dir = std::env::temp_dir().join("marlin_ro_data");
        let _ = fs::set_permissions(&dir, fs::Permissions::from_mode(0o755));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let land = dir.join("ro_land.geojson.json");
        fs::write(&land, THIN_ISLAND).unwrap();
        let fallback = &raster_cache_paths(land.to_str().unwrap())[1];
        let _ = fs::remove_file(fallback);
        fs::set_permissions(&dir, fs::Permissions::from_mode(0o555)).unwrap();
        LandClassifier::load(land.to_str().unwrap()).unwrap();
        fs::set_permissions(&dir, fs::Permissions::from_mode(0o755)).unwrap();
        assert!(!dir.join("ro_land.geojson.json.raster").exists());
        assert!(std::path::Path::new(fallback).exists(), "{fallback}");
    }

    fn fjord(name: &str, channel: bool) -> LandClassifier {
        let outer = vec![[10.0, 50.0], [10.2, 50.0], [10.2, 50.1], [10.0, 50.1], [10.0, 50.0]];
        let hole = vec![[10.02, 50.045], [10.18, 50.045], [10.18, 50.055], [10.02, 50.055], [10.02, 50.045]];
        let rings = if channel { vec![outer, hole] } else { vec![outer] };
        let mut d = std::env::temp_dir();
        d.push(name);
        fs::create_dir_all(&d).unwrap();
        crate::detail::tests::write_shp(&d.join("land.shp"), &[rings.clone()]);
        crate::detail::DetailLand::build(
            d.join("land.shp").to_str().unwrap(), &[([10.1, 50.05], 30.0)], &[], &[],
            d.join(DETAIL_FILE).to_str().unwrap(),
        ).unwrap();
        let land = serde_json::json!({"features": [{"geometry": {"type": "Polygon", "coordinates": rings}}]});
        let ways = r#"{"features":[{"properties":{"name":"f","halfWidthKm":0.8},
            "geometry":{"type":"LineString","coordinates":[[10.03,50.05],[10.17,50.05]]}}]}"#;
        fixture(name, &land.to_string(), Some(ways))
    }

    #[test]
    fn a_corridor_on_mapped_water_leaves_the_coastline_alone() {
        let c = fjord("corridor_sea", true);
        assert!(!c.is_land_precise(10.1, 50.05));
        assert!(c.is_land_precise(10.1, 50.06), "the bank inside the band stays land");
        assert!(!c.segment_clear([10.05, 50.05], [10.15, 50.06]));
        assert!(c.segment_clear([10.05, 50.05], [10.15, 50.05]));
    }

    #[test]
    fn a_corridor_over_mapped_land_is_still_water() {
        let c = fjord("corridor_river", false);
        assert!(!c.is_land_precise(10.1, 50.05));
        assert!(!c.is_land_precise(10.1, 50.06));
        assert!(c.segment_clear([10.05, 50.05], [10.15, 50.05]));
        assert!(!c.segment_clear([10.05, 50.05], [10.15, 50.06]), "an edge across the band cuts the bank");
    }

    const THIN_ISLAND: &str = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
        [[[10.0,10.0],[10.002,10.0],[10.002,10.5],[10.0,10.5],[10.0,10.0]]]}}]}"#;

    #[test]
    fn land_runs_find_an_island_narrower_than_the_raster() {
        let c = fixture("land_runs_thin", THIN_ISLAND, None);
        let runs = c.land_runs([9.9, 10.25], [10.1, 10.25]);
        assert_eq!(runs.len(), 1, "one crossing of a 200m island: {runs:?}");
        let (t0, t1) = runs[0];
        assert!((t0 - 0.5).abs() < 1e-6 && (t1 - 0.51).abs() < 1e-6, "{runs:?}");
        assert!(!c.segment_clear([9.9, 10.25], [10.1, 10.25]));
        assert!(c.segment_clear([9.9, 10.25], [9.99, 10.4]), "stays west of the island");
        assert!(c.segment_clear([9.9, 10.6], [10.1, 10.6]), "passes north of it");
    }

    #[test]
    fn land_runs_start_at_a_pin_on_land() {
        let c = fixture("land_runs_pin", THIN_ISLAND, None);
        let runs = c.land_runs([10.001, 10.25], [10.1, 10.25]);
        assert_eq!(runs.len(), 1);
        assert_eq!(runs[0].0, 0.0, "run starts at the pin: {runs:?}");
    }

    #[test]
    fn berth_exemption_covers_the_quay_but_not_a_mole_beyond_it() {
        let quay_and_mole = r#"{"features":[
            {"geometry":{"type":"Polygon","coordinates":[[[10.0,10.0],[10.002,10.0],[10.002,10.5],[10.0,10.5],[10.0,10.0]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[10.01,10.0],[10.011,10.0],[10.011,10.5],[10.01,10.5],[10.01,10.0]]]}}
        ]}"#;
        let c = fixture("berth_mole", quay_and_mole, None);
        let pin = [10.0015, 10.25];
        assert!(c.drawn_segment_clear(pin, [10.008, 10.25], true, false, 0.6),
            "leaving the quay into the basin is fine");
        assert!(!c.drawn_segment_clear(pin, [10.05, 10.25], true, false, 0.6),
            "crossing the mole after the basin is not");
        assert!(!c.drawn_segment_clear(pin, [10.008, 10.25], false, false, 0.6),
            "without the berth flag the quay itself is land");
        assert!(c.drawn_segment_clear([10.008, 10.25], pin, false, true, 0.6),
            "the exemption works at the far end too");
        let inland = [10.0015, 10.25];
        assert!(!c.drawn_segment_clear(inland, [9.9, 10.25], true, false, 0.05),
            "a quay run longer than the berth allowance fails");
        let in_basin = [10.006, 10.25];
        assert!(!c.drawn_segment_clear(in_basin, [10.05, 10.25], true, false, 0.6),
            "a pin in water is no berth: the dock wall it crosses is a mole");
    }

    #[test]
    fn corridor_water_is_not_land_but_leaving_the_corridor_is() {
        let block = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[20.0,20.0],[21.0,20.0],[21.0,21.0],[20.0,21.0],[20.0,20.0]]]}}]}"#;
        let river = r#"{"features":[{"properties":{"name":"river","halfWidthKm":0.3},
            "geometry":{"type":"LineString","coordinates":[[19.9,20.5],[20.5,20.5]]}}]}"#;
        let c = fixture("land_runs_corridor", block, Some(river));
        assert!(c.segment_clear([19.9, 20.5], [20.45, 20.5]), "up the river");
        let runs = c.land_runs([19.9, 20.5], [20.8, 20.5]);
        assert_eq!(runs.len(), 1, "{runs:?}");
        assert!(runs[0].0 > 0.6 && runs[0].1 == 1.0, "land starts past the corridor head: {runs:?}");
        assert!(!c.segment_clear([20.2, 20.5], [20.2, 20.9]), "leaving the corridor sideways");
    }

    #[test]
    fn edges_and_drawn_lines_keep_to_the_centreline() {
        let block = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[20.0,20.0],[21.0,20.0],[21.0,21.0],[20.0,21.0],[20.0,20.0]]]}}]}"#;
        let river = r#"{"features":[{"properties":{"name":"river","halfWidthKm":0.3},
            "geometry":{"type":"LineString","coordinates":[[19.9,20.5],[20.5,20.5]]}}]}"#;
        let c = fixture("land_runs_slack", block, Some(river));
        let off = |km: f64| 20.5 + km / 111.0;
        assert!(c.in_corridor(20.2, off(1.2)), "the carved raster reaches 1.4km out");
        assert!(c.segment_clear([20.1, off(0.1)], [20.3, off(0.1)]), "an edge 0.1km off the centreline");
        assert!(!c.segment_clear([20.1, off(0.3)], [20.3, off(0.3)]), "an edge inside the declared width but off the centreline");
        assert!(!c.drawn_segment_clear([20.1, off(0.5)], [20.3, off(0.5)], false, false, 0.0),
            "a drawn line keeps to the declared 0.3km");
    }

    #[test]
    fn land_runs_handle_unwrapped_longitudes() {
        let fiji = r#"{"features":[{"geometry":{"type":"Polygon","coordinates":
            [[[-179.9,-17.0],[-179.8,-17.0],[-179.8,-16.0],[-179.9,-16.0],[-179.9,-17.0]]]}}]}"#;
        let c = fixture("land_runs_wrap", fiji, None);
        assert!(!c.segment_clear([179.5, -16.5], [180.5, -16.5]), "crosses the island over the seam");
        assert!(!c.segment_clear([-180.5, -16.5], [-179.5, -16.5]));
        assert!(c.segment_clear([179.5, -16.5], [180.05, -16.5]), "stops short of it");
    }

    #[test]
    fn island_feature_detected_only_for_small_rings() {
        // A small island (~0.1°) near (10,10) and a large landmass (~6°) near (50,0).
        let geo = r#"{"features":[
            {"geometry":{"type":"Polygon","coordinates":[[[10.0,10.0],[10.1,10.0],[10.1,10.1],[10.0,10.1],[10.0,10.0]]]}},
            {"geometry":{"type":"Polygon","coordinates":[[[50.0,0.0],[56.0,0.0],[56.0,6.0],[50.0,6.0],[50.0,0.0]]]}}
        ]}"#;
        let p = temp_file("land_test_islands.geojson.json", geo);
        let c = LandClassifier::load(&p).unwrap();

        // Cell over the small island → island feature present.
        assert!(c.has_island_feature(9.5, 9.5, 10.5, 10.5, 1.0),
            "small island ring must be detected");
        // Cell over the large landmass → ring too big to count as an island.
        assert!(!c.has_island_feature(49.0, -1.0, 57.0, 7.0, 1.0),
            "large continental ring must NOT trip the island detector");
        // Open ocean far from any land → nothing.
        assert!(!c.has_island_feature(-30.0, -30.0, -29.0, -29.0, 1.0),
            "open ocean must have no island feature");
    }


    fn classifier() -> LandClassifier {
        let dir = std::env::var("SEA_ROUTER_DATA").unwrap_or_else(|_| "../data".into());
        LandClassifier::load(&format!("{}/osm_land_simplified.geojson.json", dir))
            .expect("land data not found")
    }

    /// Guards the continental ray cast. Before it existed every one of these
    /// fell back to the 0.02° (~2.2km) raster, which seals the Bosphorus and
    /// the fjords shut and pushes coastlines seaward.
    #[test]
    #[ignore = "needs the land polygon file; run with --ignored"]
    fn is_land_precise_matches_known_geography() {
        let c = classifier();
        // (name, lon, lat, is_land)
        let cases: &[(&str, f64, f64, bool)] = &[
            ("Bosphorus mid-channel",    29.0554,  41.1000, false),
            ("Sea of Marmara",           28.5000,  40.7000, false),
            ("Dardanelles",              26.4870,  40.2300, false),
            ("Geirangerfjord",            6.9000,  62.1000, false),
            ("Puget Sound",            -122.4000,  47.6200, false),
            ("Open Atlantic",           -40.0000,  35.0000, false),
            ("Mid Pacific",            -140.0000,  10.0000, false),
            ("Sahara",                    2.0000,  25.0000, true),
            ("Siberia",                  90.0000,  62.0000, true),
            ("Kansas",                  -98.0000,  38.5000, true),
            ("Amazon rainforest",       -63.0000,  -5.0000, true),
            ("Anatolia",                 33.0000,  39.0000, true),
        ];
        let wrong: Vec<&str> = cases
            .iter()
            .filter(|(_, lon, lat, want)| c.is_land_precise(*lon, *lat) != *want)
            .map(|(n, _, _, _)| *n)
            .collect();
        assert!(wrong.is_empty(), "is_land_precise wrong at: {:?}", wrong);
    }

    /// Multi-leg routes unwrap longitude past ±180 to stay continuous, so LOS
    /// asks about bboxes like Australia at -210°. Unwrapped that is empty
    /// space, and every shortcut across the continent passed the fast path.
    #[test]
    #[ignore = "needs the land polygon file; run with --ignored"]
    fn overlaps_land_wraps_longitude() {
        let c = classifier();
        assert!(c.overlaps_land(140.0, -30.0, 145.0, -25.0), "Australia");
        assert!(c.overlaps_land(-220.0, -30.0, -215.0, -25.0), "Australia, one wrap west");
        assert!(c.overlaps_land(-580.0, -30.0, -575.0, -25.0), "Australia, two wraps west");
        assert!(c.overlaps_land(500.0, -30.0, 505.0, -25.0), "Australia, one wrap east");
        assert!(c.overlaps_land(175.0, -19.0, 182.0, -16.0), "Fiji, straddling 180");
        for lon in [-170.0, -140.0, -40.0, 60.0, 150.0] {
            let planar = c.overlaps_land(lon, -31.0, lon + 1.0, -30.0);
            assert_eq!(c.overlaps_land(lon - 360.0, -31.0, lon - 359.0, -30.0), planar, "lon {lon}");
            assert_eq!(c.overlaps_land(lon + 720.0, -31.0, lon + 721.0, -30.0), planar, "lon {lon}");
        }
    }

    /// The raster is what `classify_cell` and the smoothing hot paths use, so
    /// its blind spot is worth pinning: it cannot see water narrower than a
    /// couple of km. This documents the gap the graph still has.
    #[test]
    #[ignore = "needs the land polygon file; run with --ignored"]
    fn raster_cannot_see_the_bosphorus() {
        let c = classifier();
        assert!(
            c.is_land(29.0554, 41.1000),
            "raster unexpectedly resolves the Bosphorus — if the land data or \
             RASTER_CELL changed, the quadtree may now form nodes there and \
             this test should be replaced"
        );
        assert!(!c.is_land_precise(29.0554, 41.1000), "exact geometry has the channel");
    }
}
