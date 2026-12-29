//! Where cruise ships actually sail, as a cost field. `scripts/ais_traffic.py`
//! writes how many distinct ships crossed each 0.025° cell; the graph builder
//! makes an edge cheaper the more traffic lies along it. A route then keeps
//! to the crossings and offshore lanes the fleet uses, even where no traced
//! AIS lane runs (`lanes.rs`), instead of hugging the shortest coast.
use std::io::Read;

/// File the graph builder reads, next to the land data.
pub const TRAFFIC_FILE: &str = "ais-traffic.bin.gz";
const MAGIC: &[u8; 8] = b"MRLNTRF1";

/// Ships at or below which a cell counts as no traffic: one ship is a habit.
const QUIET_SHIPS: f64 = 2.0;
/// Ships at or above which a cell counts as full traffic.
const BUSY_SHIPS: f64 = 40.0;
/// What full traffic takes off an edge's cost: a km the fleet sails costs
/// this much less than a km nobody does.
pub const TRAFFIC_DISCOUNT: f64 = 0.25;

pub struct Traffic {
    res: f64,
    cols: u64,
    /// Cell ids in ascending order, and the ships that crossed each. The server
    /// keeps the grid in memory; this takes 5 bytes a cell.
    cells: Vec<u32>,
    ships: Vec<u8>,
}

impl Traffic {
    /// Load the grid; a missing file means no traffic field.
    pub fn load(path: &str) -> Result<Option<Self>, Box<dyn std::error::Error>> {
        if !std::path::Path::new(path).exists() {
            return Ok(None);
        }
        let mut raw = Vec::new();
        flate2::read::GzDecoder::new(std::fs::File::open(path)?).read_to_end(&mut raw)?;
        Self::parse(&raw).map(Some)
    }

    fn parse(raw: &[u8]) -> Result<Self, Box<dyn std::error::Error>> {
        if raw.len() < 20 || &raw[..8] != MAGIC {
            return Err("not an ais-traffic file".into());
        }
        let res = f64::from_le_bytes(raw[8..16].try_into()?);
        let n = u32::from_le_bytes(raw[16..20].try_into()?) as usize;
        let ids = &raw[20..];
        if ids.len() != n * 5 {
            return Err("ais-traffic file is truncated".into());
        }
        let (cells, counts) = ids.split_at(n * 4);
        let cells: Vec<u32> = cells.chunks_exact(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
        if !cells.is_sorted() {
            return Err("ais-traffic cells are out of order".into());
        }
        Ok(Self { res, cols: (360.0 / res).round() as u64, cells, ships: counts.to_vec() })
    }

    /// Distinct ships that crossed the cell holding `p`.
    pub fn ships(&self, p: [f64; 2]) -> u8 {
        let mut lon = p[0];
        while lon >= 180.0 { lon -= 360.0; }
        while lon < -180.0 { lon += 360.0; }
        let row = ((p[1] + 90.0) / self.res).floor();
        let col = ((lon + 180.0) / self.res).floor();
        if row < 0.0 || col < 0.0 {
            return 0;
        }
        let id = row as u64 * self.cols + col as u64;
        u32::try_from(id)
            .ok()
            .and_then(|id| self.cells.binary_search(&id).ok())
            .map_or(0, |i| self.ships[i])
    }

    /// 0 for quiet water, rising on a log scale to 1 where `BUSY_SHIPS` sailed.
    pub fn strength(&self, p: [f64; 2]) -> f64 {
        strength(self.ships(p))
    }

    /// Cost factor for an edge from `a` to `b`: the mean traffic of its ends
    /// and middle, so a long open-water edge is judged on more than one cell.
    pub fn edge_factor(&self, a: [f64; 2], b: [f64; 2]) -> f64 {
        let mid = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0];
        let s = (self.strength(a) + self.strength(mid) + self.strength(b)) / 3.0;
        1.0 - TRAFFIC_DISCOUNT * s
    }

    pub fn len(&self) -> usize {
        self.cells.len()
    }
}

fn strength(ships: u8) -> f64 {
    let n = ships as f64;
    if n <= QUIET_SHIPS {
        return 0.0;
    }
    ((n / QUIET_SHIPS).ln() / (BUSY_SHIPS / QUIET_SHIPS).ln()).clamp(0.0, 1.0)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn grid(cells: &[(u32, u8)]) -> Traffic {
        let mut raw = MAGIC.to_vec();
        raw.extend(0.025f64.to_le_bytes());
        raw.extend((cells.len() as u32).to_le_bytes());
        for (c, _) in cells { raw.extend(c.to_le_bytes()); }
        for (_, s) in cells { raw.push(*s); }
        Traffic::parse(&raw).unwrap()
    }

    #[test]
    fn busy_water_costs_less_than_quiet_water() {
        let cols = 14400u32;
        // The cell holding (0.01, 0.01) and its east neighbour.
        let here = (90.0f64 / 0.025) as u32 * cols + (180.0f64 / 0.025) as u32;
        let t = grid(&[(here, 60), (here + 1, 2)]);
        assert_eq!(t.ships([0.01, 0.01]), 60);
        assert_eq!(t.ships([0.03, 0.01]), 2);
        assert_eq!(t.ships([5.0, 5.0]), 0);
        assert!((t.strength([0.01, 0.01]) - 1.0).abs() < 1e-9, "busy water is full strength");
        assert_eq!(t.strength([0.03, 0.01]), 0.0, "two ships are no traffic");
        let busy = t.edge_factor([0.005, 0.01], [0.02, 0.01]);
        let quiet = t.edge_factor([5.0, 5.0], [5.01, 5.0]);
        assert!((quiet - 1.0).abs() < 1e-9);
        assert!(busy < quiet && busy >= 1.0 - TRAFFIC_DISCOUNT, "{busy}");
    }

    #[test]
    fn a_file_with_cells_out_of_order_is_refused() {
        let mut raw = MAGIC.to_vec();
        raw.extend(0.025f64.to_le_bytes());
        raw.extend(2u32.to_le_bytes());
        for cell in [9u32, 4] { raw.extend(cell.to_le_bytes()); }
        raw.extend([1u8, 1]);
        assert!(Traffic::parse(&raw).is_err());
    }

    #[test]
    fn strength_rises_with_ships() {
        assert!(strength(3) > 0.0 && strength(3) < strength(10) && strength(10) < strength(40));
        assert_eq!(strength(200), 1.0);
    }
}
