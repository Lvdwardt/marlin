//! Takes needless kinks out of a route line.
//!
//! The search has no notion of steering: every edge is priced on its own, so a
//! route zigzags wherever two lanes, or a lane and the open-water cells beside
//! it, lie a few kilometres apart. It rides one lane past the point where a
//! ship would leave it and then drops across to the next. Line of sight cannot
//! repair that, since it may not pass more than `los::LANE_KEEP_KM` from a lane
//! node.
//!
//! This looks for stretches that swing to both sides of a straight course, and
//! replaces one by a straight line when that line keeps well clear of land and
//! cruise ships sail it more than the stretch it replaces. The traffic grid
//! also stands in for depth: Marlin has no soundings, but a cell several cruise
//! ships crossed is deep enough. A real bend stays on one side of the straight
//! course and is left alone, and so is everything near a coast. Measured
//! against real voyages, cutting those moved lines off the ships' tracks.

use crate::land::LandClassifier;
use crate::traffic::Traffic;
use std::collections::HashMap;

/// Longest stretch one straight line may replace.
const MAX_STRETCH_KM: f64 = 40.0;
/// Degrees of turning a straight line has to save.
const MIN_SAVED_DEG: f64 = 60.0;
/// How far the replaced stretch may lie from the straight line.
const MAX_OFFSET_KM: f64 = 4.0;
/// How far the replaced stretch has to swing out on each side of it.
const MIN_SWING_KM: f64 = 0.7;
/// Water the straight line needs on each side, looked at every
/// `CLEARANCE_STEP_KM`.
const CLEARANCE_KM: f64 = 4.0;
const CLEARANCE_STEP_KM: f64 = 0.5;
/// Cruise ships that must have crossed every cell under the straight line.
const MIN_SHIPS: u8 = 3;
/// How much busier than the stretch it replaces the straight line's water has
/// to be, on the 0 to 1 scale of `Traffic::strength`. No ship sails a kink of
/// `BIG_KINK_DEG`, so there a straight line needs less proof.
const MIN_TRAFFIC_GAIN: f64 = 0.03;
const MIN_TRAFFIC_GAIN_BIG_KINK: f64 = 0.003;
const BIG_KINK_DEG: f64 = 150.0;
/// The berth and the harbour mouth are left as they are.
const PORT_KM: f64 = 3.0;
/// How far apart the points are where a straight line may start or end.
const STEP_KM: f64 = 2.0;
/// Turns below this are part of a gentle course change.
const KINK_DEG: f64 = 12.0;
/// How far from a kink a straight line may start or end.
const REACH_KM: f64 = 12.0;
/// Degrees of saved turning a kilometre of straight line has to be worth, so
/// the shortest line that removes a kink wins.
const DEG_PER_KM: f64 = 1.0;
/// Degrees of saved turning full traffic instead of none is worth, so of two
/// lines that remove a kink the busier one wins.
const DEG_PER_TRAFFIC: f64 = 1500.0;
/// Failed tries allowed per `BUCKET_KM` of start and end before moving on.
const TRIES: u8 = 6;
const BUCKET_KM: f64 = 5.0;
/// How closely traffic is read: first on a fixed number of stretches of every
/// candidate to rank them, then every kilometre to decide.
const SCORE_SAMPLES: usize = 12;
const TRAFFIC_STEP_KM: f64 = 1.0;
const KM_PER_DEG: f64 = 111.195;

/// A point on the line where a straight line may start or end.
struct Stop {
    p: [f64; 2],
    /// The vertex of the path at or before this point.
    vertex: usize,
    /// The same place on a plane, in km.
    at: [f64; 2],
    /// Km from the start of the line.
    along: f64,
}

struct Cut {
    from: usize,
    to: usize,
    /// Degrees of turning it saves.
    saved: f64,
    score: f64,
}

/// `path` without its needless kinks: the best straight lines first, none
/// overlapping another.
pub fn straighten(path: Vec<[f64; 2]>, classifier: &LandClassifier, traffic: &Traffic) -> Vec<[f64; 2]> {
    let stops = stops_along(&path);
    let mut cuts = candidate_cuts(&stops, traffic);
    cuts.sort_by(|a, b| b.score.total_cmp(&a.score));

    let mut taken: Vec<(usize, usize)> = Vec::new();
    let mut tries: HashMap<(u32, u32), u8> = HashMap::new();
    for cut in cuts {
        if taken.iter().any(|&(from, to)| cut.from < to && cut.to > from) {
            continue;
        }
        let (a, b) = (&stops[cut.from], &stops[cut.to]);
        let tried = tries.entry(((a.along / BUCKET_KM) as u32, (b.along / BUCKET_KM) as u32)).or_insert(0);
        if *tried >= TRIES {
            continue;
        }
        *tried += 1;
        let stretch = &stops[cut.from..=cut.to];
        let gain = if cut.saved >= BIG_KINK_DEG { MIN_TRAFFIC_GAIN_BIG_KINK } else { MIN_TRAFFIC_GAIN };
        if swings_both_ways(stretch) && sailed_more(stretch, gain, traffic) && clear_water(a, b, classifier) {
            taken.push((cut.from, cut.to));
        }
    }
    if taken.is_empty() {
        return path;
    }
    taken.sort_unstable();
    replace(&path, &stops, &taken)
}

/// Every straight line between two stops near a kink that saves enough turning.
fn candidate_cuts(stops: &[Stop], traffic: &Traffic) -> Vec<Cut> {
    let n = stops.len();
    if n < 4 {
        return Vec::new();
    }
    let turns: Vec<f64> = (0..n)
        .map(|i| {
            if i == 0 || i == n - 1 {
                0.0
            } else {
                turn_deg(sub(stops[i].at, stops[i - 1].at), sub(stops[i + 1].at, stops[i].at))
            }
        })
        .collect();
    if turns.iter().filter(|t| **t >= KINK_DEG).count() < 2 {
        return Vec::new();
    }
    let turned = running_sum(turns.iter().copied());
    let busy: Vec<f64> = stops.iter().map(|s| traffic.strength(s.p)).collect();
    let sailed = running_sum((1..n).map(|i| (busy[i - 1] + busy[i]) / 2.0 * (stops[i].along - stops[i - 1].along)));
    let length = stops[n - 1].along;
    let mut near = vec![false; n];
    for (k, _) in turns.iter().enumerate().filter(|(_, t)| **t >= KINK_DEG) {
        let lo = stops.partition_point(|s| s.along < stops[k].along - REACH_KM);
        let hi = stops.partition_point(|s| s.along < stops[k].along + REACH_KM);
        near[lo..hi].fill(true);
    }
    let usable = |i: usize| near[i] && stops[i].along >= PORT_KM && stops[i].along <= length - PORT_KM;

    let mut cuts = Vec::new();
    for i in (1..n - 1).filter(|&i| usable(i)) {
        for j in i + 2..n - 1 {
            if stops[j].along - stops[i].along > MAX_STRETCH_KM {
                break;
            }
            if !usable(j) || turned[j] - turned[i + 1] < MIN_SAVED_DEG {
                continue;
            }
            let chord = sub(stops[j].at, stops[i].at);
            let km = norm(chord);
            if km < 0.5 {
                continue;
            }
            let left = turn_deg(sub(stops[i].at, stops[i - 1].at), chord)
                + turn_deg(chord, sub(stops[j + 1].at, stops[j].at));
            let saved = turned[j + 1] - turned[i] - left;
            if saved >= MIN_SAVED_DEG {
                let old = (sailed[j] - sailed[i]) / (stops[j].along - stops[i].along);
                let new = mean_strength(&split(stops[i].p, stops[j].p, SCORE_SAMPLES), traffic);
                let score = saved - DEG_PER_KM * km + DEG_PER_TRAFFIC * (new - old);
                cuts.push(Cut { from: i, to: j, saved, score });
            }
        }
    }
    cuts
}

/// The vertices of `path` and points at most `STEP_KM` apart between them.
fn stops_along(path: &[[f64; 2]]) -> Vec<Stop> {
    let mut stops: Vec<Stop> = Vec::with_capacity(path.len() * 2);
    let mut push = |p: [f64; 2], vertex: usize| {
        let (at, along) = match stops.last() {
            None => ([0.0, 0.0], 0.0),
            Some(last) => {
                let step = plane_km(last.p, p);
                ([last.at[0] + step[0], last.at[1] + step[1]], last.along + norm(step))
            }
        };
        stops.push(Stop { p, vertex, at, along });
    };
    for (v, w) in path.windows(2).enumerate() {
        let steps = (norm(plane_km(w[0], w[1])) / STEP_KM).ceil().max(1.0) as usize;
        for k in 0..steps {
            push(lerp(w[0], w[1], k as f64 / steps as f64), v);
        }
    }
    if let Some(&last) = path.last() {
        push(last, path.len() - 1);
    }
    stops
}

/// True when `stretch` lies on both sides of the straight line between its
/// ends, and nowhere too far from it.
fn swings_both_ways(stretch: &[Stop]) -> bool {
    let (a, b) = (stretch[0].at, stretch[stretch.len() - 1].at);
    let d = sub(b, a);
    let len = norm(d);
    let (mut left, mut right) = (0.0_f64, 0.0_f64);
    for s in stretch {
        let w = sub(s.at, a);
        let off = (d[0] * w[1] - d[1] * w[0]) / len;
        left = left.max(off);
        right = right.max(-off);
    }
    left.min(right) >= MIN_SWING_KM && left.max(right) <= MAX_OFFSET_KM
}

/// True when cruise ships sail all along the straight line, and its traffic is
/// at least `gain` stronger than on the stretch it replaces.
fn sailed_more(stretch: &[Stop], gain: f64, traffic: &Traffic) -> bool {
    let line = samples(stretch[0].p, stretch[stretch.len() - 1].p);
    if line.iter().any(|&p| traffic.ships(p) < MIN_SHIPS) {
        return false;
    }
    let old: Vec<[f64; 2]> = stretch.windows(2).flat_map(|w| samples(w[0].p, w[1].p)).collect();
    mean_strength(&line, traffic) >= mean_strength(&old, traffic) + gain
}

fn mean_strength(points: &[[f64; 2]], traffic: &Traffic) -> f64 {
    points.iter().map(|&p| traffic.strength(p)).sum::<f64>() / points.len() as f64
}

/// True when the straight line from `a` to `b` and its parallels up to
/// `CLEARANCE_KM` on each side stay off land.
fn clear_water(a: &Stop, b: &Stop, classifier: &LandClassifier) -> bool {
    let d = sub(b.at, a.at);
    let len = norm(d);
    let k = ((a.p[1] + b.p[1]) / 2.0).to_radians().cos();
    let side = [-d[1] / len / k / KM_PER_DEG, d[0] / len / KM_PER_DEG];
    let lines = (CLEARANCE_KM / CLEARANCE_STEP_KM).round() as i32;
    (-lines..=lines).all(|i| {
        let km = f64::from(i) * CLEARANCE_STEP_KM;
        let shift = |p: [f64; 2]| [p[0] + side[0] * km, p[1] + side[1] * km];
        classifier.drawn_segment_clear(shift(a.p), shift(b.p), false, false, 0.0)
    })
}

/// `path` with a straight line in place of each stretch in `cuts`, which are in
/// order and do not overlap.
fn replace(path: &[[f64; 2]], stops: &[Stop], cuts: &[(usize, usize)]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(path.len() + 2 * cuts.len());
    let mut next = 0;
    for &(from, to) in cuts {
        let (a, b) = (&stops[from], &stops[to]);
        if a.vertex >= next {
            out.extend_from_slice(&path[next..=a.vertex]);
        }
        for p in [a.p, b.p] {
            if out.last() != Some(&p) {
                out.push(p);
            }
        }
        next = b.vertex + 1;
    }
    out.extend_from_slice(&path[next..]);
    out
}

fn running_sum(values: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut out = vec![0.0];
    let mut total = 0.0;
    for v in values {
        total += v;
        out.push(total);
    }
    out
}

/// Points at most `TRAFFIC_STEP_KM` apart from `a` to `b`, both included.
fn samples(a: [f64; 2], b: [f64; 2]) -> Vec<[f64; 2]> {
    split(a, b, (norm(plane_km(a, b)) / TRAFFIC_STEP_KM).ceil().max(1.0) as usize)
}

fn split(a: [f64; 2], b: [f64; 2], pieces: usize) -> Vec<[f64; 2]> {
    (0..=pieces).map(|i| lerp(a, b, i as f64 / pieces as f64)).collect()
}

/// From `a` to `b` in km east and north. Longitudes are continuous
/// (`router::unwrap_lons`).
fn plane_km(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let k = ((a[1] + b[1]) / 2.0).to_radians().cos();
    [(b[0] - a[0]) * k * KM_PER_DEG, (b[1] - a[1]) * KM_PER_DEG]
}

fn turn_deg(u: [f64; 2], v: [f64; 2]) -> f64 {
    (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]).to_degrees().abs()
}

fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn norm(v: [f64; 2]) -> f64 {
    v[0].hypot(v[1])
}

fn lerp(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::traffic::tests::grid;
    use std::collections::BTreeMap;

    const CELL: f64 = 0.025;
    /// The middle of the first row of cells north of the equator.
    const Y: f64 = 0.0125;

    /// Paints `ships` on every cell of the rows `south..=north`, counted from
    /// the equator, between two longitudes. Later bands overwrite earlier ones.
    fn sailed(bands: &[(f64, f64, i32, i32, u8)]) -> Traffic {
        let mut cells: BTreeMap<u32, u8> = BTreeMap::new();
        for &(west, east, south, north, ships) in bands {
            let col = |lon: f64| ((lon + 180.0) / CELL).floor() as u32;
            for row in south..=north {
                for c in col(west)..=col(east) {
                    cells.insert((3600 + row) as u32 * 14400 + c, ships);
                }
            }
        }
        grid(&cells.into_iter().collect::<Vec<_>>())
    }

    /// A lane along `Y` with fewer ships beside it.
    fn lane() -> Traffic {
        sailed(&[(-0.1, 1.5, -8, 8, 30), (-0.1, 1.5, 0, 0, 40)])
    }

    /// Land in one square `size` degrees wide, its south-west corner at `at`.
    fn island(name: &str, at: [f64; 2], size: f64) -> LandClassifier {
        let ([w, s], [e, n]) = (at, [at[0] + size, at[1] + size]);
        let land = format!(
            r#"{{"features":[{{"geometry":{{"type":"Polygon","coordinates":[[[{w},{s}],[{e},{s}],[{e},{n}],[{w},{n}],[{w},{s}]]]}}}}]}}"#
        );
        let dir = std::env::temp_dir().join(format!("straighten_{name}"));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("land.geojson.json");
        std::fs::write(&file, land).unwrap();
        let _ = std::fs::remove_file(dir.join("land.geojson.json.raster"));
        LandClassifier::load(file.to_str().unwrap()).unwrap()
    }

    fn open_sea(name: &str) -> LandClassifier {
        island(name, [40.0, 40.0], 1.0)
    }

    fn total_turn(path: &[[f64; 2]]) -> f64 {
        path.windows(3).map(|w| turn_deg(plane_km(w[0], w[1]), plane_km(w[1], w[2]))).sum()
    }

    /// East along the lane, 2.8 km off it to the north, 2.8 km to the south,
    /// and on.
    fn zigzag() -> Vec<[f64; 2]> {
        vec![[0.0, Y], [0.5, Y], [0.56, Y + 0.025], [0.64, Y - 0.025], [0.7, Y], [1.2, Y]]
    }

    #[test]
    fn a_zigzag_beside_a_lane_becomes_straight() {
        let before = zigzag();
        let after = straighten(before.clone(), &open_sea("zigzag"), &lane());
        assert!(total_turn(&before) > 150.0 && total_turn(&after) < 30.0, "{after:?}");
        assert!(after.iter().all(|p| (p[1] - Y).abs() < 0.01), "{after:?}");
        assert_eq!((after[0], after[after.len() - 1]), (before[0], before[5]));
    }

    #[test]
    fn a_bend_to_one_side_stays() {
        let bend = vec![[0.0, Y], [0.5, Y], [0.56, Y + 0.03], [0.64, Y + 0.03], [0.7, Y], [1.2, Y]];
        assert_eq!(straighten(bend.clone(), &open_sea("bend"), &lane()), bend);
    }

    #[test]
    fn a_zigzag_near_land_stays() {
        let islet = island("islet", [0.59, Y + 0.02], 0.01);
        assert_eq!(straighten(zigzag(), &islet, &lane()), zigzag());
    }

    #[test]
    fn a_zigzag_around_water_nobody_sails_stays() {
        let shoal = sailed(&[(-0.1, 1.5, -8, 8, 30), (-0.1, 1.5, 0, 0, 40), (0.59, 0.61, 0, 0, 2)]);
        assert_eq!(straighten(zigzag(), &open_sea("shoal"), &shoal), zigzag());
    }

    #[test]
    fn a_zigzag_the_fleet_sails_stays() {
        let fairway = sailed(&[(-0.1, 1.5, -8, 8, 40), (0.5, 0.7, 0, 0, 10)]);
        assert_eq!(straighten(zigzag(), &open_sea("fairway"), &fairway), zigzag());
    }

    #[test]
    fn a_small_zigzag_needs_clearly_busier_water() {
        let small = vec![[0.0, Y], [0.5, Y], [0.56, Y + 0.02], [0.64, Y - 0.02], [0.7, Y], [1.2, Y]];
        let beside = |ships: u8| sailed(&[(-0.1, 1.5, -8, 8, ships), (-0.1, 1.5, 0, 0, 40)]);
        let sea = open_sea("small");
        assert_eq!(straighten(small.clone(), &sea, &beside(38)), small);
        assert!(total_turn(&straighten(small, &sea, &beside(10))) < 40.0);
    }

    #[test]
    fn a_kink_at_the_berth_stays() {
        let berth = vec![[0.0, Y], [0.008, Y + 0.008], [0.016, Y - 0.008], [0.024, Y], [1.2, Y]];
        assert_eq!(straighten(berth.clone(), &open_sea("berth"), &lane()), berth);
    }

    #[test]
    fn two_zigzags_are_both_straightened() {
        let mut path = zigzag();
        path.pop();
        path.extend(zigzag()[1..].iter().map(|p| [p[0] + 0.6, p[1]]));
        let traffic = sailed(&[(-0.1, 2.0, -8, 8, 30), (-0.1, 2.0, 0, 0, 40)]);
        let after = straighten(path, &open_sea("two"), &traffic);
        assert!(total_turn(&after) < 60.0, "{after:?}");
        assert!(after.windows(2).all(|w| w[0][0] < w[1][0]), "points in order: {after:?}");
    }

    #[test]
    fn short_and_straight_lines_are_untouched() {
        let sea = open_sea("straight");
        for path in [vec![], vec![[0.0, Y]], vec![[0.0, Y], [1.2, Y]], vec![[0.0, Y], [0.6, Y + 0.05], [1.2, Y]]] {
            assert_eq!(straighten(path.clone(), &sea, &lane()), path);
        }
    }

    /// Stockholm to Tallinn off Osmussaar: the search leaves the lane to
    /// Helsinki too late and drops 5 km south onto the one to Tallinn. The
    /// fleet's traffic there rises from about 15 ships to 45 going east and is
    /// thinnest under the hook.
    #[test]
    fn the_hook_west_of_tallinn_goes() {
        let line = vec![
            [22.5, 59.44], [23.126, 59.478], [23.206, 59.49], [23.51, 59.518], [23.554, 59.518], [23.574, 59.474],
            [23.758, 59.4804], [23.786, 59.478], [23.878, 59.486], [23.986, 59.486], [24.006, 59.49], [24.446, 59.494],
        ];
        let row = |lat: f64| (lat / CELL).floor() as i32;
        let traffic = sailed(&[
            (22.4, 24.6, row(59.3), row(59.7), 15),
            (23.3, 24.6, row(59.476), row(59.51), 30),
        ]);
        let after = straighten(line.clone(), &open_sea("hook"), &traffic);
        assert!(total_turn(&line) - total_turn(&after) > 100.0, "{after:?}");
        assert!(!after.contains(&[23.554, 59.518]) && !after.contains(&[23.574, 59.474]), "{after:?}");
    }
}
