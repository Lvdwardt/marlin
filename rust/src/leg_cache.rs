use crate::server::RoutedPath;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// Recently routed legs, keyed by their exact endpoints and penalty. Site
/// traffic repeats the same itineraries, and a leg is a pure function of those
/// inputs. Bounded by the total number of points held.
pub struct LegCache {
    inner: Mutex<Inner>,
    max_points: usize,
}

struct Inner {
    legs: HashMap<[u64; 5], (Arc<RoutedPath>, u64)>,
    points: usize,
    clock: u64,
}

fn points(r: &RoutedPath) -> usize {
    r.raw.len() + r.los.len() + r.smoothed.len()
}

impl LegCache {
    pub fn new(max_points: usize) -> Self {
        LegCache { inner: Mutex::new(Inner { legs: HashMap::new(), points: 0, clock: 0 }), max_points }
    }

    /// The cached leg from `from` to `to`, or `route()`'s result, remembered.
    pub fn get_or_route(&self, from: [f64; 2], to: [f64; 2], penalty: f32, route: impl FnOnce() -> Option<RoutedPath>) -> Option<RoutedPath> {
        let key = [from[0].to_bits(), from[1].to_bits(), to[0].to_bits(), to[1].to_bits(), penalty.to_bits() as u64];
        {
            let mut inner = self.inner.lock().unwrap_or_else(|e| e.into_inner());
            inner.clock += 1;
            let now = inner.clock;
            if let Some((leg, used)) = inner.legs.get_mut(&key) {
                *used = now;
                return Some(RoutedPath::clone(leg));
            }
        }
        let leg = route()?;
        let size = points(&leg);
        if size <= self.max_points {
            let mut inner = self.inner.lock().unwrap_or_else(|e| e.into_inner());
            let now = inner.clock;
            if let Some((old, _)) = inner.legs.insert(key, (Arc::new(leg.clone()), now)) {
                inner.points -= points(&old);
            }
            inner.points += size;
            while inner.points > self.max_points {
                let Some(oldest) = inner.legs.iter().min_by_key(|(_, (_, used))| *used).map(|(k, _)| *k) else { break };
                if let Some((gone, _)) = inner.legs.remove(&oldest) {
                    inner.points -= points(&gone);
                }
            }
        }
        Some(leg)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leg(n: usize) -> RoutedPath {
        RoutedPath { raw: vec![[0.0, 0.0]; n], los: Vec::new(), smoothed: Vec::new(), distance_km: n as f64, nodes_explored: n }
    }

    #[test]
    fn repeats_come_from_the_cache_and_old_legs_make_room() {
        let cache = LegCache::new(10);
        let calls = std::cell::Cell::new(0);
        let get = |from: f64, n: usize| {
            cache.get_or_route([from, 0.0], [1.0, 1.0], 8.0, || {
                calls.set(calls.get() + 1);
                Some(leg(n))
            })
        };
        assert_eq!(get(0.0, 6).unwrap().distance_km, 6.0);
        assert_eq!(get(0.0, 99).unwrap().distance_km, 6.0);
        assert_eq!(calls.get(), 1);
        get(1.0, 4);
        get(2.0, 4);
        assert_eq!(calls.get(), 3);
        get(1.0, 4);
        assert_eq!(calls.get(), 3, "leg 1 was used most recently");
        get(0.0, 6);
        assert_eq!(calls.get(), 4, "leg 0 was evicted to fit leg 2");
    }
}
