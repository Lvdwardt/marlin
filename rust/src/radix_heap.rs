/// Monotone min-priority queue over non-negative `f64` keys (a radix heap).
/// Keys are bucketed by the highest bit in which they differ from the last
/// key popped, so push is O(1) and pop is amortised O(log of the key range).
/// A key below the last one popped is treated as equal to it.
pub struct RadixHeap {
    buckets: Vec<Vec<(u64, u32)>>,
    last: u64,
    len: usize,
}

const BUCKETS: usize = 65;

#[inline]
fn bucket_of(key: u64, last: u64) -> usize {
    (64 - (key ^ last).leading_zeros()) as usize
}

impl Default for RadixHeap {
    fn default() -> Self {
        Self::new()
    }
}

impl RadixHeap {
    pub fn new() -> Self {
        RadixHeap { buckets: (0..BUCKETS).map(|_| Vec::new()).collect(), last: 0, len: 0 }
    }

    /// Empty the queue and restart it at key 0, keeping the allocations.
    pub fn clear(&mut self) {
        for b in &mut self.buckets {
            b.clear();
        }
        self.last = 0;
        self.len = 0;
    }

    #[inline]
    pub fn push(&mut self, key: f64, value: u32) {
        let k = key.to_bits().max(self.last);
        self.buckets[bucket_of(k, self.last)].push((k, value));
        self.len += 1;
    }

    /// Remove and return the entry with the smallest key.
    #[inline]
    pub fn pop(&mut self) -> Option<(f64, u32)> {
        if self.len == 0 {
            return None;
        }
        if self.buckets[0].is_empty() {
            let i = (1..BUCKETS).find(|&i| !self.buckets[i].is_empty())?;
            let min = self.buckets[i].iter().map(|e| e.0).min()?;
            self.last = min;
            let moved = std::mem::take(&mut self.buckets[i]);
            for &(k, v) in &moved {
                self.buckets[bucket_of(k, min)].push((k, v));
            }
            let mut moved = moved;
            moved.clear();
            if self.buckets[i].is_empty() {
                self.buckets[i] = moved;
            }
        }
        self.len -= 1;
        self.buckets[0].pop().map(|(k, v)| (f64::from_bits(k), v))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pops_in_key_order() {
        let mut h = RadixHeap::new();
        let keys = [5.5, 0.25, 1e6, 3.0, 3.0, 0.0, 42.0, 7.125, 1e-3];
        for (i, &k) in keys.iter().enumerate() {
            h.push(k, i as u32);
        }
        let mut out = Vec::new();
        while let Some((k, _)) = h.pop() {
            if k == 3.0 && !out.contains(&3.0) {
                h.push(3.5, 99);
            }
            out.push(k);
        }
        let mut want = keys.to_vec();
        want.push(3.5);
        want.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(out, want);
    }

    #[test]
    fn a_key_below_the_last_pop_comes_out_next() {
        let mut h = RadixHeap::new();
        h.push(10.0, 1);
        h.push(20.0, 2);
        assert_eq!(h.pop(), Some((10.0, 1)));
        h.push(9.999, 3);
        assert_eq!(h.pop(), Some((10.0, 3)));
        assert_eq!(h.pop(), Some((20.0, 2)));
        assert_eq!(h.pop(), None);
    }
}
