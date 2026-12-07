// Q3 sub-measurement: marginal cost of the second (difference) key.
// Measures an FxMap insert versus a Vec push at the pair-graph sizes used by
// the p31 frontier (1,180,416 pairs; doubled table 2,360,832 entries).
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

#[derive(Default, Clone, Copy)]
struct FxHasher { hash: u64 }
const FX_SEED: u64 = 0x51_7c_c1_b7_27_22_0a_95;
impl FxHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(5) ^ word).wrapping_mul(FX_SEED);
    }
}
impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for chunk in bytes.chunks(8) {
            let mut word = 0u64;
            for (i, byte) in chunk.iter().enumerate() { word |= (*byte as u64) << (8 * i); }
            self.add(word);
        }
    }
    #[inline]
    fn write_u64(&mut self, value: u64) { self.add(value); }
    #[inline]
    fn finish(&self) -> u64 { self.hash }
}
type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

fn rng(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn time_map(keys: &[u64], cap: usize, rounds: usize) -> f64 {
    let mut best = f64::MAX;
    for _ in 0..rounds {
        let t = std::time::Instant::now();
        let mut m: FxMap<u64, u64> = FxMap::with_capacity_and_hasher(cap, Default::default());
        for &k in keys { m.insert(k, k); }
        let ns = t.elapsed().as_secs_f64() * 1e9;
        std::hint::black_box(&m);
        if ns < best { best = ns; }
    }
    best / keys.len() as f64
}

fn time_push(keys: &[u64], rounds: usize) -> f64 {
    let mut best = f64::MAX;
    for _ in 0..rounds {
        let t = std::time::Instant::now();
        let mut v: Vec<u64> = Vec::with_capacity(keys.len());
        for &k in keys { v.push(k); }
        let ns = t.elapsed().as_secs_f64() * 1e9;
        std::hint::black_box(&v);
        if ns < best { best = ns; }
    }
    best / keys.len() as f64
}

fn main() {
    let n = 1_180_416usize;
    let mut st = 0x1234_5678_9abc_def0u64;
    let keys: Vec<u64> = (0..n).map(|_| rng(&mut st) & ((1u64 << 31) - 1)).collect();
    let keys2: Vec<u64> = (0..2 * n).map(|_| rng(&mut st) & ((1u64 << 31) - 1)).collect();

    // warmup
    let _ = time_map(&keys, n, 1);
    let _ = time_push(&keys, 1);

    let ins1 = time_map(&keys, n, 5);
    let ins2 = time_map(&keys2, 2 * n, 5);
    let push1 = time_push(&keys, 5);

    println!("{{\"n\":{},\"insert_ns\":{:.3},\"insert_doubled_ns\":{:.3},\"push_ns\":{:.3}}}",
             n, ins1, ins2, push1);
    // r = (base per-pair cost + marginal second key) / base
    // base per-pair cost measured on the frontier: 25-34 ns; second key = insert + ~2 mults
    for base in [25.0f64, 30.0, 34.0] {
        let r = (base + ins2 + 2.0) / base;
        println!("base {:.0} ns/pair -> marginal {:.1} ns, r = {:.2}, end-to-end ratio sqrt(r/2) = {:.3}",
                 base, ins2 + 2.0, r, (r / 2.0).sqrt());
    }
}
