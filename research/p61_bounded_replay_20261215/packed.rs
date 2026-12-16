// Deterministic codec control for sorted unsigned integers. No file or CLI input.
use std::ops::Range;

const BLOCK: usize = 512;

struct Run {
    l: usize,
    low: Vec<u64>,
    unary: Vec<u64>,
    used: usize,
    zeros: Vec<u64>, // cumulative through the end of each block, up to 2^32
}

fn zeros_after(previous: u64, block: &[u64], valid: usize) -> u64 {
    let ones: u64 = block.iter().map(|w| u64::from(w.count_ones())).sum();
    previous + (valid as u64 - ones)
}

impl Run {
    fn pack(q: usize, l: usize, keys: &[usize]) -> Self {
        assert!(q <= 32 && l <= 31 && q + l < usize::BITS as usize);
        assert!(q + 7 < usize::BITS as usize && keys.len() <= 2 * (1 << q));
        assert!(keys.is_sorted() && keys.iter().all(|&x| x < 1 << (q + l)));
        let used = (1 << q) + keys.len();
        let mut low = vec![0u64; (l * keys.len()).div_ceil(64)];
        let mut unary = vec![0u64; used.div_ceil(64)];
        for (i, &key) in keys.iter().enumerate() {
            // The i earlier items and all preceding bucket terminators
            // occur before this one. The remaining valid bits stay zero.
            let pos = i + (key >> l);
            unary[pos / 64] |= 1u64 << (pos % 64);
            if l != 0 {
                let x = (key & ((1 << l) - 1)) as u64;
                let (word, bit) = (i * l / 64, i * l % 64);
                low[word] |= x << bit;
                if bit + l > 64 {
                    low[word + 1] |= x >> (64 - bit);
                }
            }
        }
        let mut zeros = Vec::with_capacity(used.div_ceil(BLOCK));
        let mut n = 0;
        for (j, block) in unary.chunks(BLOCK / 64).enumerate() {
            let valid = (used - j * BLOCK).min(BLOCK);
            n = zeros_after(n, block, valid);
            zeros.push(n);
        }
        assert_eq!(n, 1 << q);
        Self { l, low, unary, used, zeros }
    }

    // Position of the zero-based k-th zero. Skip blocks without zeros.
    fn select_zero(&self, k: usize) -> usize {
        let block = self.zeros.partition_point(|&z| z <= k as u64);
        let before = if block == 0 { 0 } else { self.zeros[block - 1] as usize };
        let mut skip = k - before;
        let first = block * BLOCK;
        for pos in (first..(first + BLOCK).min(self.used)).step_by(64) {
            let valid = (self.used - pos).min(64);
            let mut zeros = !self.unary[pos / 64] & (u64::MAX >> (64 - valid));
            let count = zeros.count_ones() as usize;
            if skip < count {
                for _ in 0..skip {
                    zeros &= zeros - 1;
                }
                return pos + zeros.trailing_zeros() as usize;
            }
            skip -= count;
        }
        unreachable!("missing bucket terminator")
    }

    fn bucket(&self, b: usize) -> Range<usize> {
        let start = if b == 0 { 0 } else { self.select_zero(b - 1) - (b - 1) };
        start..self.select_zero(b) - b
    }

    fn suffix(&self, i: usize) -> usize {
        if self.l == 0 {
            return 0;
        }
        let (word, bit) = (i * self.l / 64, i * self.l % 64);
        let mut x = self.low[word] >> bit;
        if bit + self.l > 64 {
            x |= self.low[word + 1] << (64 - bit);
        }
        (x & ((1 << self.l) - 1)) as usize
    }

    fn bound(&self, mut r: Range<usize>, x: usize) -> usize {
        while r.start < r.end {
            let mid = r.start + (r.end - r.start) / 2;
            if self.suffix(mid) < x {
                r.start = mid + 1;
            } else {
                r.end = mid;
            }
        }
        r.start
    }

    fn equal_range(&self, key: usize) -> Range<usize> {
        let r = self.bucket(key >> self.l);
        let x = key & ((1 << self.l) - 1);
        self.bound(r.clone(), x)..self.bound(r, x + 1)
    }
}

#[derive(Default)]
struct Totals {
    runs: usize,
    empty: usize,
    full: usize,
    dense: usize,
    double: usize,
    items: usize,
    duplicates: usize,
    split_low: usize,
    buckets: usize,
    blocks: usize,
    multi: usize,
    queries: usize,
    hits: usize,
}

impl Totals {
    fn check(&mut self, q: usize, l: usize, keys: &[usize], exhaustive: bool) {
        let run = Run::pack(q, l, keys);
        let cap = 1 << q;
        let limit = cap << l;
        self.runs += 1;
        self.empty += usize::from(keys.is_empty());
        self.full += usize::from(keys.len() == cap);
        self.dense += usize::from(keys.len() > cap);
        self.double += usize::from(keys.len() == 2 * cap);
        self.items += keys.len();
        self.duplicates += keys.windows(2).filter(|w| w[0] == w[1]).count();
        self.blocks += run.zeros.len();
        self.multi += usize::from(run.used > BLOCK);
        // Reference layout from a linear scan, including all empty buckets.
        let mut bits = Vec::new();
        let mut cursor = 0;
        for b in 0..cap {
            let begin = cursor;
            while cursor < keys.len() && keys[cursor] >> l == b {
                bits.push(true);
                cursor += 1;
            }
            bits.push(false);
            assert_eq!(run.select_zero(b), bits.len() - 1);
            assert_eq!(run.bucket(b), begin..cursor);
            self.buckets += 1;
        }
        assert_eq!(cursor, keys.len());
        assert_eq!(run.used, bits.len());
        let mut zeros = 0;
        for (i, &bit) in bits.iter().enumerate() {
            assert_eq!((run.unary[i / 64] >> (i % 64)) & 1, u64::from(bit));
            zeros += u64::from(!bit);
            if (i + 1) % BLOCK == 0 || i + 1 == bits.len() {
                assert_eq!(run.zeros[i / BLOCK], zeros);
            }
        }
        for (i, &key) in keys.iter().enumerate() {
            assert_eq!(run.suffix(i), key % (1 << l));
            self.split_low += usize::from(i * l % 64 + l > 64);
            for j in 0..l {
                let at = i * l + j;
                assert_eq!((run.low[at / 64] >> (at % 64)) & 1, (key >> j & 1) as u64);
            }
        }
        // Probe every small key. For longer runs cover every item, its
        // neighbours, and the first, middle and last key of every bucket.
        let mut probes = Vec::new();
        if exhaustive {
            probes.extend(0..limit);
        } else {
            for &key in keys {
                probes.extend([key.saturating_sub(1), key, (key + 1).min(limit - 1)]);
            }
            for b in 0..cap {
                let lo = b << l;
                probes.extend([lo, lo + (1 << l) / 2, ((b + 1) << l) - 1]);
            }
            probes.sort_unstable();
            probes.dedup();
        }
        // Monotone reference cursors require no binary search or bit packing.
        let mut start = 0;
        for x in probes {
            while start < keys.len() && keys[start] < x {
                start += 1;
            }
            let mut end = start;
            while end < keys.len() && keys[end] == x {
                end += 1;
            }
            assert_eq!(run.equal_range(x), start..end);
            self.queries += 1;
            self.hits += usize::from(start < end);
        }
    }

    fn multisets(&mut self, q: usize, l: usize, max_len: usize, keys: &mut Vec<usize>) {
        self.check(q, l, keys, true);
        if keys.len() < max_len {
            for x in keys.last().copied().unwrap_or(0)..1 << (q + l) {
                keys.push(x);
                self.multisets(q, l, max_len, keys);
                keys.pop();
            }
        }
    }

    fn emit(&self, case: &str, q: usize, l: usize) {
        assert!(self.empty > 0 && self.full > 0);
        assert_eq!(self.hits, self.items - self.duplicates);
        println!("{case},{q},{l},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                 self.runs, self.empty, self.full, self.items, self.duplicates,
                 self.split_low, self.buckets, self.blocks, self.multi, self.queries, self.hits,
                 self.dense, self.double);
    }
}

fn main() {
    // Simulate final directory blocks without allocating billions of buckets.
    let end = 1u64 << 32;
    assert_eq!(zeros_after(end - 512, &[0; 8], BLOCK), end);
    assert_eq!(zeros_after(end - 7, &[1], 8), end);
    println!("case,q,l,runs,empty,full,items,duplicate_items,split_low,buckets,blocks,multi_block_runs,queries,hit_keys,dense_runs,double_runs");
    for (q, l) in [(0, 0), (0, 3), (0, 9), (1, 2), (2, 0), (2, 3), (3, 0)] {
        let mut totals = Totals::default();
        totals.multisets(q, l, 1 << q, &mut Vec::new());
        totals.emit("all_multisets", q, l);
    }
    let mut dense = Totals::default();
    dense.multisets(2, 1, 8, &mut Vec::new());
    assert_eq!((dense.runs, dense.double), (12870, 6435));
    dense.emit("all_to_double", 2, 1);
    for (q, l) in [(8, 9), (9, 9), (10, 9), (8, 13), (9, 13), (10, 13)] {
        let cap = 1 << q;
        let limit = cap << l;
        let mut totals = Totals::default();
        totals.check(q, l, &[], false);
        for n in [1, 4, 5, 63, 64, 65, cap / 2, cap - 1, cap,
                  cap + 1, cap + 4, cap + 5, cap + 63, cap + 64, cap + 65,
                  cap + cap / 2, 2 * cap - 1, 2 * cap] {
            for key in [0, limit / 2, limit - 1] {
                totals.check(q, l, &vec![key; n], false);
            }
            let mut spread: Vec<_> = (0..n).map(|i| ((i / 3) * 65537 + i % 2) % limit).collect();
            spread.sort_unstable();
            totals.check(q, l, &spread, false);
            let stripes: Vec<_> = (0..n).map(|i| {
                if n <= cap {
                    (i << l) | ((i * 4051) % (1 << l))
                } else {
                    let bucket = i / 2;
                    (bucket << l) | (bucket * 4050 % (1 << l)) | (i % 2)
                }
            }).collect();
            totals.check(q, l, &stripes, false);
        }
        assert!(totals.split_low > 0);
        assert_eq!((totals.dense, totals.double), (45, 5));
        assert!(totals.multi >= totals.dense);
        totals.emit("boundary", q, l);
    }
}
