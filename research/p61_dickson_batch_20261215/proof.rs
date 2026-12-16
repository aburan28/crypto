// Append to the pinned arithmetic and four-case fixture in replay.sh.
// No input parsing. A fixed exercise of polynomial identities, not a live proof.
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};
const BUCKETS: usize = 1 << 29;
const CAP: usize = 1 << 23;
const WORKERS: usize = 4;
const TINY: bool = cfg!(small);
fn challenge(i: usize) -> u64 {
    if TINY && i % 5 < 2 {
        return (i % 5) as u64;
    }
    (i as u64 + 2).pow(7) + 20261215
}
fn line(r: u64, bit: u64) -> u64 {
    if bit == 0 {
        sub(1, r)
    } else {
        r
    }
}
fn at(a: u64, b: u64, r: u64) -> u64 {
    add(a, mul(sub(b, a), r))
}
fn col(x: u64, y: u64, t: u64, z: u64) -> (u64, u64) {
    (mul(x, t), mul(sub(y, x), sub(z, t)))
}
#[derive(Default)]
struct Tape {
    claim: u64,
    coins: Vec<u64>,
    rows: Vec<[u64; 2]>,
}
impl Tape {
    // Only draw the next test value AFTER forming the two coefficients.
    fn receive(&mut self, c: u64, q: u64) -> u64 {
        let i = self.coins.len();
        assert!(i < 61);
        self.rows.push([c, q]);
        let linear = sub(sub(self.claim, add(c, c)), q);
        let r = challenge(i);
        self.coins.push(r);
        let next = add(c, mul(r, add(linear, mul(q, r))));
        println!("{i},{},{c},{q},{r},{next}", self.claim);
        self.claim = next;
        r
    }
    fn block(&mut self, mut cells: Vec<u64>) {
        // Trit zero is (1-X)^2, one is X(1-X), two is X^2.
        // Summing over a future Boolean digit keeps trits 0 and 2.
        while cells.len() > 1 {
            let n = cells.len() / 3;
            let mut sums = [0; 3];
            for j in 0..n {
                let mut z = j;
                while z != 0 && z % 3 != 1 {
                    z /= 3;
                }
                if z == 0 {
                    for t in 0..3 {
                        sums[t] = add(sums[t], cells[3 * j + t]);
                    }
                }
            }
            let [a, b, c] = sums;
            assert_eq!(self.claim, add(a, c));
            let r = self.receive(a, sub(add(a, c), b));
            let s = sub(1, r);
            let coeff = [mul(s, s), mul(s, r), mul(r, r)];
            for j in 0..n {
                cells[j] = (0..3).fold(0, |v, k| add(v, mul(cells[3 * j + k], coeff[k])));
            }
            cells.truncate(n);
        }
        assert_eq!(self.claim, cells[0]);
    }
}
fn ternary(word: usize) -> usize {
    if word == 0 {
        0
    } else {
        3 * ternary(word >> 1) + (word & 1)
    }
}
fn weights(rs: &[u64]) -> Vec<u64> {
    let mut w = vec![1; 1 << rs.len()];
    for (i, &r) in rs.iter().enumerate() {
        for j in 0..1 << i {
            w[j + (1 << i)] = mul(w[j], r);
            w[j] = sub(w[j], w[j + (1 << i)]);
        }
    }
    w
}
struct Low {
    left: Vec<u64>,
    right: Vec<u64>,
    hi: Vec<usize>,
}
impl Low {
    fn new(rs: &[u64]) -> Self {
        assert_eq!(rs.len(), 22);
        Self {
            left: weights(&rs[..11]),
            right: weights(&rs[11..]),
            hi: (0..1024).map(ternary).collect(),
        }
    }
    #[inline]
    fn pair(&self, x: u32) -> (u64, usize) {
        let x = x as usize;
        (
            mul(self.left[x & 2047], self.right[(x >> 11) & 2047]),
            self.hi[x >> 22],
        )
    }
}
fn parts(a: &[Point], cases: Cases) -> Vec<u64> {
    let n = a.len();
    let minus: Vec<_> = a.iter().copied().map(neg).collect();
    let mut v = Vec::with_capacity(4 * choose_u128(n as u128 + 2, 3) as usize);
    let mut tmp = vec![0; n];
    for t in cases {
        for i in 0..n {
            let f = ec_add(t, Some(minus[i]));
            for j in i..n {
                batch(ec_add(f, Some(minus[j])), &minus[j..], &mut tmp[j..]);
                v.extend_from_slice(&tmp[j..]);
            }
        }
    }
    assert_eq!(v.len(), if TINY { 480 } else { 614110896 });
    v
}
struct Table {
    start: Vec<u32>,
    low: Vec<u32>,
    small: BTreeMap<u32, Vec<u32>>,
}
impl Table {
    fn build(v: Vec<u64>) -> Self {
        let mut small: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        if TINY {
            for x in v {
                small.entry((x >> 32) as u32).or_default().push(x as u32);
            }
            return Self {
                start: Vec::new(),
                low: Vec::new(),
                small,
            };
        }
        let mut start = vec![0u32; BUCKETS + 1];
        for &x in &v {
            start[(x >> 32) as usize] += 1;
        }
        let mut total = 0u32;
        for s in &mut start {
            total += *s;
            *s = total;
        }
        assert_eq!(total as usize, v.len());
        let mut low = vec![0u32; v.len()];
        for x in v {
            let k = &mut start[(x >> 32) as usize];
            *k -= 1;
            low[*k as usize] = x as u32;
        }
        assert_eq!(start[0], 0);
        Self { start, low, small }
    }
    #[inline]
    fn get(&self, i: usize) -> &[u32] {
        if TINY {
            self.small.get(&(i as u32)).map_or(&[], Vec::as_slice)
        } else {
            &self.low[self.start[i] as usize..self.start[i + 1] as usize]
        }
    }
}
fn visit(a: &[Point], worker: usize, mut op: impl FnMut(u64)) -> u64 {
    let b = a.len() / 2;
    let mut xs = vec![0; b];
    let mut count = 0;
    for i in (worker..b).step_by(WORKERS) {
        for j in i..b {
            let pair = ec_add(Some(a[i]), Some(a[j]));
            for k in j..b {
                let u = ec_add(pair, Some(a[k]));
                batch(u, &a[k..b], &mut xs[k..]);
                for &x in &xs[k..] {
                    op(x);
                }
                count += (b - k) as u64;
            }
        }
    }
    count
}
fn workers<F: Fn(usize) -> (u64, T) + Sync, T: Send>(f: F) -> Vec<T> {
    std::thread::scope(|s| {
        let f = &f;
        let v: Vec<_> = (0..WORKERS).map(|k| s.spawn(move || f(k))).collect();
        let mut count = 0u64;
        let out = v
            .into_iter()
            .map(|w| {
                let (n, y) = w.join().unwrap();
                count += n;
                y
            })
            .collect();
        assert_eq!(count, if TINY { 35 } else { 2353329126 });
        out
    })
}
fn first(a: &[Point], idx: &Table, t: &mut Tape) {
    let all = workers(|k| {
        let mut pairs = Vec::new();
        let n = visit(a, k, |x| {
            for &y in idx.get((x >> 32) as usize) {
                if (y ^ x as u32) >> 22 == 0 {
                    assert!(pairs.len() < CAP);
                    pairs.push((y, x as u32));
                }
            }
        });
        (n, pairs)
    });
    let indices: Vec<_> = (0..2048).map(ternary).collect();
    let mut cells = vec![0; 3usize.pow(11)];
    let mut kept = 0;
    let mut equal = 0;
    let mut short = 0;
    for &(u, v) in all.iter().flatten() {
        kept += 1;
        if u == v {
            equal += 1;
        }
        if (u ^ v) >> 11 == 0 {
            short += 1;
            let j = indices[u as usize & 2047] + indices[v as usize & 2047];
            cells[j] = add(cells[j], 1);
        }
    }
    eprintln!("pairs_11,{short}\npairs_22,{kept}\nequal,{equal}");
    assert_eq!(equal, t.claim);
    t.block(cells);
    let w = weights(&t.coins);
    let mut cells = vec![0; 3usize.pow(11)];
    for &(u, v) in all.iter().flatten() {
        let j = indices[(u >> 11) as usize & 2047] + indices[(v >> 11) as usize & 2047];
        cells[j] = add(cells[j], mul(w[u as usize & 2047], w[v as usize & 2047]));
    }
    t.block(cells);
}
fn middle(a: &[Point], idx: &Table, t: &mut Tape) {
    let calc = Low::new(&t.coins);
    let ncell = 3usize.pow(10);
    let tables = workers(|k| {
        let mut cells = vec![0; ncell];
        let mut seen = 0u64;
        let n = visit(a, k, |x| {
            let entries = idx.get((x >> 32) as usize);
            if !entries.is_empty() {
                seen += entries.len() as u64;
                let (s, i) = calc.pair(x as u32);
                for &y in entries {
                    let (v, j) = calc.pair(y);
                    cells[i + j] = add(cells[i + j], mul(s, v));
                }
            }
        });
        (n, (cells, seen))
    });
    let mut result = vec![0; ncell];
    let mut total = 0;
    for (local, n) in tables {
        total += n;
        for (x, v) in result.iter_mut().zip(local) {
            *x = add(*x, v);
        }
    }
    eprintln!("pairs_32,{total}");
    t.block(result);
}

// The two 29-bit arrays replace the index once the low challenges are known.
// All arithmetic is in F_p. Parallel writes in the third visit use atomic
// modular sums, so the result is independent of the interleaving.
fn dense(a: &[Point], idx: Table, t: &mut Tape) {
    assert_eq!(t.coins.len(), 32);
    let lo = weights(&t.coins[..16]);
    let hi = weights(&t.coins[16..]);
    let w = |x: u32| mul(lo[(x & 65535) as usize], hi[(x >> 16) as usize]);
    let mut u = vec![0; BUCKETS];
    for (k, out) in u.iter_mut().enumerate() {
        *out = idx.get(k).iter().fold(0, |s, &x| add(s, w(x)));
    }
    drop(idx);
    let mut v: Vec<_> = (0..BUCKETS).map(|_| AtomicU64::new(0)).collect();
    workers(|k| {
        let n = visit(a, k, |x| {
            let delta = w(x as u32);
            let cell = &v[(x >> 32) as usize];
            let mut old = cell.load(Ordering::Relaxed);
            loop {
                match cell.compare_exchange_weak(
                    old,
                    add(old, delta),
                    Ordering::Relaxed,
                    Ordering::Relaxed,
                ) {
                    Ok(_) => break,
                    Err(y) => old = y,
                }
            }
        });
        (n, ())
    });
    let mut n = BUCKETS;
    while n > 1 {
        n /= 2;
        let mut sums = [0u64; 3];
        for i in 0..n {
            let (x, y, z, h) = (
                u[2 * i],
                u[2 * i + 1],
                *v[2 * i].get_mut(),
                *v[2 * i + 1].get_mut(),
            );
            let (c, q) = col(x, y, z, h);
            sums[0] = add(sums[0], c);
            sums[1] = add(sums[1], q);
            sums[2] = add(sums[2], mul(y, h));
        }
        assert_eq!(add(sums[0], sums[2]), t.claim);
        let r = t.receive(sums[0], sums[1]);
        for i in 0..n {
            u[i] = at(u[2 * i], u[2 * i + 1], r);
            let s = at(*v[2 * i].get_mut(), *v[2 * i + 1].get_mut(), r);
            *v[i].get_mut() = s;
        }
    }
    let y = *v[0].get_mut();
    assert_eq!(t.claim, mul(u[0], y));
    eprintln!("left,{}\nright,{y}\nproduct,{}", u[0], t.claim);
}

fn sparse(a: &[Point], idx: Table, t: &mut Tape) {
    // Use the same two low stages on the four-axis case, then retain all
    // remaining suffixes (including those present on only one side).
    let lo = weights(&t.coins[..16]);
    let hi = weights(&t.coins[16..]);
    let w = |x: u32| mul(lo[(x & 65535) as usize], hi[(x >> 16) as usize]);
    let mut slots: BTreeMap<u32, [u64; 2]> = BTreeMap::new();
    for (k, row) in idx.small {
        for x in row {
            let pair = slots.entry(k).or_default();
            pair[0] = add(pair[0], w(x));
        }
    }
    let mut n = 0;
    for k in 0..WORKERS {
        n += visit(a, k, |x| {
            let pair = slots.entry((x >> 32) as u32).or_default();
            pair[1] = add(pair[1], w(x as u32));
        });
    }
    assert_eq!(n, 35);
    for _ in 32..61 {
        let mut z: BTreeMap<u32, [u64; 4]> = BTreeMap::new();
        for (k, [u, v]) in slots {
            let e = z.entry(k >> 1).or_default();
            e[(k & 1) as usize] = u;
            e[2 + (k & 1) as usize] = v;
        }
        let (mut c, mut q, mut other) = (0, 0, 0);
        for &[x, y, v, h] in z.values() {
            let (e, f) = col(x, y, v, h);
            c = add(c, e);
            q = add(q, f);
            other = add(other, mul(y, h));
        }
        assert_eq!(add(c, other), t.claim);
        let r = t.receive(c, q);
        slots = z
            .into_iter()
            .map(|(k, [x, y, v, h])| (k, [at(x, y, r), at(v, h, r)]))
            .collect();
    }
    let [l, r] = slots[&0];
    assert_eq!(t.claim, mul(l, r));
    eprintln!("left,{l}\nright,{r}\nproduct,{}", t.claim);
}

fn main() {
    let mut a = alphabet();
    if TINY {
        a.truncate(4);
    }
    let b = a.len();
    for i in 0..b {
        a.push(neg(a[i]));
    }
    let targets = if TINY {
        [
            None,
            Some(a[0]),
            point_sum(&a, &[0, 0, 1, 2, 3, 5, 6]),
            point_sum(&a, &[0; 7]),
        ]
    } else {
        fixtures(&a)
    };
    let mut tape = Tape {
        claim: if TINY { 49 } else { 2 },
        ..Default::default()
    };
    let v = parts(&a, targets);
    eprintln!("metric,value\ntranslated,{}", v.len());
    let table = Table::build(v);
    eprintln!("positive_per_scan,{}", choose_u128(b as u128 + 3, 4));
    println!("round,claim,constant,quadratic,challenge,next");
    first(&a, &table, &mut tape);
    middle(&a, &table, &mut tape);
    if TINY {
        sparse(&a, table, &mut tape);
    } else {
        dense(&a, table, &mut tape);
    }
    assert_eq!(tape.rows.len(), 61);
}
