//! nocon — empirical test of the no-concentration sub-lemma for the modular
//! product relation `M_p = {(x,y,z) ∈ {0,1}^{3b} : z ≡ x·y (mod p)}`.
//!
//! For an input subcube C ⊆ {0,1}^{2b} (bits of x and y frozen; d free bits), a
//! set Z of ℓ bit positions of z and a pattern c ∈ {0,1}^ℓ the fibre count is
//!   N(C,Z,c) = #{(x,y) ∈ C : z_Z(x·y mod p) = c},
//! the fibre fraction f = N / 2^d and the concentration excess
//!   e = log2(f · 2^ℓ) = log2 N − (d − ℓ).
//! e = 0 is the uniform-prediction; e = ℓ is a fully deterministic fibre.
//!
//! Subcommands: grid | stress | balanced | families | dump | primes.
//! All randomness is seeded (splitmix64); output is JSON. See
//! research/no_concentration_20261204/README.md.

use serde_json::{json, Value};
use std::collections::HashMap;

// ---------------------------------------------------------------- utilities

#[derive(Clone, Copy)]
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xD1B5_4A32_D192_ED03)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        debug_assert!(n > 0);
        self.next_u64() % n
    }
    fn mask(&mut self, n: u32) -> u64 {
        if n == 0 {
            0
        } else {
            self.next_u64() & mask_all(n)
        }
    }
    /// Uniform random k-subset of [0,n) as a bit mask.
    fn subset(&mut self, n: u32, k: u32) -> u64 {
        let mut idx: Vec<u32> = (0..n).collect();
        for i in (1..n).rev() {
            let j = self.below(i as u64 + 1) as usize;
            idx.swap(i as usize, j);
        }
        let mut m = 0u64;
        for &t in &idx[..k as usize] {
            m |= 1u64 << t;
        }
        m
    }
}

#[inline]
fn mask_all(n: u32) -> u64 {
    if n >= 64 {
        u64::MAX
    } else {
        (1u64 << n) - 1
    }
}

fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn pow_mod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, m);
        }
        a = mulmod(a, a, m);
        e >>= 1;
    }
    r
}

/// Deterministic Miller–Rabin (valid for n < 3.3·10^24 with these bases).
fn is_prime_u64(n: u64) -> bool {
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if n < 2 {
        return false;
    }
    for q in BASES {
        if n % q == 0 {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for a in BASES {
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn next_prime_from(start: u64) -> u64 {
    let mut n = start | 1;
    while !is_prime_u64(n) {
        n += 2;
    }
    n
}

/// Prime kinds: 0 = random b-bit prime (seeded), 1 = 2^b − c with the smallest
/// odd c making it prime ("near-Mersenne"), 2 = Mersenne 2^b − 1 (b = 31, 61),
/// 3 = 2^b − c with a larger c (c ≈ 2^{b/2}/3, stress contrast).
fn prime_of_kind(kind: u8, b: u32, seed: u64) -> Option<u64> {
    match kind {
        0 => {
            let mut rng = Rng::new(seed ^ ((b as u64) << 32) ^ 0x5241_4E44);
            let start = (1u64 << (b - 1)) | rng.mask(b - 1);
            Some(next_prime_from(start | 1))
        }
        1 => {
            let mut c = 1u64;
            loop {
                let p = (1u64 << b) - c;
                if is_prime_u64(p) {
                    return Some(p);
                }
                c += 2;
            }
        }
        2 => {
            if b == 31 || b == 61 {
                Some((1u64 << b) - 1)
            } else {
                None
            }
        }
        3 => {
            let mut c = (1u64 << (b / 2)) / 3 | 1;
            loop {
                let p = (1u64 << b) - c;
                if is_prime_u64(p) {
                    return Some(p);
                }
                c += 2;
            }
        }
        _ => None,
    }
}

fn kind_name(k: u8) -> &'static str {
    match k {
        0 => "random",
        1 => "near",
        2 => "mersenne",
        3 => "far",
        _ => "?",
    }
}

// ---------------------------------------------------------------- arithmetic

trait Arith: Copy + Send {
    fn mulmod(a: u64, b: u64, p: u64) -> u64;
}
#[derive(Clone, Copy)]
enum Small {}
#[derive(Clone, Copy)]
enum Big {}
impl Arith for Small {
    #[inline(always)]
    fn mulmod(a: u64, b: u64, p: u64) -> u64 {
        (a * b) % p
    }
}
impl Arith for Big {
    #[inline(always)]
    fn mulmod(a: u64, b: u64, p: u64) -> u64 {
        ((a as u128 * b as u128) % p as u128) as u64
    }
}

// ---------------------------------------------------------------- cubes

#[derive(Clone, Copy, Debug)]
struct Cube {
    fx: u64,
    fy: u64,
    vx: u64,
    vy: u64,
}

impl Cube {
    fn new(b: u32, fx: u64, vx: u64, fy: u64, vy: u64) -> Cube {
        let all = mask_all(b);
        Cube {
            fx: fx & all,
            fy: fy & all,
            vx: vx & fx & all,
            vy: vy & fy & all,
        }
    }
    /// Cube from free-bit masks (bits not frozen) and a random assignment of the
    /// frozen bits.
    fn from_free(b: u32, free_x: u64, free_y: u64, rng: &mut Rng) -> Cube {
        let all = mask_all(b);
        let fx = all & !free_x;
        let fy = all & !free_y;
        Cube {
            fx,
            fy,
            vx: rng.mask(b) & fx,
            vy: rng.mask(b) & fy,
        }
    }
}

/// Spreads an index i ∈ [0,2^d) (low d_x bits → x, next d_y bits → y) onto the
/// free positions, through per-byte tables.
struct Spread {
    tx: Vec<[u64; 256]>,
    ty: Vec<[u64; 256]>,
    dx: u32,
    dy: u32,
    d: u32,
}

impl Spread {
    fn new(c: &Cube, b: u32) -> Spread {
        let px: Vec<u32> = (0..b).filter(|i| c.fx & (1u64 << i) == 0).collect();
        let py: Vec<u32> = (0..b).filter(|i| c.fy & (1u64 << i) == 0).collect();
        let dx = px.len() as u32;
        let dy = py.len() as u32;
        let d = dx + dy;
        let nch = ((d + 7) / 8).max(1) as usize;
        let mut tx = vec![[0u64; 256]; nch];
        let mut ty = vec![[0u64; 256]; nch];
        for ch in 0..nch {
            for v in 0..256usize {
                let mut mx = 0u64;
                let mut my = 0u64;
                for j in 0..8 {
                    let idx = ch * 8 + j;
                    if idx as u32 >= d {
                        break;
                    }
                    if v & (1 << j) != 0 {
                        if (idx as u32) < dx {
                            mx |= 1u64 << px[idx];
                        } else {
                            my |= 1u64 << py[idx - dx as usize];
                        }
                    }
                }
                tx[ch][v] = mx;
                ty[ch][v] = my;
            }
        }
        Spread { tx, ty, dx, dy, d }
    }

    #[inline(always)]
    fn point(&self, i: u64, c: &Cube) -> (u64, u64) {
        let mut x = c.vx;
        let mut y = c.vy;
        for ch in 0..self.tx.len() {
            let v = ((i >> (8 * ch)) & 255) as usize;
            x |= self.tx[ch][v];
            y |= self.ty[ch][v];
        }
        (x, y)
    }

    #[inline(always)]
    fn point128(&self, lo: u64, hi: u64, c: &Cube) -> (u64, u64) {
        let mut x = c.vx;
        let mut y = c.vy;
        for ch in 0..self.tx.len() {
            let v = if ch < 8 {
                ((lo >> (8 * ch)) & 255) as usize
            } else {
                ((hi >> (8 * (ch - 8))) & 255) as usize
            };
            x |= self.tx[ch][v];
            y |= self.ty[ch][v];
        }
        (x, y)
    }
}

/// Gathers the ℓ bits of z selected by mask zm (ascending bit order) into a
/// compact u64. Fast path for contiguous windows.
struct Picker {
    t: [[u64; 256]; 8],
    off: [u32; 8],
    win: Option<(u32, u64)>,
    #[allow(dead_code)]
    ell: u32,
}

impl Picker {
    fn new(zm: u64, ell: u32) -> Picker {
        debug_assert_eq!(zm.count_ones(), ell);
        // contiguous window → fast path
        let win = if ell == 0 {
            Some((0u32, 0u64))
        } else if ell < 64 {
            let lsb = zm.trailing_zeros();
            if lsb + ell <= 64 && zm == (((1u64 << ell) - 1) << lsb) {
                Some((lsb, (1u64 << ell) - 1))
            } else {
                None
            }
        } else {
            None
        };
        if let Some((s, m)) = win {
            return Picker {
                t: [[0; 256]; 8],
                off: [0; 8],
                win: Some((s, m)),
                ell,
            };
        }
        let mut t = [[0u64; 256]; 8];
        let mut off = [0u32; 8];
        let mut seen = 0u32;
        for j in 0..8 {
            off[j] = seen;
            let byte_mask = (zm >> (8 * j)) & 0xFF;
            for v in 0..256usize {
                let mut o = 0u64;
                let mut k = 0u32;
                for bit in 0..8 {
                    if byte_mask & (1 << bit) != 0 {
                        if v & (1 << bit) != 0 {
                            o |= 1u64 << k;
                        }
                        k += 1;
                    }
                }
                t[j][v] = o;
            }
            seen += byte_mask.count_ones();
        }
        Picker {
            t,
            off,
            win: None,
            ell,
        }
    }

    #[inline(always)]
    fn get(&self, z: u64) -> u64 {
        if let Some((s, m)) = self.win {
            return (z >> s) & m;
        }
        let mut o = 0u64;
        for j in 0..8 {
            o |= self.t[j][((z >> (8 * j)) & 255) as usize] << self.off[j];
        }
        o
    }
}

/// Flags: 1 x≡0, 2 y≡0, 4 integer product < p on C ("D2"), 8 quotient q=⌊xy/p⌓
/// constant on C, 16 x≡0 (mod p) with x≠0 (x=p, Mersenne), 32 same for y,
/// 64 all x-values ∈ {0}∪{powers of two}, 128 same for y, 256 x fixed, 512 y fixed.
/// #{t ∈ [0,p) : t_Z = c} (digit DP over the bits not in Z).
fn count_below(p: u64, zm: u64, c: u64, b: u32) -> u64 {
    let mut free_below = [0u32; 64];
    let mut cnt = 0u32;
    for i in 0..b {
        free_below[i as usize] = cnt;
        if zm & (1u64 << i) == 0 {
            cnt += 1;
        }
    }
    let mut total = 0u64;
    let mut k = zm.count_ones();
    for i in (0..b).rev() {
        let pi = (p >> i) & 1;
        if zm & (1u64 << i) != 0 {
            // fixed bit: strict inequality decides everything
            k -= 1;
            let vi = (c >> k) & 1;
            if vi < pi {
                total += 1u64 << free_below[i as usize];
                return total;
            }
            if vi > pi {
                return total;
            }
        } else if pi == 1 {
            // free bit: t_i = 0 is strictly below p; t_i = 1 continues tight
            total += 1u64 << free_below[i as usize];
        }
    }
    total // the tight walk that reaches the end is t = p itself (excluded)
}

fn flags(c: &Cube, b: u32, p: u64) -> (u32, u64, u64) {
    let all = mask_all(b);
    let xmax = c.vx | (!c.fx & all);
    let ymax = c.vy | (!c.fy & all);
    let pmin = (c.vx as u128) * (c.vy as u128);
    let pmax = (xmax as u128) * (ymax as u128);
    let q0 = (pmin / p as u128) as u64;
    let q1 = (pmax / p as u128) as u64;
    let mut f = 0u32;
    if c.fx == all && c.vx == 0 {
        f |= 1;
    }
    if c.fy == all && c.vy == 0 {
        f |= 2;
    }
    if pmax < p as u128 {
        f |= 4;
    }
    if q0 == q1 {
        f |= 8;
    }
    if c.fx == all && c.vx % p == 0 {
        f |= 16;
    }
    if c.fy == all && c.vy % p == 0 {
        f |= 32;
    }
    let dx = (!c.fx & all).count_ones();
    let dy = (!c.fy & all).count_ones();
    if c.vx.count_ones() + dx <= 1 {
        f |= 64;
    }
    if c.vy.count_ones() + dy <= 1 {
        f |= 128;
    }
    if dx == 0 {
        f |= 256;
    }
    if dy == 0 {
        f |= 512;
    }
    // min over C of v2(x·y) ≥ 1: z ≡ −q·p (mod 2^s), so the low s bits of z depend
    // only on the quotient; positions j < s with p_j = 1 are identically zero.
    let lowx = c.vx | (!c.fx & all); // lowest set-or-free bit of x = min over C of v2(x)
    let lowy = c.vy | (!c.fy & all);
    if lowx != 0 && lowy != 0 && lowx.trailing_zeros() + lowy.trailing_zeros() >= 1 {
        f |= 1024;
    }
    (f, q0, q1)
}

// ---------------------------------------------------------------- enumeration

const ZCAP: u32 = 22; // buffer 2^d z-values when d ≤ ZCAP and several Z share a cube

struct Fib {
    max: u64,
    second: u64,
    argmax: u64,
    support: u64,
    n_rand: u64,
}

#[derive(Clone, Copy)]
struct Item {
    zm: u64,
    ell: u32,
    tag: u16,
    fill: u8,
    c_rand: u64,
}

#[derive(Clone)]
struct CubeJobs {
    b: u32,
    pk: u8,
    cube: Cube,
    items: Vec<Item>,
}

#[derive(Clone)]
struct Row {
    b: u32,
    pk: u8,
    d: u32,
    ell: u32,
    dx: u32,
    dy: u32,
    fl: u32,
    q0: u64,
    q1: u64,
    n: u64,
    n_rand: u64,
    n_max: u64,
    n_second: u64,
    support: u64,
    c_max: u64,
    c_rand: u64,
    cb_max: u64,
    cb_rand: u64,
    p: u64,
    cube: Cube,
    zm: u64,
    tag: u16,
    fill: u8,
    mc: bool,
}

impl Row {
    fn e(&self) -> f64 {
        if self.mc {
            (self.n_max as f64 / self.n as f64).log2() + self.ell as f64
        } else {
            (self.n_max as f64).log2() + self.ell as f64 - self.d as f64
        }
    }
    /// Range-corrected excess: normalises by the marginal probability of the
    /// pattern under z ~ Uniform[0,p): e★ = log2(N·2^ℓ/2^d · p/(2^b·#{t<p : t_Z=c})).
    fn e_star(&self) -> f64 {
        if self.cb_max == 0 {
            return f64::NEG_INFINITY;
        }
        // marginal π_c = #{t<p : t_Z=c}/p versus 2^(−ℓ):  R = 2^ℓ·π_c ∈ [0, 2^b/p)
        let range = ((1u64 << self.ell) as f64 * self.cb_max as f64 / self.p as f64).log2();
        self.e() - range
    }
    fn e_rand_star(&self) -> f64 {
        if self.cb_rand == 0 {
            return f64::NEG_INFINITY;
        }
        let range = ((1u64 << self.ell) as f64 * self.cb_rand as f64 / self.p as f64).log2();
        self.e_rand() - range
    }
    fn e_rand(&self) -> f64 {
        if self.mc {
            if self.n_rand == 0 {
                f64::NEG_INFINITY
            } else {
                (self.n_rand as f64 / self.n as f64).log2() + self.ell as f64
            }
        } else {
            (self.n_rand as f64).log2() + self.ell as f64 - self.d as f64
        }
    }
}

fn summarize_hist(hist: &[u64], c_rand: u64) -> Fib {
    let mut max = 0u64;
    let mut second = 0u64;
    let mut argmax = 0u64;
    let mut support = 0u64;
    for (c, &v) in hist.iter().enumerate() {
        if v > 0 {
            support += 1;
        }
        if v > max {
            second = max;
            max = v;
            argmax = c as u64;
        } else if v > second {
            second = v;
        }
    }
    Fib {
        max,
        second,
        argmax,
        support,
        n_rand: hist.get(c_rand as usize).copied().unwrap_or(0),
    }
}

fn summarize_sorted(v: &[u64], c_rand: u64) -> Fib {
    let mut max = 0u64;
    let mut second = 0u64;
    let mut argmax = 0u64;
    let mut support = 0u64;
    let mut n_rand = 0u64;
    let mut i = 0usize;
    while i < v.len() {
        let val = v[i];
        let mut j = i + 1;
        while j < v.len() && v[j] == val {
            j += 1;
        }
        let cnt = (j - i) as u64;
        support += 1;
        if val == c_rand {
            n_rand = cnt;
        }
        if cnt > max {
            second = max;
            max = cnt;
            argmax = val;
        } else if cnt > second {
            second = cnt;
        }
        i = j;
    }
    Fib {
        max,
        second,
        argmax,
        support,
        n_rand,
    }
}

fn fill_zbuf<A: Arith>(c: &Cube, sp: &Spread, p: u64, zbuf: &mut Vec<u64>) {
    let n = 1u64 << sp.d;
    zbuf.clear();
    zbuf.resize(n as usize, 0);
    for (i, slot) in zbuf.iter_mut().enumerate() {
        let (x, y) = sp.point(i as u64, c);
        *slot = A::mulmod(x, y, p);
    }
}

fn fibre_from_iter(values: impl Iterator<Item = u64>, ell: u32, c_rand: u64, hist: &mut Vec<u64>) -> Fib {
    if ell <= 20 {
        hist.clear();
        hist.resize(1usize << ell, 0);
        for v in values {
            hist[v as usize] += 1;
        }
        summarize_hist(hist, c_rand)
    } else {
        let mut v: Vec<u64> = values.collect();
        v.sort_unstable();
        summarize_sorted(&v, c_rand)
    }
}

fn fibre_mc<A: Arith>(
    c: &Cube,
    sp: &Spread,
    p: u64,
    pk: &Picker,
    c_rand: u64,
    nsamp: u64,
    rng: &mut Rng,
) -> Fib {
    let mut map: HashMap<u64, u64> = HashMap::with_capacity(1 << 15);
    let mut n_rand = 0u64;
    for _ in 0..nsamp {
        let (lo, hi) = if sp.d <= 64 {
            (rng.mask(sp.d), 0)
        } else {
            (rng.next_u64(), rng.mask(sp.d - 64))
        };
        let (x, y) = sp.point128(lo, hi, c);
        let key = pk.get(A::mulmod(x, y, p));
        if key == c_rand {
            n_rand += 1;
        }
        *map.entry(key).or_insert(0) += 1;
    }
    let mut max = 0u64;
    let mut second = 0u64;
    let mut argmax = 0u64;
    for (&k, &v) in &map {
        if v > max {
            second = max;
            max = v;
            argmax = k;
        } else if v > second {
            second = v;
        }
    }
    Fib {
        max,
        second,
        argmax,
        support: map.len() as u64,
        n_rand,
    }
}

fn process<A: Arith>(
    jobs: &[CubeJobs],
    p: u64,
    thread: usize,
    nthreads: usize,
    nsamp: u64,
    exact_max_d: u32,
    seed: u64,
) -> Vec<Row> {
    let mut rows = Vec::new();
    let mut zbuf: Vec<u64> = Vec::new();
    let mut hist: Vec<u64> = Vec::new();
    let mut rng = Rng::new(seed ^ ((thread as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    for (ji, cj) in jobs.iter().enumerate() {
        if ji % nthreads != thread {
            continue;
        }
        let sp = Spread::new(&cj.cube, cj.b);
        let (fl, q0, q1) = flags(&cj.cube, cj.b, p);
        let exact = sp.d <= exact_max_d;
        let use_buf = exact && cj.items.len() > 1 && sp.d <= ZCAP;
        if use_buf {
            fill_zbuf::<A>(&cj.cube, &sp, p, &mut zbuf);
        }
        for &it in &cj.items {
            let pk = Picker::new(it.zm, it.ell);
            let fib = if use_buf {
                fibre_from_iter(zbuf.iter().map(|&z| pk.get(z)), it.ell, it.c_rand, &mut hist)
            } else if exact {
                let n = 1u64 << sp.d;
                fibre_from_iter(
                    (0..n).map(|i| {
                        let (x, y) = sp.point(i, &cj.cube);
                        pk.get(A::mulmod(x, y, p))
                    }),
                    it.ell,
                    it.c_rand,
                    &mut hist,
                )
            } else {
                fibre_mc::<A>(&cj.cube, &sp, p, &pk, it.c_rand, nsamp, &mut rng)
            };
            let n = if exact { 1u64 << sp.d } else { nsamp };
            rows.push(Row {
                b: cj.b,
                pk: cj.pk,
                d: sp.d,
                ell: it.ell,
                dx: sp.dx,
                dy: sp.dy,
                fl,
                q0,
                q1,
                n,
                n_rand: fib.n_rand,
                n_max: fib.max,
                n_second: fib.second,
                support: fib.support,
                c_max: fib.argmax,
                c_rand: it.c_rand,
                cb_max: count_below(p, it.zm, fib.argmax, cj.b),
                cb_rand: if fib.n_rand > 0 { count_below(p, it.zm, it.c_rand, cj.b) } else { 0 },
                p,
                cube: cj.cube,
                zm: it.zm,
                tag: it.tag,
                fill: it.fill,
                mc: !exact,
            });
        }
    }
    rows
}

fn run_parallel<A: Arith>(
    jobs: &[CubeJobs],
    p: u64,
    nthreads: usize,
    nsamp: u64,
    exact_max_d: u32,
    seed: u64,
) -> Vec<Row> {
    let mut all = Vec::new();
    std::thread::scope(|s| {
        let handles: Vec<_> = (0..nthreads)
            .map(|t| {
                s.spawn(move || process::<A>(jobs, p, t, nthreads, nsamp, exact_max_d, seed))
            })
            .collect();
        for h in handles {
            if let Ok(v) = h.join() {
                all.extend(v);
            }
        }
    });
    all.sort_by(|a, b| {
        (a.b, a.pk, a.d, a.ell)
            .cmp(&(b.b, b.pk, b.d, b.ell))
    });
    all
}

// ---------------------------------------------------------------- aggregation

#[derive(Default, Clone)]
struct Agg {
    n: u64,
    sum: f64,
    max: f64,
    arg: usize,
    max_raw: f64,
    arg_raw: usize,
    ge: [u64; 6],
    ge_raw: [u64; 6],
}

fn thresholds(b: u32) -> [f64; 6] {
    let bf = b as f64;
    [0.5, 1.0, 2.0, bf / 6.0, bf / 4.0, 2.0 * bf / 3.0]
}

/// class 0 = all rows, 1 = lead-degenerate (x≡0 | y≡0 | integer product < p),
/// 2 = lead-non-degenerate, 3 = extended-non-degenerate (also excluding the
/// families characterised in the README: fixed quotient, x≡0 mod p with x≠0,
/// power-of-two operand).
fn classes(fl: u32) -> [bool; 4] {
    let deg = fl & 7 != 0;
    let ext = fl & 0x4FF != 0;
    [true, deg, !deg, !ext]
}

fn class_name(c: u8) -> &'static str {
    match c {
        0 => "all",
        1 => "deg",
        2 => "nondeg",
        3 => "nondeg_ext",
        _ => "?",
    }
}

fn hex(v: u64) -> String {
    format!("{v:x}")
}

fn row_json(r: &Row, e: f64) -> Value {
    json!({
        "b": r.b, "pkind": kind_name(r.pk), "d": r.d, "ell": r.ell, "dx": r.dx, "dy": r.dy,
        "flags": r.fl, "q0": r.q0, "q1": r.q1, "n": r.n, "mc": r.mc,
        "p": r.p, "n_max": r.n_max, "n_second": r.n_second, "support": r.support, "c_max": hex(r.c_max),
        "n_rand": r.n_rand, "c_rand": hex(r.c_rand),
        "e_max": e, "e_rand": r.e_rand(), "e_star": r.e_star(), "e_rand_star": r.e_rand_star(),
        "cb_max": r.cb_max,
        "fx": hex(r.cube.fx), "vx": hex(r.cube.vx), "fy": hex(r.cube.fy), "vy": hex(r.cube.vy),
        "zm": hex(r.zm), "tag": r.tag, "fill": r.fill,
    })
}

fn aggregate(rows: &[Row], topk: usize) -> (Vec<Value>, Vec<Value>) {
    let mut g: HashMap<(u32, u8, u32, u32, u8, u32), Agg> = HashMap::new();
    for (i, r) in rows.iter().enumerate() {
        let e = r.e();
        let gkey = (r.tag as u32) * 16 + r.fill as u32;
        for (ci, ok) in classes(r.fl).iter().enumerate() {
            if !*ok {
                continue;
            }
            let a = g
                .entry((r.b, r.pk, r.d, r.ell, ci as u8, gkey))
                .or_default();
            let es = r.e_star();
            a.n += 1;
            a.sum += es;
            if es > a.max {
                a.max = es;
                a.arg = i;
            }
            if e > a.max_raw {
                a.max_raw = e;
                a.arg_raw = i;
            }
            for (t, thr) in thresholds(r.b).iter().enumerate() {
                if es >= *thr {
                    a.ge[t] += 1;
                }
                if e >= *thr {
                    a.ge_raw[t] += 1;
                }
            }
        }
    }
    let mut keys: Vec<_> = g.keys().copied().collect();
    keys.sort();
    let mut groups = Vec::new();
    for k in keys {
        let a = &g[&k];
        let r = &rows[a.arg];
        let mut ge = Vec::new();
        let mut gr = Vec::new();
        for (t, thr) in thresholds(r.b).iter().enumerate() {
            ge.push(json!({"thr": thr, "n": a.ge[t]}));
            gr.push(json!({"thr": thr, "n": a.ge_raw[t]}));
        }
        groups.push(json!({
            "b": k.0, "pkind": kind_name(k.1), "d": k.2, "ell": k.3, "class": class_name(k.4),
            "gkey": k.5, "tag": k.5 / 16, "fill": k.5 % 16,
            "n": a.n, "mean_e": a.sum / a.n as f64, "max_e": a.max, "max_e_raw": a.max_raw,
            "ge": ge, "ge_raw": gr,
            "max_row": row_json(r, a.max), "max_row_raw": row_json(&rows[a.arg_raw], a.max_raw),
        }));
    }
    // top rows: per (b, pkind): lead-non-degenerate and extended-non-degenerate
    let mut top = Vec::new();
    let mut pairs: Vec<(u32, u8)> = rows.iter().map(|r| (r.b, r.pk)).collect();
    pairs.sort();
    pairs.dedup();
    for &(b, pk) in &pairs {
        for cls in [2u8, 3u8] {
            let mut sel: Vec<(f64, &Row)> = rows
                .iter()
                .filter(|r| r.b == b && r.pk == pk && classes(r.fl)[cls as usize])
                .map(|r| (r.e_star(), r))
                .collect();
            sel.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            for (_e, r) in sel.into_iter().take(topk) {
                let mut v = row_json(r, r.e());
                v["class"] = json!(class_name(cls));
                top.push(v);
            }
        }
    }
    (groups, top)
}

fn finish(mode: &str, rows: Vec<Row>, primes: &Value, opt: &HashMap<String, String>, topk: usize) {
    let (groups, top) = aggregate(&rows, topk);
    let out = json!({
        "mode": mode,
        "params": opt,
        "primes": primes,
        "n_rows": rows.len(),
        "flags_legend": "1 x≡0 | 2 y≡0 | 4 int product<p (D2) | 8 fixed quotient | 16 x≡0 mod p, x≠0 | 32 y≡0 mod p, y≠0 | 64 x∈{0}∪{2^j} | 128 y∈{0}∪{2^j} | 256 x fixed | 512 y fixed | 1024 x·y even on C (low bits of z depend only on q)",
        "classes": "deg = flags&7≠0 (lead's D1∪D2); nondeg = complement; nondeg_ext = flags&0x4FF==0",
        "groups": groups,
        "top": top,
    });
    let text = serde_json::to_string_pretty(&out).unwrap();
    match opt.get("out") {
        Some(path) => {
            std::fs::write(path, &text).expect("write output");
            println!("{mode}: {} rows, {} groups, {} top rows -> {}", rows.len(), groups.len(), top.len(), path);
        }
        None => println!("{text}"),
    }
}

// ---------------------------------------------------------------- modes

/// Uniformly random d-dimensional subcube of {0,1}^{2b}: d free positions among
/// the 2b bits of (x,y), all other bits frozen at independent random values.
fn random_cube(rng: &mut Rng, b: u32, d: u32) -> Cube {
    // partial Fisher–Yates over the 2b terminal positions (no u64 bitmask over
    // 2b > 64 positions: that would alias positions >= 64 onto low bits)
    let mut idx: Vec<u32> = (0..2 * b).collect();
    for i in (1..2 * b).rev() {
        let j = rng.below(i as u64 + 1) as usize;
        idx.swap(i as usize, j);
    }
    let mut free_x = 0u64;
    let mut free_y = 0u64;
    for &q in &idx[..d as usize] {
        if q < b {
            free_x |= 1u64 << q;
        } else {
            free_y |= 1u64 << (q - b);
        }
    }
    Cube::from_free(b, free_x, free_y, rng)
}

fn window(b: u32, start: u32, len: u32) -> u64 {
    let mut m = 0u64;
    for i in start..(start + len).min(b) {
        m |= 1u64 << i;
    }
    m
}

/// Task 2: prescribed grid of random subcubes and random (Z, c).
fn run_grid<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let ds = parse_list(opt.get("ds").map(|s| s.as_str()).unwrap_or("10,14,18,22"));
    let ells = parse_list(opt.get("ells").map(|s| s.as_str()).unwrap_or("1,2,4,6,8"));
    let cubes = opt.get("cubes").and_then(|s| s.parse::<u32>().ok()).unwrap_or(256) as usize;
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(1);
    let mut rng = Rng::new(seed ^ ((b as u64) << 8) ^ ((pk as u64) << 40));
    let mut jobs = Vec::new();
    for &d in &ds {
        if d > 2 * b {
            continue;
        }
        for _ in 0..cubes {
            let cube = random_cube(&mut rng, b, d);
            let mut items = Vec::new();
            for &ell in &ells {
                if ell > b {
                    continue;
                }
                let zm = rng.subset(b, ell);
                items.push(Item {
                    zm,
                    ell,
                    tag: 0,
                    fill: 0,
                    c_rand: rng.mask(ell),
                });
            }
            jobs.push(CubeJobs { b, pk, cube, items });
        }
    }
    run_jobs::<A>(jobs, p, opt, seed)
}

fn run_jobs<A: Arith>(jobs: Vec<CubeJobs>, p: u64, opt: &HashMap<String, String>, seed: u64) -> Vec<Row> {
    let nthreads = opt.get("threads").and_then(|s| s.parse::<usize>().ok()).unwrap_or(14);
    let nsamp = opt.get("mc-n").and_then(|s| s.parse::<u64>().ok()).unwrap_or(1 << 20);
    let emd = opt.get("exact-max-d").and_then(|s| s.parse::<u32>().ok()).unwrap_or(24);
    let rows = run_parallel::<A>(&jobs, p, nthreads, nsamp, emd, seed);
    rows
}

/// Task 3: stress test. Cubes aligned to the schoolbook partial-product grid
/// (x free in a window [i0,i0+w), y free in [j0,j0+w), d = 2w), Z either a
/// contiguous window of z at every offset k0 ("aligned") or random ("random").
fn run_stress<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let ds = parse_list(opt.get("ds").map(|s| s.as_str()).unwrap_or("10,14,18,22"));
    let ells = parse_list(opt.get("ells").map(|s| s.as_str()).unwrap_or("1,2,4,6,8"));
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(7);
    let max_pairs = opt.get("max-pairs").and_then(|s| s.parse::<usize>().ok()).unwrap_or(400);
    let mut rng = Rng::new(seed ^ ((b as u64) << 8) ^ ((pk as u64) << 40));
    let mut jobs = Vec::new();
    for &d in &ds {
        let w = d / 2;
        if 2 * w != d || w == 0 || w > b {
            continue;
        }
        let mut pairs: Vec<(u32, u32)> = (0..=b - w).flat_map(|i0| (0..=b - w).map(move |j0| (i0, j0))).collect();
        // shuffle and cap
        for i in (1..pairs.len()).rev() {
            let j = rng.below(i as u64 + 1) as usize;
            pairs.swap(i, j);
        }
        pairs.truncate(max_pairs);
        for &(i0, j0) in &pairs {
            for fill in 0..3u8 {
                let free_x = window(b, i0, w);
                let free_y = window(b, j0, w);
                let mut cube = Cube::from_free(b, free_x, free_y, &mut rng);
                if fill == 1 {
                    cube.vx = 0;
                    cube.vy = 0;
                }
                if fill == 2 {
                    cube.vx = cube.fx;
                    cube.vy = cube.fy;
                }
                let mut items = Vec::new();
                for &ell in &ells {
                    if ell > b {
                        continue;
                    }
                    let n_k0 = (b - ell + 1) as usize;
                    let ks: Vec<u32> = if d <= 14 || n_k0 <= 12 {
                        (0..=b - ell).collect()
                    } else {
                        let mut v: Vec<u32> = (0..=b - ell).collect();
                        for i in (1..v.len()).rev() {
                            let j = rng.below(i as u64 + 1) as usize;
                            v.swap(i, j);
                        }
                        v.truncate(12);
                        v
                    };
                    for k0 in ks {
                        items.push(Item {
                            zm: window(b, k0, ell),
                            ell,
                            tag: 1,
                            fill,
                            c_rand: rng.mask(ell),
                        });
                    }
                    // encode (i0,j0,k0) for aligned rows in c_rand? keep c_rand random;
                    // grid offsets are recovered from fx/fy/zm.
                    for _ in 0..3 {
                        let zm = rng.subset(b, ell);
                        items.push(Item {
                            zm,
                            ell,
                            tag: 0,
                            fill,
                            c_rand: rng.mask(ell),
                        });
                    }
                }
                jobs.push(CubeJobs { b, pk, cube, items });
            }
        }
    }
    run_jobs::<A>(jobs, p, opt, seed)
}

/// Balanced regime d − ℓ = ⌊b/2⌋ (what the rectangle bound needs).
fn run_balanced<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(11);
    let cubes = opt.get("cubes").and_then(|s| s.parse::<u32>().ok()).unwrap_or(48);
    let mut rng = Rng::new(seed ^ ((b as u64) << 8) ^ ((pk as u64) << 40));
    let half = b / 2;
    let mut ells: Vec<u32> = vec![0, b / 8, b / 4, 3 * b / 8, half, (2 * b) / 3, (3 * b) / 4];
    ells.retain(|&e| e <= b);
    ells.sort();
    ells.dedup();
    let mut jobs = Vec::new();
    for &ell in &ells {
        let d = half + ell;
        if d > 2 * b {
            continue;
        }
        for _ in 0..cubes {
            let cube = random_cube(&mut rng, b, d);
            let zm = rng.subset(b, ell);
            jobs.push(CubeJobs {
                b,
                pk,
                cube,
                items: vec![Item {
                    zm,
                    ell,
                    tag: 0,
                    fill: 0,
                    c_rand: rng.mask(ell),
                }],
            });
        }
    }
    run_jobs::<A>(jobs, p, opt, seed)
}

/// Named adversarial families (tags; see README for definitions). Each family
/// is a single cube with one Z; the excess is the max over all patterns c.
fn run_families<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(3);
    let mut rng = Rng::new(seed ^ ((b as u64) << 8) ^ ((pk as u64) << 40));
    let all = mask_all(b);
    fn mk(
        b: u32,
        pk: u8,
        tag: u16,
        fx: u64,
        vx: u64,
        fy: u64,
        vy: u64,
        zm: u64,
        ell: u32,
        rng: &mut Rng,
    ) -> CubeJobs {
        CubeJobs {
            b,
            pk,
            cube: Cube::new(b, fx, vx, fy, vy),
            items: vec![Item {
                zm,
                ell,
                tag,
                fill: 0,
                c_rand: rng.mask(ell),
            }],
        }
    }
    let mut jobs = Vec::new();
    let t = b / 4; // ℓ_bal
    // F1 rotation, balanced: x = 2^t fixed, top t bits of y frozen, Z = [0,t), d = b − t.
    {
        let fy = window(b, b - t, t);
        let vy = rng.mask(b) & fy;
        jobs.push(mk(b, pk, 1, all, 1u64 << t, fy, vy, window(b, 0, t), t, &mut rng));
    }
    // F2 rotation, extreme: x = 2^(b−1), top b−2 bits of y frozen, Z = [0,b−2), d = 2.
    {
        let u = b - 2;
        let fy = window(b, 2, u);
        let vy = rng.mask(b) & fy;
        jobs.push(mk(b, pk, 2, all, 1u64 << (b - 1), fy, vy, window(b, 0, u), u, &mut rng));
    }
    // F4 complement rotation: x = p − 2^(b−1) (≡ −2^(b−1)), same y-cube and Z as F2.
    {
        let u = b - 2;
        let fy = window(b, 2, u);
        let vy = rng.mask(b) & fy;
        let x = p - (1u64 << (b - 1));
        if x > 0 && x < all {
            jobs.push(mk(b, pk, 4, all, x, fy, vy, window(b, 0, u), u, &mut rng));
        }
    }
    // F5 fixed quotient: x = X0 + 2^a x', y = Y0 + 2^a y' (X0 = Y0 > sqrt p),
    // free bits [a,a+m) each, Z = [0,a); ℓ = a = 2m − ⌊b/2⌋ (balanced).
    {
        let mut best: Option<(u32, u32, u64)> = None; // (a, m, X0)
        let sq = integer_sqrt(p);
        for m in 1..b {
            if 2 * m <= b / 2 || 2 * m - b / 2 >= b {
                continue;
            }
            let a = 2 * m - b / 2;
            if a + m >= b {
                continue;
            }
            let x0 = ((sq >> a) + 1) << a;
            let top = x0 + (1u64 << (a + m));
            if (top as u128) * (top as u128) < 2 * p as u128
                && (x0 as u128) * (x0 as u128) >= p as u128
            {
                best = Some((a, m, x0));
            }
        }
        if let Some((a, m, x0)) = best {
            let fz = all & !window(b, a, m);
            jobs.push(mk(b, pk, 5, fz, x0, fz, x0, window(b, 0, a), a, &mut rng));
        }
    }
    // F6 polynomial cube (Mersenne): x = 2^(b−1) + 2^a x', y likewise, so
    // z = 2^(b−2) + x' + y' + x'y' (no reduction carries); Z = [0,a).
    if pk == 2 {
        let mut best: Option<(u32, u32)> = None;
        for m in 1..b {
            if 2 * m <= b / 2 {
                continue;
            }
            let a = 2 * m - b / 2;
            if a + m < b - 1
                && (1u128 << (2 * (a + m))) + (1u128 << (a + m + 1)) + (1u128 << (b - 2)) < p as u128
            {
                best = Some((a, m));
            }
        }
        if let Some((a, m)) = best {
            let free = window(b, a, m);
            let fz = all & !free;
            let base = 1u64 << (b - 1);
            jobs.push(mk(b, pk, 6, fz, base, fz, base, window(b, 0, a), a, &mut rng));
        }
    }
    // F7 zero divisor (Mersenne): x = p = 2^b − 1 as a bit string (x ≡ 0 mod p),
    // y cube of dimension b − t, Z = [0,t).
    if pk == 2 {
        let free_y = window(b, 0, b - t);
        let cube = Cube::from_free(b, 0, free_y, &mut rng);
        jobs.push(CubeJobs {
            b,
            pk,
            cube: Cube { vx: all, ..cube },
            items: vec![Item {
                zm: window(b, 0, t),
                ell: t,
                tag: 7,
                fill: 0,
                c_rand: rng.mask(t),
            }],
        });
    }
    // F8 integer product on the free bits (Mersenne): x = 2^h u, y = 2^h v, z = u·v.
    if pk == 2 {
        let h = b / 2;
        let fz = all & !window(b, h, b - h);
        jobs.push(mk(b, pk, 8, fz, 0, fz, 0, window(b, 0, t), t, &mut rng));
    }
    // F9 low-bit-zero control: x ≡ 0 mod 2^t and y ≡ 0 mod 2^t (low t bits free
    // and zero-frozen... i.e. low t bits FREE, high parts frozen at random), Z = [0,t).
    {
        let fhx = window(b, t, b - t);
        let vx = rng.mask(b) & fhx;
        let vy = rng.mask(b) & fhx;
        let flo = window(b, 0, t);
        jobs.push(mk(b, pk, 9, all & !flo, vx, all & !flo, vy, window(b, 0, t), t, &mut rng));
    }
    // F10 high-bit-zero control: x = 2^(b−1) + x' with x' free in [0,t), y the same
    // (random p): z = 2^(2b−2) + 2^(b−1)(x'+y') + x'y' mod p; Z = [0,t).
    {
        let free = window(b, 0, t);
        let fz = all & !free;
        let base = 1u64 << (b - 1);
        jobs.push(mk(b, pk, 10, fz, base, fz, base, window(b, 0, t), t, &mut rng));
    }
    // F11 lead-D1: x ≡ 0, y free in its low b−t bits (top t frozen random), Z = [0,t) → e = t.
    {
        let cube = Cube::from_free(b, 0, window(b, 0, b - t), &mut rng);
        jobs.push(CubeJobs {
            b,
            pk,
            cube: Cube { vx: 0, ..cube },
            items: vec![Item { zm: window(b, 0, t), ell: t, tag: 11, fill: 0, c_rand: rng.mask(t) }],
        });
    }
    // F12 lead-D2: x,y < 2^(b/2) (top half frozen at 0) so x·y < p on the cube;
    // low t bits of each frozen → z_[0,t) constant, e = t. d = b − 2t.
    {
        let half_ = b / 2;
        let flo = window(b, 0, t);
        let fz = all & !window(b, t, half_ - t);
        let v = rng.mask(b) & flo;
        jobs.push(mk(b, pk, 12, fz, v, fz, v, window(b, 0, t), t, &mut rng));
    }
    // F13 lead-D2, balanced: x,y < 2^(b/2) free (d = b), Z = [0,t): e = O(log b) (c = 0).
    if pk == 2 || b <= 32 {
        let fz = all & !window(b, 0, b / 2);
        jobs.push(mk(b, pk, 13, fz, 0, fz, 0, window(b, 0, t), t, &mut rng));
    }
    // F2x rotation sweep (tags 20..): x = 2^j, top j' bits of y frozen, Z = [0,ℓ)
    // with ℓ = min(j, b/4); predicts e = min(j, j', ℓ) for Mersenne p (z = rotl(y, j)).
    {
        let mut idx = 0u16;
        for jj in [b / 8, b / 4, b / 2, 3 * b / 4, b - 1] {
            for jp in [0u32, b / 8, b / 4, b / 2] {
                let ell = jj.min(t);
                if ell == 0 {
                    continue;
                }
                let fy = window(b, b - jp, jp);
                let vy = rng.mask(b) & fy;
                jobs.push(mk(b, pk, 20 + idx, all, 1u64 << jj, fy, vy, window(b, 0, ell), ell, &mut rng));
                idx += 1;
            }
        }
    }
    jobs.retain(|cj| cj.items.iter().all(|it| it.ell <= b && it.ell < 64));
    run_jobs::<A>(jobs, p, opt, seed)
}

fn integer_sqrt(n: u64) -> u64 {
    let mut r = (n as f64).sqrt() as u64;
    while r > 0 && r.saturating_mul(r) > n {
        r -= 1;
    }
    while (r + 1).saturating_mul(r + 1) <= n {
        r += 1;
    }
    r
}

/// Targeted "small-x" cubes (the residual family of the random grid): every
/// frozen bit of x is 0 (x < 2^(d/2)); tag 30: y free in d/2 random positions
/// below the top bit (top bit frozen to 1, other frozen bits random);
/// tag 31: y also small (free low d/2 bits, zeros above). Random Z of ℓ bits.
fn run_smallx<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let ds = parse_list(opt.get("ds").map(|s| s.as_str()).unwrap_or("14,18,22"));
    let ell = opt.get("ell").and_then(|s| s.parse::<u32>().ok()).unwrap_or(8);
    let cubes = opt.get("cubes").and_then(|s| s.parse::<u32>().ok()).unwrap_or(64);
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(23);
    let nz = opt.get("nz").and_then(|s| s.parse::<u32>().ok()).unwrap_or(8);
    let mut rng = Rng::new(seed ^ ((b as u64) << 8) ^ ((pk as u64) << 40));
    let mut jobs = Vec::new();
    for &d in &ds {
        let k = d / 2;
        if 2 * k != d || k == 0 || k >= b {
            continue;
        }
        for tag in [30u16, 31u16] {
            for _ in 0..cubes {
                let free_x = window(b, 0, k);
                let free_y = if tag == 30 { rng.subset(b - 1, k) } else { window(b, 0, k) };
                let mut cube = Cube::from_free(b, free_x, free_y, &mut rng);
                cube.vx = 0;
                if tag == 30 {
                    cube.vy |= 1u64 << (b - 1);
                } else {
                    cube.vy = 0;
                }
                let mut items = Vec::new();
                for _ in 0..nz {
                    let zm = rng.subset(b, ell);
                    items.push(Item { zm, ell, tag, fill: 0, c_rand: rng.mask(ell) });
                }
                jobs.push(CubeJobs { b, pk, cube, items });
            }
        }
    }
    run_jobs::<A>(jobs, p, opt, seed)
}

/// Prints raw rows (for cross-checking against the Python reference).
fn run_dump<A: Arith>(b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(5);
    let cubes = opt.get("cubes").and_then(|s| s.parse::<u32>().ok()).unwrap_or(12) as usize;
    let d = opt.get("d").and_then(|s| s.parse::<u32>().ok()).unwrap_or(10);
    let ell = opt.get("ell").and_then(|s| s.parse::<u32>().ok()).unwrap_or(4);
    let mut rng = Rng::new(seed);
    let mut jobs = Vec::new();
    for _ in 0..cubes {
        let cube = random_cube(&mut rng, b, d);
        let zm = rng.subset(b, ell);
        jobs.push(CubeJobs {
            b,
            pk,
            cube,
            items: vec![Item {
                zm,
                ell,
                tag: 0,
                fill: 0,
                c_rand: rng.mask(ell),
            }],
        });
    }
    run_jobs::<A>(jobs, p, opt, seed)
}

fn parse_list(s: &str) -> Vec<u32> {
    s.split(',').filter_map(|t| t.trim().parse().ok()).collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        usage();
    }
    let mode = args[0].clone();
    let mut opt: HashMap<String, String> = HashMap::new();
    let mut i = 1;
    while i < args.len() {
        let a = &args[i];
        if let Some(key) = a.strip_prefix("--") {
            if i + 1 < args.len() && !args[i + 1].starts_with("--") {
                opt.insert(key.to_string(), args[i + 1].clone());
                i += 2;
            } else {
                opt.insert(key.to_string(), "1".to_string());
                i += 1;
            }
        } else {
            i += 1;
        }
    }
    let bits = parse_list(opt.get("bits").map(|s| s.as_str()).unwrap_or("12,16,20,24,31,40"));
    let kinds = parse_list(opt.get("kinds").map(|s| s.as_str()).unwrap_or("0,1,2"));
    let seed = opt.get("seed").and_then(|s| s.parse::<u64>().ok()).unwrap_or(1);
    if mode == "primes" {
        let mut v = Vec::new();
        for b in bits {
            for k in &kinds {
                if let Some(p) = prime_of_kind(*k as u8, b, seed) {
                    v.push(json!({"b": b, "kind": kind_name(*k as u8), "p": p, "hex": format!("{p:x}"), "c": (1u128 << b) as u64 - p}));
                }
            }
        }
        println!("{}", serde_json::to_string_pretty(&json!(v)).unwrap());
        return;
    }
    let topk = opt.get("topk").and_then(|s| s.parse::<usize>().ok()).unwrap_or(30);
    let mut all_rows = Vec::new();
    let mut primes = Vec::new();
    for b in bits {
        if b < 8 || b > 62 {
            continue;
        }
        for &k in &kinds {
            let pk = k as u8;
            let p = match prime_of_kind(pk, b, seed) {
                Some(p) => p,
                None => continue,
            };
            primes.push(json!({"b": b, "kind": kind_name(pk), "p": p, "c": (1u64 << b) - p}));
            let rows = if b <= 32 {
                dispatch::<Small>(mode.as_str(), b, pk, p, &opt)
            } else {
                dispatch::<Big>(mode.as_str(), b, pk, p, &opt)
            };
            let n_deg = rows.iter().filter(|r| r.fl & 7 != 0).count();
            eprintln!(
                "[{mode}] b={b} p={p} ({}) : {} rows ({} lead-degenerate)",
                kind_name(pk),
                rows.len(),
                n_deg
            );
            all_rows.extend(rows);
        }
    }
    if mode == "dump" {
        let raw: Vec<Value> = all_rows.iter().map(|r| row_json(r, r.e())).collect();
        let text = serde_json::to_string_pretty(&json!(raw)).unwrap();
        match opt.get("out") {
            Some(path) => std::fs::write(path, &text).expect("write output"),
            None => println!("{text}"),
        }
        return;
    }
    finish(mode.as_str(), all_rows, &json!(primes), &opt, topk);
}

fn dispatch<A: Arith>(mode: &str, b: u32, pk: u8, p: u64, opt: &HashMap<String, String>) -> Vec<Row> {
    match mode {
        "grid" => run_grid::<A>(b, pk, p, opt),
        "stress" => run_stress::<A>(b, pk, p, opt),
        "balanced" => run_balanced::<A>( b, pk, p, opt),
        "families" => run_families::<A>(b, pk, p, opt),
        "dump" => run_dump::<A>(b, pk, p, opt),
        "smallx" => run_smallx::<A>(b, pk, p, opt),
        _ => {
            usage();
            Vec::new()
        }
    }
}

fn usage() {
    eprintln!(
        "usage: nocon MODE [--bits 12,16,20,24,31,40] [--kinds 0,1,2] [--ds 10,14,18,22] \
         [--ells 1,2,4,6,8] [--cubes N] [--seed S] [--threads T] [--mc-n N] [--exact-max-d D] \
         [--max-pairs N] [--topk K] [--out FILE.json]\n\
         modes: grid | stress | balanced | families | smallx | dump | primes\n\
         kinds: 0 random b-bit prime, 1 = 2^b − c (smallest odd c), 2 = Mersenne (b=31,61), 3 = 2^b − c (c ≈ 2^(b/2)/3)"
    );
    std::process::exit(2);
}
