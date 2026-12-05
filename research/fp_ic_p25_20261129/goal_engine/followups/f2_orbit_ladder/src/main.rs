// F2 orbit-ladder: m = 4 pair-spectrum relation collector, three arms of equal factor-base size B.
// A: plain base (B smallest x with a point).  B: mu_6-orbit base (B/6 orbit reps expanded to 6 images,
// pair table canonicalised per orbit, one unknown per orbit).  C: multiplier control (B/6 generators
// expanded to {+-P,+-2P,+-3P}, one unknown per generator).  Counted group additions as in x34.
// Standalone; development check on a shared host; every number [pcc:unverified].
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::time::Instant;

// ---------------- SHA-256 (seed derivation) ----------------
fn sha256(msg: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];
    let mut h: [u32; 8] = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    let mut m = msg.to_vec();
    let bitlen = (msg.len() as u64) * 8;
    m.push(0x80);
    while m.len() % 64 != 56 { m.push(0); }
    m.extend_from_slice(&bitlen.to_be_bytes());
    for blk in m.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 { w[i] = u32::from_be_bytes([blk[4 * i], blk[4 * i + 1], blk[4 * i + 2], blk[4 * i + 3]]); }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ ((!v[4]) & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(K[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let mj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(mj);
            v[7] = v[6]; v[6] = v[5]; v[5] = v[4]; v[4] = v[3].wrapping_add(t1);
            v[3] = v[2]; v[2] = v[1]; v[1] = v[0]; v[0] = t1.wrapping_add(t2);
        }
        for i in 0..8 { h[i] = h[i].wrapping_add(v[i]); }
    }
    let mut out = [0u8; 32];
    for i in 0..8 { out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes()); }
    out
}
fn seed64(label: &str) -> u64 { let d = sha256(label.as_bytes()); u64::from_be_bytes([d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7]]) }

// ---------------- arithmetic ----------------
#[derive(Clone, Copy)]
struct Curve { p: u64, a: u64, b: u64 }
#[derive(Clone, Copy, PartialEq, Debug)]
struct Pt { x: u64, y: u64, inf: bool }
const INF: Pt = Pt { x: 0, y: 0, inf: true };

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, m: u64) -> u64 { self.next() % m }
}

fn inv(a: u64, m: u64) -> u64 {
    let (mut r0, mut r1) = (m as i64, a as i64);
    let (mut t0, mut t1) = (0i64, 1i64);
    while r1 != 0 { let q = r0 / r1; let t = r0 - q * r1; r0 = r1; r1 = t; let u = t0 - q * t1; t0 = t1; t1 = u; }
    if t0 < 0 { t0 += m as i64; }
    t0 as u64
}
fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64; b %= m;
    while e > 0 { if e & 1 == 1 { r = r * b % m; } b = b * b % m; e >>= 1; }
    r
}
fn isqrt(n: u64) -> u64 { let mut r = (n as f64).sqrt() as u64; while r * r > n { r -= 1; } while (r + 1) * (r + 1) <= n { r += 1; } r }
fn is_prime(n: u64) -> bool {
    if n < 2 { return false; }
    if n % 2 == 0 { return n == 2; }
    let mut d = 3; while d * d <= n { if n % d == 0 { return false; } d += 2; }
    true
}
fn sqrt_mod(v: u64, p: u64) -> Option<u64> {
    let v = v % p;
    if v == 0 { return Some(0); }
    if powmod(v, (p - 1) / 2, p) != 1 { return None; }
    if p % 4 == 3 { return Some(powmod(v, (p + 1) / 4, p)); }
    let mut q = p - 1; let mut s = 0; while q % 2 == 0 { q /= 2; s += 1; }
    let mut z = 2; while powmod(z, (p - 1) / 2, p) != p - 1 { z += 1; }
    let (mut m, mut c, mut t, mut r) = (s, powmod(z, q, p), powmod(v, q, p), powmod(v, (q + 1) / 2, p));
    while t != 1 {
        let mut i = 0; let mut tt = t; while tt != 1 { tt = tt * tt % p; i += 1; }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        m = i; c = b * b % p; t = t * c % p; r = r * b % p;
    }
    Some(r)
}

impl Curve {
    fn rhs(&self, x: u64) -> u64 { let p = self.p; ((x * x % p) * x % p + self.a * x % p + self.b) % p }
    fn neg(&self, q: Pt) -> Pt { if q.inf || q.y == 0 { q } else { Pt { x: q.x, y: self.p - q.y, inf: false } } }
    fn add(&self, a: Pt, b: Pt) -> Pt {
        if a.inf { return b; }
        if b.inf { return a; }
        let p = self.p;
        let lam = if a.x == b.x {
            if (a.y + b.y) % p == 0 { return INF; }
            (3 * a.x % p * a.x % p + self.a) % p * inv(2 * a.y % p, p) % p
        } else {
            (b.y + p - a.y) % p * inv((b.x + p - a.x) % p, p) % p
        };
        let x3 = (lam * lam % p + 2 * p - a.x - b.x) % p;
        let y3 = (lam * ((a.x + p - x3) % p) % p + p - a.y) % p;
        Pt { x: x3, y: y3, inf: false }
    }
    fn mul(&self, k: u64, q: Pt, cnt: &mut u64) -> Pt {
        let mut r = INF; let mut b = q; let mut k = k;
        while k > 0 {
            if k & 1 == 1 { r = self.add(r, b); *cnt += 1; }
            k >>= 1;
            if k > 0 { b = self.add(b, b); *cnt += 1; }
        }
        r
    }
    fn random_point(&self, rng: &mut Rng) -> Pt {
        loop {
            let x = rng.below(self.p);
            if let Some(y) = sqrt_mod(self.rhs(x), self.p) { if y != 0 { return Pt { x, y, inf: false }; } }
        }
    }
    fn bsgs(&self, pt: Pt, lo: u64, hi: u64) -> Vec<u64> {
        let w = hi - lo + 1; let s = isqrt(w) + 1;
        let mut tab: HashMap<u64, u32> = HashMap::with_capacity(s as usize * 2);
        let mut c = 0u64;
        let mut cur = INF;
        for j in 0..s {
            if j > 0 { tab.entry(cur.x << 32 | cur.y).or_insert(j as u32); }
            cur = self.add(cur, pt);
        }
        let sp = cur;
        let mut t = self.neg(self.mul(lo, pt, &mut c));
        let nsp = self.neg(sp);
        let mut out = vec![];
        for i in 0..=(w / s + 1) {
            if t.inf { out.push(lo + i * s); } else if let Some(&j) = tab.get(&(t.x << 32 | t.y)) { out.push(lo + i * s + j as u64); }
            t = self.add(t, nsp);
        }
        out.retain(|&m| m >= lo && m <= hi);
        out.sort(); out.dedup(); out
    }
    fn prime_order(&self, rng: &mut Rng) -> Option<(u64, Pt)> {
        let p = self.p; let w = 2 * isqrt(p) + 2;
        let (lo, hi) = (p + 1 - w, p + 1 + w);
        let g = self.random_point(rng);
        let mut cands = self.bsgs(g, lo, hi);
        let mut c = 0u64;
        for _ in 0..6 {
            if cands.len() <= 1 { break; }
            let q = self.random_point(rng);
            cands.retain(|&m| self.mul(m, q, &mut c).inf);
        }
        if cands.len() != 1 { return None; }
        let n = cands[0];
        if !is_prime(n) || n == p { return None; }
        for _ in 0..3 { let q = self.random_point(rng); if !self.mul(n, q, &mut c).inf { return None; } }
        if !self.mul(n, g, &mut c).inf { return None; }
        Some((n, g))
    }
}

// ---------------- curve cell ----------------
struct Cell {
    c: Curve, n: u64, g: Pt, zeta: [u64; 3], lam: u64, lam_adds: u64, bits: u32, cseed: u64, tries: u64,
}

fn find_cell(bits: u32, cseed: u64) -> Cell {
    let mut rng = Rng(cseed);
    let top = 1u64 << bits;
    let mut p = top - rng.below(1u64 << (bits - 4));
    let mut tries = 0u64;
    loop {
        while !(p % 3 == 1 && is_prime(p)) { p -= 1; }
        // a prime p has only six twist orders; try 40 random b, then move to the next prime
        for _ in 0..40 {
            tries += 1;
            let b = 1 + rng.below(p - 1);
            let c = Curve { p, a: 0, b };
            if let Some((n, g)) = c.prime_order(&mut rng) {
                if n % 3 != 1 { continue; }
                let mut z = 0; for gg in 2..p { let t = powmod(gg, (p - 1) / 3, p); if t != 1 { z = t; break; } }
                let zeta = [1, z, z * z % p];
                let d = match sqrt_mod(n - 3, n) { Some(d) => d, None => continue };
                let i2 = inv(2, n);
                let cands = [((n - 1 + d) % n) * i2 % n, ((n - 1 + n - d) % n) * i2 % n];
                let psig = Pt { x: z * g.x % p, y: g.y, inf: false };
                let mut cnt = 0u64; let mut lam = 0u64;
                for &l in &cands { if c.mul(l, g, &mut cnt) == psig { lam = l; break; } }
                if lam == 0 { continue; }
                return Cell { c, n, g, zeta, lam, lam_adds: cnt, bits, cseed, tries };
            }
        }
        p -= 1;
    }
}

// ---------------- tables ----------------
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Arm { A, B, C }
impl Arm { fn name(&self) -> &'static str { match self { Arm::A => "A_plain", Arm::B => "B_orbit", Arm::C => "C_mult" } } }

#[derive(Clone, Copy)]
struct Ent { x: u32, y: u32, key: u32, i: u16, j: u16, ui: i8, uj: i8 }
struct Tab { arm: Arm, p: u64, ent: Vec<Ent>, ht: Vec<u64>, shift: u32, setup: u64, setup_red: u64, nunk: usize, bsz: usize, zeta: [u64; 3], probes: usize }

fn hsh(x: u32, shift: u32) -> usize { ((x as u64).wrapping_mul(0x9E3779B97F4A7C15) >> shift) as usize }

fn factor_base(c: &Curve, b: usize) -> Vec<Pt> {
    let mut fb = vec![]; let mut x = 0u64;
    while fb.len() < b {
        if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
            if y != 0 { let y = y.min(c.p - y); fb.push(Pt { x, y, inf: false }); }
        }
        x += 1;
    }
    fb
}
fn orbit_reps(c: &Curve, b0: usize) -> Vec<Pt> {
    let p = c.p; let mut seen: HashSet<u64> = HashSet::new();
    let mut fb = vec![]; let mut x = 0u64;
    while fb.len() < b0 {
        if let Some(y) = sqrt_mod(c.rhs(x), p) {
            if y != 0 {
                let cx = x * x % p * x % p;
                if seen.insert(cx) { let y = y.min(p - y); fb.push(Pt { x, y, inf: false }); }
            }
        }
        x += 1;
    }
    fb
}
fn ucomp(a: i8, b: i8) -> i8 { let (a, b) = (a as u8, b as u8); ((((a / 2) + (b / 2)) % 3) * 2 + ((a % 2) ^ (b % 2))) as i8 }
fn ucoef(u: i8) -> (i16, i16) { // unit zeta^k * (+-1) as a + b*omega, omega^2 = -1 - omega
    let u = u as u8; let (k, s) = (u / 2, u % 2);
    let (a, b) = [(1i16, 0i16), (0, 1), (-1, -1)][k as usize];
    if s == 1 { (-a, -b) } else { (a, b) }
}
fn coef(arm: Arm, u: i8) -> (i16, i16) { match arm { Arm::B => ucoef(u), _ => (u as i16, 0) } }

fn finish_table(arm: Arm, p: u64, mut ent: Vec<Ent>, setup: u64, setup_red: u64, nunk: usize, bsz: usize, zeta: [u64; 3], probes_mult: usize) -> Tab {
    ent.sort_unstable_by_key(|e| e.key);
    let mut distinct = 0usize; for k in 0..ent.len() { if k == 0 || ent[k].key != ent[k - 1].key { distinct += 1; } }
    let bits = ((2 * distinct.max(1)) as f64).log2().ceil() as u32 + 1;
    let mut ht = vec![0u64; 1usize << bits]; let shift = 64 - bits; let mask = (1usize << bits) - 1;
    let mut k = 0;
    while k < ent.len() {
        let x = ent[k].key; let mut h = hsh(x, shift);
        while ht[h] != 0 { h = (h + 1) & mask; }
        ht[h] = ((x as u64 + 1) << 32) | k as u64;
        while k < ent.len() && ent[k].key == x { k += 1; }
    }
    let probes = ent.len() * probes_mult;
    Tab { arm, p, ent, ht, shift, setup, setup_red, nunk, bsz, zeta, probes }
}

fn build_table(cell: &Cell, arm: Arm, bsz: usize) -> Tab {
    let c = &cell.c; let p = c.p;
    match arm {
        Arm::A => {
            let fb = factor_base(c, bsz);
            let mut adds = 0u64; let mut ent = Vec::with_capacity(2 * bsz * (bsz - 1));
            for i in 0..bsz { for j in (i + 1)..bsz { for s in 0..4u8 {
                let pi = if s & 1 == 1 { c.neg(fb[i]) } else { fb[i] };
                let pj = if s & 2 == 2 { c.neg(fb[j]) } else { fb[j] };
                let q = c.add(pi, pj); adds += 1;
                if q.inf { continue; }
                ent.push(Ent { x: q.x as u32, y: q.y as u32, key: q.x as u32, i: i as u16, j: j as u16,
                    ui: if s & 1 == 1 { -1 } else { 1 }, uj: if s & 2 == 2 { -1 } else { 1 } });
            } } }
            let red = adds / 2;
            finish_table(arm, p, ent, adds, red, bsz, bsz, cell.zeta, 1)
        }
        Arm::C => {
            let b0 = bsz / 6; let fb = factor_base(c, b0);
            let mut adds = 0u64;
            let mut mp: Vec<[Pt; 4]> = vec![]; // index m = 1..3
            for &q in &fb { let q2 = c.add(q, q); adds += 1; let q3 = c.add(q2, q); adds += 1; mp.push([INF, q, q2, q3]); }
            let pre = adds;
            let mut ent = Vec::with_capacity(18 * b0 * (b0 - 1));
            let mults: [i8; 6] = [-3, -2, -1, 1, 2, 3];
            for i in 0..b0 { for j in (i + 1)..b0 { for &ai in &mults { for &cj in &mults {
                let pi = if ai < 0 { c.neg(mp[i][(-ai) as usize]) } else { mp[i][ai as usize] };
                let pj = if cj < 0 { c.neg(mp[j][(-cj) as usize]) } else { mp[j][cj as usize] };
                let q = c.add(pi, pj); adds += 1;
                if q.inf { continue; }
                ent.push(Ent { x: q.x as u32, y: q.y as u32, key: q.x as u32, i: i as u16, j: j as u16, ui: ai, uj: cj });
            } } } }
            let red = pre + (adds - pre) / 2;
            finish_table(arm, p, ent, adds, red, b0, bsz, cell.zeta, 1)
        }
        Arm::B => {
            let b0 = bsz / 6; let fb = orbit_reps(c, b0);
            let mut adds = cell.lam_adds; let lam_adds = adds;
            let mut ent = Vec::with_capacity(6 * b0 * (b0 - 1) / 2);
            for i in 0..b0 { for j in (i + 1)..b0 { for u in 0..6i8 {
                let (k, s) = ((u / 2) as usize, u % 2);
                let pj = Pt { x: fb[j].x * cell.zeta[k] % p, y: if s == 1 { p - fb[j].y } else { fb[j].y }, inf: false };
                let q = c.add(fb[i], pj); adds += 1;
                if q.inf { continue; }
                let key = (q.x * q.x % p * q.x % p) as u32;
                ent.push(Ent { x: q.x as u32, y: q.y as u32, key, i: i as u16, j: j as u16, ui: 0, uj: u });
            } } }
            let _ = lam_adds;
            finish_table(arm, p, ent, adds, adds, b0, bsz, cell.zeta, 6)
        }
    }
}

impl Tab {
    #[inline]
    fn lookup(&self, x: u32) -> (usize, usize) {
        let mask = self.ht.len() - 1; let mut h = hsh(x, self.shift);
        loop {
            let s = self.ht[h];
            if s == 0 { return (0, 0); }
            if (s >> 32) == x as u64 + 1 {
                let st = (s & 0xffff_ffff) as usize; let mut e = st;
                while e < self.ent.len() && self.ent[e].key == x { e += 1; }
                return (st, e);
            }
            h = (h + 1) & mask;
        }
    }
}

// ---------------- rows ----------------
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct Key { idx: [u16; 4], ca: [i16; 4], cb: [i16; 4] }
struct Row { key: Key, a: u64, b: u64 }

fn mk_key(t: &mut [(u16, i16, i16); 4]) -> Option<Key> {
    t.sort();
    let mut m: Vec<(u16, i16, i16)> = vec![];
    for &(i, a, b) in t.iter() { if let Some(l) = m.last_mut() { if l.0 == i { l.1 += a; l.2 += b; continue; } } m.push((i, a, b)); }
    m.retain(|t| t.1 != 0 || t.2 != 0);
    if m.is_empty() { return None; }
    let mut k = Key { idx: [u16::MAX; 4], ca: [0; 4], cb: [0; 4] };
    for (q, t) in m.iter().enumerate() { k.idx[q] = t.0; k.ca[q] = t.1; k.cb[q] = t.2; }
    Some(k)
}

#[derive(Default, Clone)]
struct Stats { probe_adds: u64, lookups: u64, checks: u64, hits: u64, canon: u64, scalings: u64, dup_hits: u64, degenerate: u64 }

fn probe_query(c: &Curve, t: &Tab, r: Pt, a: u64, b: u64, rows: &mut Vec<Row>, st: &mut Stats) {
    let p = c.p; const CH: usize = 512;
    let mut set: HashSet<Key> = HashSet::new();
    let mut dx = [0u64; CH]; let mut pre = [0u64; CH];
    let mut px = [0u64; CH]; let mut py = [0u64; CH]; let mut ei = [0usize; CH]; let mut wv = [0i8; CH];
    let mut base = 0usize;
    while base < t.probes {
        let end = (base + CH).min(t.probes); let n = end - base;
        let mut acc = 1u64;
        for k in 0..n {
            let q = base + k;
            if t.arm == Arm::B {
                let e = q / 6; let w = (q % 6) as i8; let (kk, s) = ((w / 2) as usize, w % 2);
                let en = &t.ent[e];
                px[k] = en.x as u64 * t.zeta[kk] % p; py[k] = if s == 1 { p - en.y as u64 } else { en.y as u64 };
                ei[k] = e; wv[k] = w; st.scalings += 1;
            } else {
                let en = &t.ent[q]; px[k] = en.x as u64; py[k] = en.y as u64; ei[k] = q; wv[k] = 0;
            }
            let d = (px[k] + p - r.x) % p; dx[k] = d; pre[k] = acc;
            if d != 0 { acc = acc * d % p; }
        }
        let mut ia = inv(acc, p);
        for k in (0..n).rev() {
            st.probe_adds += 1;
            let tp: Pt;
            if dx[k] == 0 {
                tp = c.add(r, c.neg(Pt { x: px[k], y: py[k], inf: false }));
                if tp.inf { continue; }
            } else {
                let id = ia * pre[k] % p; ia = ia * dx[k] % p;
                let lam = (2 * p - py[k] - r.y) % p * id % p;
                let x3 = (lam * lam % p + 2 * p - r.x - px[k]) % p;
                let y3 = (lam * ((r.x + p - x3) % p) % p + p - r.y) % p;
                tp = Pt { x: x3, y: y3, inf: false };
            }
            let e = &t.ent[ei[k]];
            st.lookups += 1;
            if t.arm == Arm::B {
                st.canon += 1;
                let key = (tp.x * tp.x % p * tp.x % p) as u32;
                let (s0, s1) = t.lookup(key);
                for q in s0..s1 {
                    st.checks += 1;
                    let f = &t.ent[q];
                    let mut kk = 3usize;
                    for m in 0..3 { if tp.x == (f.x as u64) * t.zeta[m] % p { kk = m; break; } }
                    if kk == 3 { st.degenerate += 1; continue; }
                    let s: i8 = if tp.y == f.y as u64 { 0 } else if tp.y == p - f.y as u64 { 1 } else { st.degenerate += 1; continue };
                    let v = (kk as i8) * 2 + s; let w = wv[k];
                    st.hits += 1;
                    let mut terms = [(e.i, 0i16, 0i16); 4];
                    let us = [(e.i, ucomp(w, e.ui)), (e.j, ucomp(w, e.uj)), (f.i, ucomp(v, f.ui)), (f.j, ucomp(v, f.uj))];
                    for (z, &(i, u)) in us.iter().enumerate() { let (ca, cb) = ucoef(u); terms[z] = (i, ca, cb); }
                    match mk_key(&mut terms) { Some(key) => { if set.insert(key.clone()) { rows.push(Row { key, a, b }); } else { st.dup_hits += 1; } } None => st.degenerate += 1 }
                }
            } else {
                let (s0, s1) = t.lookup(tp.x as u32);
                for q in s0..s1 {
                    st.checks += 1;
                    let f = &t.ent[q];
                    if f.y as u64 == tp.y {
                        st.hits += 1;
                        let mut terms = [(e.i, e.ui as i16, 0i16), (e.j, e.uj as i16, 0), (f.i, f.ui as i16, 0), (f.j, f.uj as i16, 0)];
                        match mk_key(&mut terms) { Some(key) => { if set.insert(key.clone()) { rows.push(Row { key, a, b }); } else { st.dup_hits += 1; } } None => st.degenerate += 1 }
                    }
                }
            }
        }
        base = end;
    }
}

// ---------------- dense LA mod n ----------------
struct Bar { n: u64, m: u64 }
impl Bar {
    fn new(n: u64) -> Bar { Bar { n, m: ((1u128 << 64) / n as u128) as u64 } }
    #[inline] fn red(&self, x: u64) -> u64 { let q = ((x as u128 * self.m as u128) >> 64) as u64; let mut r = x.wrapping_sub(q.wrapping_mul(self.n)); if r >= self.n { r -= self.n; } r }
}
struct LaOut { rank: usize, ring_ops: u64, invs: u64, dval: Option<u64> }

fn eliminate(rows: &[Row], bcols: usize, n: u64, lam: u64) -> LaOut {
    let nc = bcols + 1; let w = nc + 1; let nr = rows.len();
    let br = Bar::new(n);
    let mut m = vec![0u64; nr * w];
    for (r, row) in rows.iter().enumerate() {
        for k in 0..4 {
            if row.key.idx[k] != u16::MAX {
                let v = (row.key.ca[k] as i64 + row.key.cb[k] as i64 * lam as i64).rem_euclid(n as i64) as u64;
                m[r * w + row.key.idx[k] as usize] = v;
            }
        }
        m[r * w + bcols] = (n - row.b % n) % n;
        m[r * w + nc] = row.a % n;
    }
    let (mut ops, mut invs) = (0u64, 0u64);
    let mut rank = 0usize; let mut dval: Option<u64> = None;
    for col in 0..nc {
        if rank >= nr { break; }
        let mut pr = None;
        for r in rank..nr { if m[r * w + col] != 0 { pr = Some(r); break; } }
        let pr = match pr { Some(x) => x, None => continue };
        if pr != rank { for k in 0..w { m.swap(pr * w + k, rank * w + k); } }
        let pv = m[rank * w + col]; let ip = inv(pv, n); invs += 1;
        for k in col..w { m[rank * w + k] = br.red(m[rank * w + k] * ip); } ops += (w - col) as u64;
        let (top, bot) = m.split_at_mut((rank + 1) * w);
        let prow = &top[rank * w..];
        for r in 0..(nr - rank - 1) {
            let row = &mut bot[r * w..(r + 1) * w];
            let f = row[col]; if f == 0 { continue; }
            let nf = n - f;
            for k in (col + 1)..w { row[k] = br.red(row[k] + nf * prow[k]); }
            row[col] = 0; ops += (w - col - 1) as u64;
        }
        if col == bcols { dval = Some(m[rank * w + nc]); }
        rank += 1;
    }
    LaOut { rank, ring_ops: ops, invs, dval }
}

// ---------------- per-target run ----------------
struct TRes { queries: u64, rows: usize, rank: usize, ncols: usize, solved: Option<bool>, st: Stats, ring_ops: u64, invs: u64, wall_probe: f64, wall_rank: f64, retries: u32, status: &'static str, d: u64, verify_adds: u64, thr0: usize }

fn run_target(cell: &Cell, t: &Tab, tseed: u64, qcap: u64) -> TRes {
    let (c, n, g) = (&cell.c, cell.n, cell.g);
    let lam = if t.arm == Arm::B { cell.lam } else { 0 };
    let u = t.nunk; let mut rng = Rng(tseed);
    let d = 1 + rng.below(n - 1);
    let mut tmp = 0u64; let qpt = c.mul(d, g, &mut tmp);
    let mut thr = (1.05 * u as f64).ceil() as usize + 10; let thr0 = thr;
    let mut rows: Vec<Row> = vec![]; let mut st = Stats::default();
    let mut queries = 0u64; let mut retries = 0u32;
    let (mut wp, mut wr) = (0f64, 0f64); let (mut ops, mut invs) = (0u64, 0u64);
    let mut rank = 0usize; let ncols = u + 1;
    let mut status = "FAIL_QUERY_CAP"; let mut solved = None; let mut vadds = 0u64;
    loop {
        while (rows.len() < thr || queries < 2) && queries < qcap {
            let a = 1 + rng.below(n - 1); let bb = 1 + rng.below(n - 1);
            let ra = c.mul(a, g, &mut tmp); let rb = c.mul(bb, qpt, &mut tmp);
            let r = c.add(ra, rb);
            if r.inf { continue; }
            let t0 = Instant::now();
            probe_query(c, t, r, a, bb, &mut rows, &mut st);
            wp += t0.elapsed().as_secs_f64();
            queries += 1;
        }
        if rows.len() < thr || queries < 2 {
            let t0 = Instant::now(); let la = eliminate(&rows, u, n, lam); wr += t0.elapsed().as_secs_f64();
            ops += la.ring_ops; invs += la.invs; rank = la.rank; status = "FAIL_RANK_QUERY_CAP"; break;
        }
        let t0 = Instant::now(); let la = eliminate(&rows, u, n, lam); wr += t0.elapsed().as_secs_f64();
        ops += la.ring_ops; invs += la.invs; rank = la.rank;
        if let Some(dd) = la.dval {
            status = "OK";
            let gd = c.mul(dd, g, &mut vadds);
            solved = Some(dd == d && gd == qpt);
            break;
        }
        retries += 1; thr = rows.len() + 1;
    }
    TRes { queries, rows: rows.len(), rank, ncols, solved, st, ring_ops: ops, invs, wall_probe: wp, wall_rank: wr, retries, status, d, verify_adds: vadds, thr0 }
}

#[allow(clippy::too_many_arguments)]
fn emit(out: &mut File, cellname: &str, rep: u32, tier: &str, cell: &Cell, t: &Tab, tgt: u32, tseed: u64, r: &TRes, wall_setup: f64) {
    let line = format!("{{\"cell\":\"{}\",\"replicate\":{},\"tier\":\"{}\",\"arm\":\"{}\",\"bits\":{},\"target\":{},\"p\":{},\"b\":{},\"n\":{},\"G\":[{},{}],\"zeta\":{},\"lambda\":{},\"B\":{},\"unknowns\":{},\"entries\":{},\"probes_per_query\":{},\"curve_seed\":{},\"target_seed\":{},\"planted_d\":{},\"queries\":{},\"rows\":{},\"row_threshold0\":{},\"rank\":{},\"ncols\":{},\"rank_retries\":{},\"status\":\"{}\",\"solved\":{},\"additions_setup\":{},\"additions_setup_negfree\":{},\"additions_probe\":{},\"lookups\":{},\"canon_ops\":{},\"scalings\":{},\"point_checks\":{},\"hits\":{},\"dup_hits\":{},\"degenerate\":{},\"ring_mults\":{},\"inversions_la\":{},\"verify_additions\":{},\"wall_setup_s\":{:.4},\"wall_probe_s\":{:.4},\"wall_rank_s\":{:.4}}}\n",
        cellname, rep, tier, t.arm.name(), cell.bits, tgt, cell.c.p, cell.c.b, cell.n, cell.g.x, cell.g.y, cell.zeta[1], cell.lam, t.bsz, t.nunk, t.ent.len(), t.probes, cell.cseed, tseed, r.d, r.queries, r.rows, r.thr0, r.rank, r.ncols, r.retries, r.status,
        match r.solved { Some(true) => "true", Some(false) => "false", None => "null" },
        t.setup, t.setup_red, r.st.probe_adds, r.st.lookups, r.st.canon, r.st.scalings, r.st.checks, r.st.hits, r.st.dup_hits, r.st.degenerate, r.ring_ops, r.invs, r.verify_adds, wall_setup, r.wall_probe, r.wall_rank);
    out.write_all(line.as_bytes()).unwrap();
}

fn bsize_for(n: u64) -> usize { let b = 1.5 * (n as f64).powf(1.0 / 3.0); (((b / 6.0).round() as usize).max(2)) * 6 }

fn tseed(bits: u32, tag: &str, tg: u32) -> u64 { seed64(&format!("fp_ic_p25:F2:{}:{}{}", bits, tag, tg)) }

fn run_cell(out: &mut File, cellname: &str, rep: u32, tier: &str, cell: &Cell, bsz: usize, ntar: u32, tag: &str, qcap: u64, log: &mut dyn FnMut(String)) {
    for arm in [Arm::A, Arm::B, Arm::C] {
        let t0 = Instant::now(); let t = build_table(cell, arm, bsz); let ws = t0.elapsed().as_secs_f64();
        for tg in 0..ntar {
            let ts = tseed(cell.bits, tag, tg);
            let r = run_target(cell, &t, ts, qcap);
            emit(out, cellname, rep, tier, cell, &t, tg, ts, &r, ws);
        }
        log(format!("{} {} B={} unk={} entries={} probes/q={} setup={} done t={:.1}s", cellname, arm.name(), t.bsz, t.nunk, t.ent.len(), t.probes, t.setup, t0.elapsed().as_secs_f64()));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(|s| s.as_str()) == Some("seeds") {
        for l in &args[2..] { println!("{} {:016x} {}", l, seed64(l), seed64(l)); }
        return;
    }
    let outp = args.get(1).cloned().unwrap_or("rows.jsonl".into());
    let ntar: u32 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(10);
    let bits_list: Vec<u32> = args.get(3).map(|s| s.split(',').filter_map(|x| x.parse().ok()).collect()).unwrap_or(vec![16, 18, 20, 22, 24]);
    let mut out = File::create(&outp).unwrap();
    let t_all = Instant::now();
    let mut log = |s: String| { eprintln!("[{:.1}s] {}", t_all.elapsed().as_secs_f64(), s); };
    let mut cells: Vec<Cell> = vec![];
    for &k in &bits_list {
        let cseed = seed64(&format!("fp_ic_p25:F2:{}:curve", k));
        let cell = find_cell(k, cseed);
        let bsz = bsize_for(cell.n);
        log(format!("k={} p={} b={} n={} tries={} B={} zeta={} lambda={} cseed={:016x}", k, cell.c.p, cell.c.b, cell.n, cell.tries, bsz, cell.zeta[1], cell.lam, cell.cseed));
        let tier = if k <= 24 { "primary" } else { "extension" };
        run_cell(&mut out, &format!("ladder_{}", k), 0, tier, &cell, bsz, ntar, "target", 20000, &mut log);
        cells.push(cell);
    }
    // A/A on the 2^20 cell: identical code and seeds, second replicate
    if let Some(cell) = cells.iter().find(|c| c.bits == 20) {
        let bsz = bsize_for(cell.n);
        run_cell(&mut out, "AA_20", 1, "control", cell, bsz, ntar, "target", 20000, &mut log);
    }
    // negative control: B = 12 (B/6 = 2 generators/orbits), 3 targets, capped queries
    if let Some(cell) = cells.iter().find(|c| c.bits == 20) {
        run_cell(&mut out, "neg_B12", 0, "control", cell, 12, 3, "neg", 2000, &mut log);
    }
    log("total done".into());
}
