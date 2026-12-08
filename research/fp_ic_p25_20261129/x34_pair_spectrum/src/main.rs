// X34 pair-spectrum pipeline ladder. Standalone. Development check, shared host. All numbers unverified.
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::time::Instant;

mod paired;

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
fn mix(a: u64, b: u64) -> u64 { let mut r = Rng(a ^ b.wrapping_mul(0xD6E8FEB86659FD93)); r.next(); r.next() }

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

impl Curve {
    fn rhs(&self, x: u64) -> u64 { let p = self.p; ((x * x % p) * x % p + self.a * x % p + self.b) % p }
    fn on(&self, q: Pt) -> bool { q.inf || (q.y * q.y % self.p == self.rhs(q.x)) }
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
    fn sqrt(&self, v: u64) -> Option<u64> {
        let p = self.p;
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
    fn random_point(&self, rng: &mut Rng) -> Pt {
        loop {
            let x = rng.below(self.p);
            if let Some(y) = self.sqrt(self.rhs(x)) { if y != 0 { return Pt { x, y, inf: false }; } }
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
        let sp = cur; // s*P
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
    // returns (n, G) if the group order is prime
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

// ---------- pair spectrum ----------
#[derive(Clone, Copy)]
struct Ent { x: u32, y: u32, i: u16, j: u16, s: u8 } // s bit0: P_i negated, bit1: P_j negated
struct Table { b: usize, d: usize, ent: Vec<Ent>, ht: Vec<u64>, shift: u32, setup_adds: u64, wall: f64 }

fn hsh(x: u32, shift: u32) -> usize { ((x as u64).wrapping_mul(0x9E3779B97F4A7C15) >> shift) as usize }

fn factor_base(c: &Curve, b: usize) -> Vec<Pt> {
    let mut fb = vec![]; let mut x = 0u64;
    while fb.len() < b {
        if let Some(y) = c.sqrt(c.rhs(x)) {
            if y != 0 { let y = y.min(c.p - y); fb.push(Pt { x, y, inf: false }); }
        }
        x += 1;
    }
    fb
}

fn build_table(c: &Curve, b: usize) -> Table {
    let t0 = Instant::now();
    let fb = factor_base(c, b);
    let mut adds = 0u64;
    let mut ent: Vec<Ent> = Vec::with_capacity(2 * b * (b - 1));
    for i in 0..b { for j in (i + 1)..b { for s in 0..4u8 {
        let pi = if s & 1 == 1 { c.neg(fb[i]) } else { fb[i] };
        let pj = if s & 2 == 2 { c.neg(fb[j]) } else { fb[j] };
        let q = c.add(pi, pj); adds += 1;
        assert!(!q.inf);
        ent.push(Ent { x: q.x as u32, y: q.y as u32, i: i as u16, j: j as u16, s });
    } } }
    ent.sort_unstable_by_key(|e| e.x);
    let mut distinct = 0usize; for k in 0..ent.len() { if k == 0 || ent[k].x != ent[k - 1].x { distinct += 1; } }
    let bits = ((2 * distinct) as f64).log2().ceil() as u32 + 1;
    let mut ht = vec![0u64; 1usize << bits]; let shift = 64 - bits; let mask = (1usize << bits) - 1;
    let mut k = 0;
    while k < ent.len() {
        let x = ent[k].x; let mut h = hsh(x, shift);
        while ht[h] != 0 { h = (h + 1) & mask; }
        ht[h] = ((x as u64 + 1) << 32) | k as u64;
        while k < ent.len() && ent[k].x == x { k += 1; }
    }
    Table { b, d: ent.len(), ent, ht, shift, setup_adds: adds, wall: t0.elapsed().as_secs_f64() }
}

impl Table {
    #[inline]
    fn lookup(&self, x: u32) -> (usize, usize) {
        let mask = self.ht.len() - 1; let mut h = hsh(x, self.shift);
        loop {
            let s = self.ht[h];
            if s == 0 { return (0, 0); }
            if (s >> 32) == x as u64 + 1 {
                let st = (s & 0xffff_ffff) as usize; let mut e = st;
                while e < self.ent.len() && self.ent[e].x == x { e += 1; }
                return (st, e);
            }
            h = (h + 1) & mask;
        }
    }
}

type Key = ([u16; 4], [i8; 4]);
#[derive(Clone, Debug, PartialEq, Eq)]
struct Row { key: Key, a: u64, b: u64 }

fn canon(e: &Ent, f: &Ent) -> Key {
    let mut v: Vec<(u16, i8)> = vec![
        (e.i, if e.s & 1 == 1 { -1 } else { 1 }), (e.j, if e.s & 2 == 2 { -1 } else { 1 }),
        (f.i, if f.s & 1 == 1 { -1 } else { 1 }), (f.j, if f.s & 2 == 2 { -1 } else { 1 })];
    v.sort();
    let mut m: Vec<(u16, i8)> = vec![];
    for (i, s) in v { if let Some(l) = m.last_mut() { if l.0 == i { l.1 += s; continue; } } m.push((i, s)); }
    m.retain(|t| t.1 != 0);
    let mut idx = [u16::MAX; 4]; let mut co = [0i8; 4];
    for (k, t) in m.iter().enumerate() { idx[k] = t.0; co[k] = t.1; }
    (idx, co)
}

#[derive(Default, Clone)]
struct Stats { probe_adds: u64, lookups: u64, checks: u64, hits: u64, to_thr: u64, denominators: u64 }

// one query: all D probes
fn probe_query<const SHARE_DENOMINATORS: bool>(c: &Curve, t: &Table, r: Pt, a: u64, b: u64, set: &mut HashSet<Key>, rows: &mut Vec<Row>, st: &mut Stats, thr: usize, rows_before: usize) {
    let p = c.p; const CH: usize = 512;
    let mut dx = [0u64; CH]; let mut pre = [0u64; CH];
    let mut base = 0usize;
    while base < t.ent.len() {
        let end = (base + CH).min(t.ent.len()); let n = end - base;
        let mut acc = 1u64;
        for k in 0..n {
            let e = &t.ent[base + k];
            let d = (e.x as u64 + p - r.x) % p;
            dx[k] = d;
            pre[k] = if SHARE_DENOMINATORS && k > 0 && dx[k - 1] == d {
                pre[k - 1]
            } else {
                acc
            };
            if d != 0 && (!SHARE_DENOMINATORS || k == 0 || dx[k - 1] != d) {
                acc = acc * d % p;
                st.denominators += 1;
            }
        }
        let mut ia = inv(acc, p);
        let mut shared_inverse = 0;
        for k in (0..n).rev() {
            let e = t.ent[base + k];
            st.probe_adds += 1;
            let tp: Pt;
            if dx[k] == 0 {
                tp = c.add(r, c.neg(Pt { x: e.x as u64, y: e.y as u64, inf: false }));
                if tp.inf { continue; }
            } else {
                if !SHARE_DENOMINATORS || k + 1 == n || dx[k + 1] != dx[k] {
                    shared_inverse = ia * pre[k] % p;
                    ia = ia * dx[k] % p;
                }
                let id = shared_inverse;
                let lam = (2 * p - e.y as u64 - r.y) % p * id % p;
                let x3 = (lam * lam % p + 2 * p - r.x - e.x as u64) % p;
                let y3 = (lam * ((r.x + p - x3) % p) % p + p - r.y) % p;
                tp = Pt { x: x3, y: y3, inf: false };
            }
            st.lookups += 1;
            let (s0, s1) = t.lookup(tp.x as u32);
            for q in s0..s1 {
                st.checks += 1;
                let f = &t.ent[q];
                if f.y as u64 == tp.y { // full point check passed: R = e + f
                    st.hits += 1;
                    let key = canon(&e, f);
                    if set.insert(key) {
                        rows.push(Row { key, a, b });
                        if rows_before + rows.len() == thr && st.to_thr == 0 { st.to_thr = st.probe_adds; }
                    }
                }
            }
        }
        base = end;
    }
}

// ---------- dense linear algebra mod n ----------
struct Bar { n: u64, m: u64 }
impl Bar {
    fn new(n: u64) -> Bar { Bar { n, m: ((1u128 << 64) / n as u128) as u64 } }
    #[inline] fn red(&self, x: u64) -> u64 { let q = ((x as u128 * self.m as u128) >> 64) as u64; let mut r = x.wrapping_sub(q.wrapping_mul(self.n)); if r >= self.n { r -= self.n; } r }
}
struct LaOut { rank: usize, ring_ops: u64, invs: u64, dval: Option<u64> }

fn eliminate(rows: &[Row], bcols: usize, n: u64, want_solution: bool) -> LaOut {
    let nc = bcols + 1; let w = nc + 1; let nr = rows.len();
    let br = Bar::new(n);
    let mut m = vec![0u64; nr * w];
    for (r, row) in rows.iter().enumerate() {
        for k in 0..4 { if row.key.0[k] != u16::MAX { let co = row.key.1[k]; m[r * w + row.key.0[k] as usize] = if co >= 0 { co as u64 } else { n - (-co) as u64 }; } }
        m[r * w + bcols] = (n - row.b % n) % n;
        m[r * w + nc] = row.a % n;
    }
    let (mut ops, mut invs) = (0u64, 0u64);
    let mut rank = 0usize; let mut pivcols = vec![]; let mut dval: Option<u64> = None;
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
        pivcols.push(col); rank += 1;
    }
    let _ = want_solution;
    LaOut { rank, ring_ops: ops, invs, dval }
}

// ---------- per-target run ----------
struct TRes { queries: u64, rows: usize, rank: usize, ncols: usize, solved: Option<bool>, st: Stats, ring_ops: u64, invs: u64, wall_probe: f64, wall_rank: f64, retries: u32, status: &'static str, d: u64, rows_trace: Vec<usize>, verify_adds: u64, thr0: usize, residual_adds: u64 }

fn run_target(c: &Curve, t: &Table, n: u64, g: Pt, tseed: u64, solve: bool, qcap: u64) -> TRes {
    let b = t.b; let mut rng = Rng(tseed);
    let d = 1 + rng.below(n - 1);
    let mut tmp = 0u64; let qpt = c.mul(d, g, &mut tmp);
    tmp = 0; // Public target generation is outside the measured solve.
    let mut thr = (1.05 * b as f64).ceil() as usize + 10; let thr0 = thr;
    let mut rows: Vec<Row> = vec![]; let mut st = Stats::default();
    let mut queries = 0u64; let mut trace = vec![]; let mut retries = 0u32;
    let (mut wp, mut wr) = (0f64, 0f64); let (mut ops, mut invs) = (0u64, 0u64);
    let mut rank = 0usize; let ncols = b + 1;
    let mut status = "FAIL_QUERY_CAP"; let mut solved = None; let mut vadds = 0u64;
    let mut set: HashSet<Key>;
    // set is per-query (rows from different queries have distinct right-hand sides)
    loop {
        while (rows.len() < thr || queries < 2) && queries < qcap {
            let a = 1 + rng.below(n - 1); let bb = 1 + rng.below(n - 1);
            let ra = c.mul(a, g, &mut tmp); let rb = c.mul(bb, qpt, &mut tmp);
            let r = c.add(ra, rb);
            tmp += 1;
            if r.inf { continue; }
            set = HashSet::new();
            let t0 = Instant::now(); let before = rows.len();
            let mut newrows = vec![];
            probe_query::<false>(c, t, r, a, bb, &mut set, &mut newrows, &mut st, thr, before);
            wp += t0.elapsed().as_secs_f64();
            rows.extend(newrows); queries += 1;
            if queries <= 64 { trace.push(rows.len()); }
        }
        if rows.len() < thr || queries < 2 { // query cap hit
            let t0 = Instant::now(); let la = eliminate(&rows, b, n, false); wr += t0.elapsed().as_secs_f64();
            ops += la.ring_ops; invs += la.invs; rank = la.rank; status = "FAIL_RANK_QUERY_CAP"; break;
        }
        let t0 = Instant::now(); let la = eliminate(&rows, b, n, solve); wr += t0.elapsed().as_secs_f64();
        ops += la.ring_ops; invs += la.invs; rank = la.rank;
        if let Some(dd) = la.dval {
            status = "OK";
            let gd = c.mul(dd, g, &mut vadds);
            solved = Some(dd == d && gd == qpt);
            break;
        }
        retries += 1; thr = rows.len() + 1;
    }
    TRes { queries, rows: rows.len(), rank, ncols, solved, st, ring_ops: ops, invs, wall_probe: wp, wall_rank: wr, retries, status, d, rows_trace: trace, verify_adds: vadds, thr0, residual_adds: tmp }
}

struct Cell<'a> { out: &'a mut File }
fn emit(out: &mut File, cell: &str, rep: u32, c: &Curve, n: u64, g: Pt, t: &Table, tgt: u32, cseed: u64, tseed: u64, r: &TRes) {
    let trace: Vec<String> = r.rows_trace.iter().map(|x| x.to_string()).collect();
    let line = format!("{{\"cell\":\"{}\",\"replicate\":{},\"target\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"G\":[{},{}],\"B\":{},\"D\":{},\"curve_seed\":{},\"target_seed\":{},\"planted_d\":{},\"queries\":{},\"rows\":{},\"row_threshold0\":{},\"rank\":{},\"ncols\":{},\"rank_retries\":{},\"status\":\"{}\",\"solved\":{},\"additions_setup\":{},\"additions_probe\":{},\"additions_probe_to_threshold\":{},\"lookups\":{},\"point_checks\":{},\"hits\":{},\"ring_mults\":{},\"inversions_la\":{},\"verify_additions\":{},\"wall_setup_s\":{:.4},\"wall_probe_s\":{:.4},\"wall_rank_s\":{:.4},\"rows_after_query\":[{}]}}\n",
        cell, rep, tgt, c.p, c.a, c.b, n, g.x, g.y, t.b, t.d, cseed, tseed, r.d, r.queries, r.rows, r.thr0, r.rank, r.ncols, r.retries, r.status,
        match r.solved { Some(true) => "true", Some(false) => "false", None => "null" },
        t.setup_adds, r.st.probe_adds, r.st.to_thr, r.st.lookups, r.st.checks, r.st.hits, r.ring_ops, r.invs, r.verify_adds, t.wall, r.wall_probe, r.wall_rank, trace.join(","));
    out.write_all(line.as_bytes()).unwrap();
}

fn find_curve(p: u64, cseed: u64) -> (Curve, u64, Pt, u64) {
    let mut rng = Rng(cseed); let mut tries = 0u64;
    loop {
        tries += 1;
        let a = rng.below(p); let b = rng.below(p);
        if (4 * (a * a % p * a % p) % p + 27 * (b * b % p) % p) % p == 0 { continue; }
        let c = Curve { p, a, b };
        if let Some((n, g)) = c.prime_order(&mut rng) { return (c, n, g, tries); }
    }
}
fn prime_below(mut x: u64) -> u64 { while !is_prime(x) { x -= 1; } x }

fn fit(xs: &[f64], ys: &[f64], tcrit: f64) -> (f64, f64, f64) {
    let n = xs.len() as f64; let mx = xs.iter().sum::<f64>() / n; let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - mx).powi(2)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let s = sxy / sxx; let ic = my - s * mx;
    let sse: f64 = xs.iter().zip(ys).map(|(x, y)| (y - ic - s * x).powi(2)).sum();
    let se = (sse / (n - 2.0) / sxx).sqrt();
    (s, s - tcrit * se, s + tcrit * se)
}

const FIX: (u64, u64, u64, u64, (u64, u64)) = (2147483647, 847514846, 2087444724, 2147446831, (625037715, 2100627251));
const MASTER: u64 = 0x5833_3400_0000_0001;

fn fixture() -> (Curve, u64, Pt) {
    let c = Curve { p: FIX.0, a: FIX.1, b: FIX.2 }; let g = Pt { x: FIX.4 .0, y: FIX.4 .1, inf: false };
    assert!(c.on(g)); let mut t = 0; assert!(c.mul(FIX.3, g, &mut t).inf); assert!(is_prime(FIX.3));
    (c, FIX.3, g)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("all");
    if mode == "paired" {
        paired::run(&args[2..]);
        return;
    }
    let ntar_big: u32 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(10);
    let mut out = File::create(if mode == "ref" { "rows_ref.jsonl" } else { "rows.jsonl" }).unwrap();
    let (fc, fn_, fg) = fixture();
    let t_all = Instant::now();

    // ---- reference check ----
    {
        let t = build_table(&fc, 677);
        eprintln!("ref: setup adds {} (D={}), wall {:.2}s", t.setup_adds, t.d, t.wall);
        let mut tot = vec![];
        for tg in 0..10u32 {
            let ts = mix(mix(MASTER, 1), tg as u64);
            let r = run_target(&fc, &t, fn_, fg, ts, tg == 0, 5000);
            eprintln!("ref target {} queries {} rows {} rank {}/{} adds {} to_thr {} solved {:?}", tg, r.queries, r.rows, r.rank, r.ncols, t.setup_adds + r.st.probe_adds, r.st.to_thr, r.solved);
            emit(&mut out, "ref_B677", 0, &fc, fn_, fg, &t, tg, 0, ts, &r);
            tot.push(t.setup_adds + r.st.probe_adds);
        }
        let _ = tot;
    }
    if mode == "ref" { return; }

    // ---- cell (a) theta ----
    for &b in &[128usize, 256, 512, 1024, 2048] {
        let t = build_table(&fc, b);
        for tg in 0..ntar_big {
            let ts = mix(mix(MASTER, 100 + b as u64), tg as u64);
            let r = run_target(&fc, &t, fn_, fg, ts, false, 20000);
            emit(&mut out, "a_theta", 0, &fc, fn_, fg, &t, tg, 0, ts, &r);
        }
        eprintln!("a B={} done t={:.1}s", b, t_all.elapsed().as_secs_f64());
    }
    // ---- cell (b) B ladder + A/A ----
    for &b in &[677usize, 900, 1200, 1500] {
        let t = build_table(&fc, b);
        let reps = if b == 677 { 2 } else { 1 };
        for rep in 0..reps {
            for tg in 0..10u32 {
                let ts = mix(mix(MASTER, 200 + b as u64), tg as u64);
                let r = run_target(&fc, &t, fn_, fg, ts, b == 677 && tg == 0 && rep == 0, 20000);
                emit(&mut out, if rep == 0 { "b_ladder" } else { "b_AA_B677" }, rep, &fc, fn_, fg, &t, tg, 0, ts, &r);
            }
        }
        eprintln!("b B={} done t={:.1}s", b, t_all.elapsed().as_secs_f64());
    }
    // ---- cell (c) prime ladder ----
    for &k in &[21u32, 23, 25, 27, 29, 31] {
        let p = prime_below((1u64 << k) - if k == 31 { 0 } else { 0 });
        let p = if k == 31 { 2147483647 } else { p };
        let cseed = mix(MASTER, 300 + k as u64);
        let (c, n, g, tries) = find_curve(p, cseed);
        let b = (1.5 * (n as f64).powf(1.0 / 3.0)).round() as usize;
        eprintln!("c k={} p={} curve a={} b={} n={} tries={} B={}", k, p, c.a, c.b, n, tries, b);
        let t = build_table(&c, b);
        for tg in 0..ntar_big {
            let ts = mix(mix(MASTER, 400 + k as u64), tg as u64);
            let r = run_target(&c, &t, n, g, ts, tg == 0, 20000);
            emit(&mut out, "c_prime_ladder", 0, &c, n, g, &t, tg, cseed, ts, &r);
        }
        eprintln!("c k={} done t={:.1}s", k, t_all.elapsed().as_secs_f64());
    }
    // ---- negative control ----
    {
        let t = build_table(&fc, 32);
        for tg in 0..3u32 {
            let ts = mix(mix(MASTER, 500), tg as u64);
            let r = run_target(&fc, &t, fn_, fg, ts, false, 20000);
            eprintln!("neg target {} status {} rows {} rank {}/{} queries {}", tg, r.status, r.rows, r.rank, r.ncols, r.queries);
            emit(&mut out, "neg_B32", 0, &fc, fn_, fg, &t, tg, 0, ts, &r);
        }
    }
    let _ = fit(&[1.0, 2.0, 3.0], &[1.0, 2.0, 3.1], 3.0);
    eprintln!("total wall {:.1}s", t_all.elapsed().as_secs_f64());
}
