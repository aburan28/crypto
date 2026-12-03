#![recursion_limit = "512"]
//! Special-j solving-degree study (LEAD-STR-special-j-ic-semaev), 2026-12-02.
//!
//! For each draw: one j=0 curve (a=0), one j=1728 curve (b=0), and for each of
//! them two independent generic-j curves with the SAME group order N (A/A arm),
//! plus a singular cusp "curve" (a=b=0, the maximal monomial drop) as a
//! detector-sensitivity arm. The decomposition system is the prime-field
//! Petit–Kosters–Messeng Kummer-tower system of `examples/pkm_tower_pilot.rs`
//! (`summation`, `--controls tower`, reduced presentation), rebuilt here from
//! the same formulas. Instruments, included verbatim from `src/`:
//!   - `hky_fp_tower::fall_degrees` : the mutant (HKY) closure V_{F,c}:
//!     operational first fall degree and last fall degree d_F;
//!   - `f4_fp_tower::f4_tower`     : F4 on the tower quotient: solving degree D,
//!     matrix sizes and the counted F_p multiply-adds.
//!
//! Usage: special_j_degree SEED DRAWS "m:tmin:tmax,..." CMAX BUDGET_S [planted]
//!
//! FOLLOW-UP VARIANT (followup/AMENDMENT_LOCAL.md). Additive changes only; with
//! none of the env vars below set and m = 2 / random targets, every row is the
//! frozen binary's row plus the extra fields "variant" and "limits".
//!   SPECIALJ_ARMS=J0,G0a,...   run only these arms (arm index, hence the target
//!                              stream [4,d,m,t,arm], is unchanged)
//!   SPECIALJ_HKY_BUDGET_S=n    closure budget per c (default: BUDGET_S)
//!   SPECIALJ_HKY_MAX_ENTRIES=n closure echelon entry cap (default 600e6)
//!   SPECIALJ_F4_MAX_DENSE=n    F4 reducer-block cap (default none)
//!   planted with m >= 3        target x(P1+...+Pm), x(Pi) in V (chain-consistent)
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde_json::json;
use special_j_degree::cryptanalysis::f4_fp_tower::{
    f4_tower, free_of, mask_of, RPoly, SquareRule, TowerF4Options, TowerRing,
};
use special_j_degree::cryptanalysis::hky_fp_tower::{
    fall_degrees, HkyLimits, HkyRing, NfPoly, MAX_FREE as HKY_MAX_FREE,
};
use std::collections::HashMap;
use std::time::{Duration, Instant};

const P: u64 = 2_013_265_921; // P1 = 15·2^27 + 1, the prime_fall_degree_20261027 prime

fn mulm(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn addm(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn subm(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn powm(mut b: u64, mut e: u64) -> u64 {
    let mut r = 1;
    b %= P;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, b);
        }
        b = mulm(b, b);
        e >>= 1;
    }
    r
}
fn invm(a: u64) -> u64 {
    powm(a, P - 2)
}
fn neg(a: u64) -> u64 {
    (P - a % P) % P
}
fn legendre(a: u64) -> i32 {
    if a % P == 0 {
        return 0;
    }
    if powm(a, (P - 1) / 2) == 1 {
        1
    } else {
        -1
    }
}
fn sqrtm(a: u64) -> Option<u64> {
    // Tonelli–Shanks
    if a == 0 {
        return Some(0);
    }
    if legendre(a) != 1 {
        return None;
    }
    let (mut q, mut s) = (P - 1, 0u32);
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2;
    while legendre(z) != -1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (s, powm(z, q), powm(a, q), powm(a, (q + 1) / 2));
    while t != 1 {
        let mut i = 0;
        let mut tt = t;
        while tt != 1 {
            tt = mulm(tt, tt);
            i += 1;
        }
        let b = powm(c, 1u64 << (m - i - 1));
        m = i;
        c = mulm(b, b);
        t = mulm(t, c);
        r = mulm(r, b);
    }
    Some(r)
}

// ── curve arithmetic (affine, short Weierstrass) ──
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum Pt {
    O,
    A(u64, u64),
}
#[derive(Clone, Copy, Debug)]
struct Curve {
    a: u64,
    b: u64,
}
impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        addm(addm(mulm(mulm(x, x), x), mulm(self.a, x)), self.b)
    }
    fn add(&self, p: Pt, q: Pt) -> Pt {
        match (p, q) {
            (Pt::O, _) => q,
            (_, Pt::O) => p,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                let l = if x1 == x2 {
                    if addm(y1, y2) == 0 {
                        return Pt::O;
                    }
                    mulm(addm(mulm(3, mulm(x1, x1)), self.a), invm(mulm(2, y1)))
                } else {
                    mulm(subm(y2, y1), invm(subm(x2, x1)))
                };
                let x3 = subm(subm(mulm(l, l), x1), x2);
                let y3 = subm(mulm(l, subm(x1, x3)), y1);
                Pt::A(x3, y3)
            }
        }
    }
    fn mul(&self, mut k: u64, p: Pt) -> Pt {
        let (mut r, mut b) = (Pt::O, p);
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, b);
            }
            b = self.add(b, b);
            k >>= 1;
        }
        r
    }
    fn random_point(&self, rng: &mut StdRng) -> Pt {
        loop {
            let x = rng.gen_range(0..P);
            if let Some(y) = sqrtm(self.rhs(x)) {
                if y == 0 {
                    continue;
                }
                let y = if rng.gen::<bool>() { y } else { neg(y) };
                return Pt::A(x, y);
            }
        }
    }
    fn disc_ok(&self) -> bool {
        // 4a^3 + 27b^2 != 0
        addm(mulm(4, powm(self.a, 3)), mulm(27, mulm(self.b, self.b))) != 0
    }
}

fn isqrt(n: u64) -> u64 {
    let mut r = (n as f64).sqrt() as u64;
    while r * r > n {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= n {
        r += 1;
    }
    r
}
fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut f = Vec::new();
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            f.push(d);
            while n % d == 0 {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        f.push(n);
    }
    f
}
/// Exact order of P given a multiple M with [M]P = O.
fn point_order(c: &Curve, pt: Pt, m: u64) -> u64 {
    let mut o = m;
    for q in prime_factors(m) {
        while o % q == 0 && c.mul(o / q, pt) == Pt::O {
            o /= q;
        }
    }
    o
}
/// Group order, proven: BSGS for an M in the Hasse interval with [M]P = O,
/// then the exact order of P; if ord(P) > 4√p the multiple in the interval is
/// unique. Retries with fresh points otherwise.
fn group_order(c: &Curve, rng: &mut StdRng) -> u64 {
    let s = isqrt(P) + 1;
    let lo = P + 1 - 2 * s;
    let width = 4 * s + 1;
    let m = isqrt(width) + 1;
    loop {
        let pt = c.random_point(rng);
        // baby steps j·P, j = 0..m
        let mut baby: HashMap<Pt, u64> = HashMap::new();
        let mut q = Pt::O;
        for j in 0..m {
            baby.entry(q).or_insert(j);
            q = c.add(q, pt);
        }
        let step = c.mul(m, pt);
        let neg_step = match step {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, neg(y)),
        };
        // want lo + i·m + j ≡ 0 ⇒ -(lo + i m) P = j P
        let mut g = match c.mul(lo, pt) {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, neg(y)),
        };
        let mut found = None;
        for i in 0..=m {
            if let Some(&j) = baby.get(&g) {
                let cand = lo + i * m + j;
                if cand >= lo && cand < lo + width {
                    found = Some(cand);
                    break;
                }
            }
            g = c.add(g, neg_step);
        }
        let Some(mm) = found else { continue };
        let o = point_order(c, pt, mm);
        if o > 4 * s {
            // unique multiple of o in the interval
            let k = (lo + o - 1) / o * o;
            assert!(k + o >= lo + width);
            return k;
        }
    }
}
fn has_order(c: &Curve, n: u64, rng: &mut StdRng) -> bool {
    let pt = c.random_point(rng);
    if c.mul(n, pt) != Pt::O {
        return false;
    }
    let s = isqrt(P) + 1;
    let o = point_order(c, pt, n);
    o > 4 * s
}

// ── the system ──
#[derive(Clone, Copy)]
enum Slot {
    Tower(usize), // block i: x = g·y_{i t}
    Free(usize),  // u_k
    Const(u64),
}

/// S₃ = (x1−x2)²x3² − 2((x1+x2)(x1x2+a)+2b)x3 + (x1x2−a)² − 4b(x1+x2)
fn s3_terms(a: u64, b: u64) -> Vec<([u32; 3], u64)> {
    let m2 = neg(2);
    vec![
        ([2, 0, 2], 1),
        ([1, 1, 2], m2),
        ([0, 2, 2], 1),
        ([2, 1, 1], m2),
        ([1, 2, 1], m2),
        ([1, 0, 1], mulm(m2, a)),
        ([0, 1, 1], mulm(m2, a)),
        ([0, 0, 1], neg(mulm(4, b))),
        ([2, 2, 0], 1),
        ([1, 1, 0], mulm(m2, a)),
        ([0, 0, 0], mulm(a, a)),
        ([1, 0, 0], neg(mulm(4, b))),
        ([0, 1, 0], neg(mulm(4, b))),
    ]
}

fn s3_raw(
    slots: [Slot; 3],
    a: u64,
    b: u64,
    g: u64,
    t: usize,
    n_tower: usize,
    n_free: usize,
) -> Vec<(Vec<u32>, u64)> {
    let mut out = Vec::new();
    for (e, c) in s3_terms(a, b) {
        if c == 0 {
            continue;
        }
        let mut ex = vec![0u32; n_tower + n_free];
        let mut coef = c;
        for (k, s) in slots.iter().enumerate() {
            match *s {
                Slot::Tower(i) => {
                    ex[i * t] += e[k];
                    coef = mulm(coef, powm(g, e[k] as u64));
                }
                Slot::Free(u) => ex[n_tower + u] += e[k],
                Slot::Const(v) => coef = mulm(coef, powm(v, e[k] as u64)),
            }
        }
        if coef != 0 {
            out.push((ex, coef));
        }
    }
    out
}

fn kummer_rules(m: usize, t: usize) -> Vec<SquareRule> {
    let mut r = Vec::new();
    for blk in 0..m {
        for j in 0..t {
            if j + 1 < t {
                r.push(SquareRule { next: Some((blk * t + j + 1) as u8), a: 0, b: 1, c: 0, d: 0 });
            } else {
                r.push(SquareRule { next: None, a: 0, b: 0, c: 0, d: 1 });
            }
        }
    }
    r
}

fn build_system(m: usize, t: usize, a: u64, b: u64, g: u64, x_r: u64) -> (TowerRing, Vec<RPoly>) {
    let n_tower = m * t;
    let n_free = m.saturating_sub(2);
    let ring = TowerRing::new(P, kummer_rules(m, t), n_free);
    let mut raws = Vec::new();
    if m == 2 {
        raws.push(s3_raw([Slot::Tower(0), Slot::Tower(1), Slot::Const(x_r)], a, b, g, t, n_tower, n_free));
    } else {
        raws.push(s3_raw([Slot::Tower(0), Slot::Tower(1), Slot::Free(0)], a, b, g, t, n_tower, n_free));
        for k in 1..m - 2 {
            raws.push(s3_raw([Slot::Free(k - 1), Slot::Tower(k + 1), Slot::Free(k)], a, b, g, t, n_tower, n_free));
        }
        raws.push(s3_raw([Slot::Free(m - 3), Slot::Tower(m - 1), Slot::Const(x_r)], a, b, g, t, n_tower, n_free));
    }
    let polys = raws.iter().map(|r| ring.from_raw(r)).filter(|p| !p.is_empty()).collect();
    (ring, polys)
}

fn to_nf(p: &RPoly) -> NfPoly {
    p.monos
        .iter()
        .zip(&p.coefs)
        .map(|(&mo, &c)| {
            let f = free_of(mo);
            let mut ff = [0u8; HKY_MAX_FREE];
            for (i, &e) in f.iter().enumerate() {
                ff[i] = e;
            }
            (mask_of(mo), ff, c as u64)
        })
        .collect()
}

/// Deterministic derived seed: SplitMix64 over (master, labels).
fn derive(master: u64, labels: &[u64]) -> u64 {
    let mut z = master;
    for &l in labels {
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_add(l.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
    }
    z
}

fn root_of_unity(t: usize, rng: &mut StdRng) -> u64 {
    loop {
        let h = rng.gen_range(2..P);
        if powm(h, (P - 1) / 2) == P - 1 {
            return powm(h, (P - 1) >> t);
        }
    }
}

fn jinv_class(c: &Curve) -> &'static str {
    if !c.disc_ok() {
        "cusp"
    } else if c.a == 0 {
        "j0"
    } else if c.b == 0 {
        "j1728"
    } else {
        "generic"
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let seed: u64 = args[1].parse().unwrap();
    let draws: u64 = args[2].parse().unwrap();
    let cells: Vec<(usize, usize, usize)> = args[3]
        .split(',')
        .map(|s| {
            let v: Vec<usize> = s.split(':').map(|x| x.parse().unwrap()).collect();
            (v[0], v[1], v[2])
        })
        .collect();
    let cmax: u32 = args[4].parse().unwrap();
    let budget = Duration::from_secs(args[5].parse().unwrap());
    let planted_mode = args.get(6).map(|s| s == "planted").unwrap_or(false);
    let envu = |k: &str| std::env::var(k).ok().and_then(|v| v.parse::<u64>().ok());
    let arm_filter: Option<Vec<String>> = std::env::var("SPECIALJ_ARMS")
        .ok()
        .map(|v| v.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect());
    let hky_budget = envu("SPECIALJ_HKY_BUDGET_S").map(Duration::from_secs).unwrap_or(budget);
    let hky_max_entries = envu("SPECIALJ_HKY_MAX_ENTRIES");
    let f4_max_dense = envu("SPECIALJ_F4_MAX_DENSE");

    // Amendment 1: SPECIALJ_DRAW_FROM skips earlier draws (streams are per-draw, so
    // draw d is bit-identical whatever the range).
    let from: u64 = std::env::var("SPECIALJ_DRAW_FROM").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    for d in from..draws {
        // ── curves for this draw (shared by every cell) ──
        let mut crng = StdRng::seed_from_u64(derive(seed, &[1, d]));
        let b0 = crng.gen_range(1..P);
        let j0 = Curve { a: 0, b: b0 };
        let n0 = group_order(&j0, &mut crng);
        let a1 = crng.gen_range(1..P);
        let j1728 = Curve { a: a1, b: 0 };
        let n1 = group_order(&j1728, &mut crng);
        let find = |n: u64, rng: &mut StdRng| -> (Curve, u64) {
            let mut tries = 0u64;
            loop {
                tries += 1;
                let c = Curve { a: rng.gen_range(1..P), b: rng.gen_range(1..P) };
                if !c.disc_ok() {
                    continue;
                }
                if has_order(&c, n, rng) {
                    // second, independent confirmation by BSGS
                    assert_eq!(group_order(&c, rng), n);
                    return (c, tries);
                }
            }
        };
        let mut grng = StdRng::seed_from_u64(derive(seed, &[2, d]));
        let (g0a, ta) = find(n0, &mut grng);
        let (g0b, tb) = find(n0, &mut grng);
        let (g1a, tc) = find(n1, &mut grng);
        let (g1b, td) = find(n1, &mut grng);
        let cusp = Curve { a: 0, b: 0 };
        let arms: Vec<(&str, Curve, u64)> = vec![
            ("J0", j0, n0),
            ("G0a", g0a, n0),
            ("G0b", g0b, n0),
            ("J1728", j1728, n1),
            ("G1a", g1a, n1),
            ("G1b", g1b, n1),
            ("CUSP", cusp, 0),
        ];
        eprintln!(
            "draw {d}: N0={n0} N1={n1} search tries {ta},{tb},{tc},{td}"
        );
        for &(m, tmin, tmax) in &cells {
            for t in tmin..=tmax {
                // tower shared by every arm of this (draw, m, t)
                let mut trng = StdRng::seed_from_u64(derive(seed, &[3, d, t as u64]));
                let zeta = root_of_unity(t, &mut trng);
                let g = trng.gen_range(2..P);
                for (ai, (name, curve, n)) in arms.iter().enumerate() {
                    if let Some(f) = &arm_filter {
                        if !f.iter().any(|x| x == name) {
                            continue;
                        }
                    }
                    eprintln!("start draw {d} m {m} t {t} arm {name}");
                    let arm_t0 = Instant::now();
                    let mut xrng = StdRng::seed_from_u64(derive(seed, &[4, d, m as u64, t as u64, ai as u64]));
                    // target: abscissa of a random point (cusp: random x on y^2=x^3)
                    let (x_r, planted_ok) = if planted_mode && m == 2 {
                        // R = P1 + P2 with x(P_i) in V = g·μ_{2^t}
                        let mut pts = Vec::new();
                        let mut k = 0u64;
                        while pts.len() < 2 && k < (1 << t) {
                            let x = mulm(g, powm(zeta, xrng.gen_range(0..1u64 << t)));
                            if let Some(y) = sqrtm(curve.rhs(x)) {
                                if y != 0 {
                                    pts.push(Pt::A(x, y));
                                }
                            }
                            k += 1;
                        }
                        if pts.len() < 2 {
                            continue;
                        }
                        match curve.add(pts[0], pts[1]) {
                            Pt::A(x, _) => (x, true),
                            Pt::O => continue,
                        }
                    } else if planted_mode && m >= 3 {
                        // R = P1 + ... + Pm with x(P_i) in V; every partial sum != O,
                        // so the chain S3(x1,x2,u0),...,S3(u_{m-3},x_m,x_R) has the
                        // solution u_k = x(P1+...+P_{k+2}).
                        let mut found = None;
                        'outer: for _attempt in 0..256 {
                            let mut pts = Vec::new();
                            let mut tries = 0u64;
                            while pts.len() < m && tries < 64 * m as u64 {
                                tries += 1;
                                let x = mulm(g, powm(zeta, xrng.gen_range(0..1u64 << t)));
                                if let Some(y) = sqrtm(curve.rhs(x)) {
                                    if y != 0 {
                                        let y = if xrng.gen::<bool>() { y } else { neg(y) };
                                        pts.push(Pt::A(x, y));
                                    }
                                }
                            }
                            if pts.len() < m {
                                continue;
                            }
                            let mut acc = pts[0];
                            for q in &pts[1..] {
                                acc = curve.add(acc, *q);
                                if acc == Pt::O {
                                    continue 'outer;
                                }
                            }
                            if let Pt::A(x, _) = acc {
                                found = Some(x);
                                break;
                            }
                        }
                        match found {
                            Some(x) => (x, true),
                            None => continue,
                        }
                    } else if *name == "CUSP" {
                        loop {
                            let x = xrng.gen_range(1..P);
                            if legendre(curve.rhs(x)) == 1 {
                                break (x, false);
                            }
                        }
                    } else {
                        match curve.random_point(&mut xrng) {
                            Pt::A(x, _) => (x, false),
                            Pt::O => unreachable!(),
                        }
                    };
                    let (ring, polys) = build_system(m, t, curve.a, curve.b, g, x_r);
                    let support: usize = polys.iter().map(|p| p.len()).sum();
                    let degs: Vec<u32> = polys.iter().map(|p| p.degree()).collect();
                    // HKY / mutant closure
                    let hring = HkyRing::new(P, ring.rules.clone(), ring.n_free);
                    let gens: Vec<NfPoly> = polys.iter().map(to_nf).collect();
                    let mut lim = HkyLimits { budget: hky_budget, ..HkyLimits::default() };
                    if let Some(e) = hky_max_entries {
                        lim.max_entries = e;
                    }
                    let t0 = Instant::now();
                    let fd = fall_degrees(&hring, &gens, 1, cmax, &lim);
                    let hky_s = t0.elapsed().as_secs_f64();
                    let last = fd.closures.last().unwrap();
                    let censored = last.censored.clone();
                    let hky_muladds: u64 = fd.closures.iter().map(|c| c.muladds).sum();
                    let hky_cols_last = last.cols as u64;
                    let hky_dims_last = last.dims.clone();
                    // F4 on the tower ring
                    let mut opts = TowerF4Options::new(4 * cmax.max(8)).with_budget(budget);
                    if let Some(x) = f4_max_dense {
                        opts.max_dense = Some(x);
                    }
                    let t1 = Instant::now();
                    let rep = f4_tower(&polys, &ring, &opts);
                    let f4_s = t1.elapsed().as_secs_f64();
                    let row = json!({
                        "seed": seed, "draw": d, "arm": name, "jclass": jinv_class(curve),
                        "a": curve.a, "b": curve.b, "N": n, "p": P,
                        "m": m, "t": t, "base_size": 1u64 << t, "g": g, "zeta": zeta, "x_r": x_r,
                        "planted": planted_mode, "planted_ok": planted_ok,
                        "n_tower": ring.n_tower(), "n_free": ring.n_free,
                        "input_support": support, "input_degrees": degs,
                        "ffd": fd.first_fall, "dF": fd.last_fall, "falls": fd.falls,
                        "hky_cmax": cmax, "hky_censored": censored,
                        "hky_closures": fd.closures.len(), "hky_cols_last": hky_cols_last,
                        "hky_dims_last": hky_dims_last, "hky_muladds": hky_muladds,
                        "hky_rows_reduced": fd.closures.iter().map(|c| c.rows_reduced).sum::<u64>(),
                        "hky_s": hky_s,
                        "f4_inconsistent": rep.inconsistent, "f4_D": rep.solving_degree_max,
                        "f4_degree_reached": rep.degree_reached,
                        "f4_max_rows": rep.max_rows, "f4_max_cols": rep.max_cols,
                        "f4_max_cols_to_solution": rep.max_cols_to_solution,
                        "f4_max_nnz": rep.max_nnz, "f4_muladds": rep.muladds,
                        "f4_steps": rep.steps, "f4_basis_len": rep.basis.len(),
                        "f4_timed_out": rep.timed_out, "f4_oversize": rep.oversize,
                        "f4_s": f4_s,
                        "variant": "followup-v1",
                        "limits": {"hky_budget_s": hky_budget.as_secs(), "f4_budget_s": budget.as_secs(),
                                   "hky_max_entries": lim.max_entries, "f4_max_dense": f4_max_dense},
                        "arm_s": arm_t0.elapsed().as_secs_f64(),
                    });
                    println!("{row}");
                    use std::io::Write;
                    std::io::stdout().flush().ok();
                    eprintln!("done draw {d} m {m} t {t} arm {name} in {:.1} s", arm_t0.elapsed().as_secs_f64());
                }
            }
        }
    }
}
