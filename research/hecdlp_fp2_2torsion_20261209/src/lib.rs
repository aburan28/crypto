//! Richelot `(2,2)` using 2-torsion over `F_{p^2}` on Honda–Tate split classes.
//!
//! Standalone except path-deps on the frozen census, walk, and glue crates.
//! `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    elliptic_trace, even_sextic_poly, is_squarefree, quintic_poly, squares_table, SplitKind, Weil,
    EXHAUSTIVE_QUINTIC,
};
use hecdlp_glue_split_class_20261209::delta0_keys;
use hecdlp_richelot_split_walk_20261209::{
    even_sextic_keys, quintic_split_models, simple_first_model, weil_of,
};
use std::collections::BTreeSet;

pub const STUDY: &str = "hecdlp_fp2_2torsion_20261209";
pub const MASTER_SEED_HEX: &str =
    "20a076de0e951dc5fabede87754fcd4dbc072892d4a4f489254b730192bf33b8";
pub const ARM_A_U64: u64 = 1_394_030_566_419_169_574;
pub const ARM_B_U64: u64 = 175_677_507_263_304_014;
pub const HOLDOUT_U64: u64 = 13_061_824_754_250_590_213;
pub const WALK_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;

pub type E = (u64, u64);
pub type Poly = Vec<E>;

#[derive(Clone, Copy, Debug)]
pub struct Fp2 {
    pub p: u64,
    pub nr: u64,
}

impl Fp2 {
    pub fn new(p: u64, nr: u64) -> Self {
        Fp2 { p, nr }
    }
    pub fn zero(self) -> E {
        (0, 0)
    }
    pub fn one(self) -> E {
        (1, 0)
    }
    pub fn embed(self, a: u64) -> E {
        (a % self.p, 0)
    }
    pub fn is_zero(self, a: E) -> bool {
        a == (0, 0)
    }
    pub fn add(self, a: E, b: E) -> E {
        ((a.0 + b.0) % self.p, (a.1 + b.1) % self.p)
    }
    pub fn sub(self, a: E, b: E) -> E {
        (
            (a.0 + self.p - (b.0 % self.p)) % self.p,
            (a.1 + self.p - (b.1 % self.p)) % self.p,
        )
    }
    pub fn neg(self, a: E) -> E {
        (
            if a.0 == 0 { 0 } else { self.p - a.0 },
            if a.1 == 0 { 0 } else { self.p - a.1 },
        )
    }
    pub fn mul(self, a: E, b: E) -> E {
        let p = self.p;
        let t0 = a.0 * b.0 % p;
        let t1 = a.1 * b.1 % p;
        let c0 = (t0 + self.nr * t1) % p;
        let c1 = (a.0 * b.1 + a.1 * b.0) % p;
        (c0, c1)
    }
    pub fn sq(self, a: E) -> E {
        self.mul(a, a)
    }
    fn inv_fp(self, a: u64) -> u64 {
        pw(self.p, a, self.p - 2)
    }
    pub fn inv(self, a: E) -> E {
        let p = self.p;
        let n = (a.0 * a.0 + p - self.nr * a.1 % p * a.1 % p) % p;
        let ni = self.inv_fp(n);
        (a.0 * ni % p, self.neg((0, a.1)).1 * ni % p)
    }
    pub fn div(self, a: E, b: E) -> E {
        self.mul(a, self.inv(b))
    }
    pub fn pow(self, mut b: E, mut e: u128) -> E {
        let mut r = self.one();
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.sq(b);
            e >>= 1;
        }
        r
    }
    /// `a + bθ ↦ a − bθ`.
    pub fn frob(self, a: E) -> E {
        (a.0, if a.1 == 0 { 0 } else { self.p - a.1 })
    }
    pub fn in_fp(self, a: E) -> bool {
        a.1 == 0
    }
    /// Tonelli–Shanks in `F_{p^2}` (`q = p² ≡ 1 (mod 4)` for odd `p`).
    pub fn sqrt(self, a: E) -> Option<E> {
        if self.is_zero(a) {
            return Some(a);
        }
        let q = self.p as u128 * self.p as u128;
        if self.pow(a, (q - 1) / 2) != self.one() {
            return None;
        }
        let mut qm1 = q - 1;
        let mut s = 0u32;
        while qm1 % 2 == 0 {
            qm1 /= 2;
            s += 1;
        }
        let m = qm1;
        let mut z = self.one();
        'outer: for x in 0..self.p {
            for y in 0..self.p {
                let cand = (x, y);
                if self.is_zero(cand) {
                    continue;
                }
                if self.pow(cand, (q - 1) / 2) != self.one() {
                    z = cand;
                    break 'outer;
                }
            }
        }
        let mut c = self.pow(z, m);
        let mut t = self.pow(a, m);
        let mut r = self.pow(a, (m + 1) / 2);
        while t != self.one() {
            let mut i = 1u32;
            let mut t2i = self.sq(t);
            while t2i != self.one() {
                t2i = self.sq(t2i);
                i += 1;
                if i == s {
                    return None;
                }
            }
            let b = self.pow(c, 1u128 << (s - i - 1));
            r = self.mul(r, b);
            c = self.sq(b);
            t = self.mul(t, c);
            s = i;
        }
        Some(r)
    }
}

fn pw(p: u64, mut b: u64, mut e: u64) -> u64 {
    let mut r = 1 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    r
}

fn trim(f: Fp2, mut a: Poly) -> Poly {
    while a.last().is_some_and(|&c| f.is_zero(c)) {
        a.pop();
    }
    a
}

fn addp(f: Fp2, a: &[E], b: &[E]) -> Poly {
    let n = a.len().max(b.len());
    trim(
        f,
        (0..n)
            .map(|i| {
                f.add(
                    a.get(i).copied().unwrap_or((0, 0)),
                    b.get(i).copied().unwrap_or((0, 0)),
                )
            })
            .collect(),
    )
}

fn mulp(f: Fp2, a: &[E], b: &[E]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![(0, 0); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = f.add(r[i + j], f.mul(x, y));
        }
    }
    trim(f, r)
}

fn scale(f: Fp2, a: &[E], c: E) -> Poly {
    trim(f, a.iter().map(|&x| f.mul(x, c)).collect())
}

fn eval(f: Fp2, a: &[E], x: E) -> E {
    a.iter()
        .rev()
        .fold((0, 0), |acc, &c| f.add(f.mul(acc, x), c))
}

fn inv_el(f: Fp2, a: E) -> E {
    f.inv(a)
}

fn divrem(f: Fp2, a: &[E], b: &[E]) -> (Poly, Poly) {
    let mut r = trim(f, a.to_vec());
    if b.is_empty() {
        return (vec![], r);
    }
    let db = b.len() - 1;
    let li = inv_el(f, b[db]);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![(0, 0); r.len() - db];
    while r.len() > db && !r.is_empty() {
        let k = r.len() - 1 - db;
        let c = f.mul(r[r.len() - 1], li);
        q[k] = c;
        for (j, &bj) in b.iter().enumerate() {
            r[k + j] = f.sub(r[k + j], f.mul(c, bj));
        }
        r = trim(f, r);
    }
    (trim(f, q), r)
}

fn monic(f: Fp2, a: &[E]) -> Poly {
    match a.last() {
        None => vec![],
        Some(&l) => scale(f, a, inv_el(f, l)),
    }
}

fn gcd(f: Fp2, a: &[E], b: &[E]) -> Poly {
    let (mut a, mut b) = (trim(f, a.to_vec()), trim(f, b.to_vec()));
    while !b.is_empty() {
        let r = divrem(f, &a, &b).1;
        a = b;
        b = r;
    }
    monic(f, &a)
}

fn derivative(f: Fp2, a: &[E]) -> Poly {
    trim(
        f,
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| f.mul(f.embed(i as u64), c))
            .collect(),
    )
}

fn embed_poly(f: Fp2, a: &[u64]) -> Poly {
    trim(f, a.iter().map(|&c| f.embed(c)).collect())
}

fn fp_coeffs(a: &[E]) -> Option<Vec<u64>> {
    if a.iter().any(|c| c.1 != 0) {
        return None;
    }
    Some(a.iter().map(|c| c.0).collect())
}

fn frob_poly(f: Fp2, a: &[E]) -> Poly {
    trim(f, a.iter().map(|&c| f.frob(c)).collect())
}

/// Exhaustive affine roots in `F_{p^2}`.
pub fn roots_fp2(f: Fp2, poly: &[E]) -> Vec<E> {
    let mut out = Vec::new();
    for a in 0..f.p {
        for b in 0..f.p {
            let x = (a, b);
            if f.is_zero(eval(f, poly, x)) {
                out.push(x);
            }
        }
    }
    out
}

fn quadratic_factors(f: Fp2, rem: &[E]) -> Vec<Poly> {
    let rem = trim(f, rem.to_vec());
    if rem.len() <= 2 {
        return vec![];
    }
    if rem.len() == 3 {
        return vec![monic(f, &rem)];
    }
    // Degree 3 with no remaining F_{p^2} root is irreducible; a quadratic
    // factor would force a linear factor already stripped by roots_fp2.
    if rem.len() == 4 {
        return vec![];
    }
    let mut out = Vec::new();
    let mut rest = rem;
    while rest.len() >= 3 {
        let mut found = None;
        'scan: for a0 in 0..f.p {
            for a1 in 0..f.p {
                for b0 in 0..f.p {
                    for b1 in 0..f.p {
                        let q = vec![(b0, b1), (a0, a1), (1, 0)];
                        let g = gcd(f, &rest, &q);
                        if g.len() == 3 {
                            found = Some(monic(f, &g));
                            break 'scan;
                        }
                    }
                }
            }
        }
        match found {
            None => break,
            Some(q) => {
                rest = monic(f, &divrem(f, &rest, &q).0);
                out.push(q);
            }
        }
    }
    out
}

fn matchings<T: Copy>(pts: &[T]) -> Vec<Vec<(T, T)>> {
    if pts.is_empty() {
        return vec![vec![]];
    }
    let mut out = vec![];
    let first = pts[0];
    for i in 1..pts.len() {
        let rest: Vec<T> = pts
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != 0 && *j != i)
            .map(|(_, &x)| x)
            .collect();
        for mut m in matchings(&rest) {
            m.insert(0, (first, pts[i]));
            out.push(m);
        }
    }
    out
}

fn pair_poly(f: Fp2, a: Option<E>, b: Option<E>) -> Poly {
    match (a, b) {
        (Some(u), Some(v)) => {
            // (x-u)(x-v) = x^2 - (u+v)x + uv
            vec![f.mul(u, v), f.neg(f.add(u, v)), f.one()]
        }
        (None, Some(r)) | (Some(r), None) => vec![f.neg(r), f.one()],
        (None, None) => unreachable!("one root at infinity"),
    }
}

fn as3(_f: Fp2, a: &[E]) -> [E; 3] {
    [
        a.first().copied().unwrap_or((0, 0)),
        a.get(1).copied().unwrap_or((0, 0)),
        a.get(2).copied().unwrap_or((0, 0)),
    ]
}

fn det3(f: Fp2, m: &[[E; 3]; 3]) -> E {
    let t = |a, b, c, d| f.sub(f.mul(a, d), f.mul(b, c));
    let x = f.mul(m[0][0], t(m[1][1], m[1][2], m[2][1], m[2][2]));
    let y = f.mul(m[0][1], t(m[1][0], m[1][2], m[2][0], m[2][2]));
    let z = f.mul(m[0][2], t(m[1][0], m[1][1], m[2][0], m[2][1]));
    f.add(f.sub(x, y), z)
}

pub fn delta(f: Fp2, g: &[Poly; 3]) -> E {
    let m = [as3(f, &g[0]), as3(f, &g[1]), as3(f, &g[2])];
    det3(f, &m)
}

fn key_monic(f: Fp2, a: &[E]) -> Poly {
    monic(f, a)
}

pub fn galois_stable(f: Fp2, g: &[Poly; 3]) -> bool {
    let mut a: Vec<Poly> = g.iter().map(|p| key_monic(f, p)).collect();
    a.sort();
    let mut b: Vec<Poly> = g.iter().map(|p| key_monic(f, &frob_poly(f, p))).collect();
    b.sort();
    a == b
}

/// Every `F_{p^2}` quadratic splitting of an `F_p` model.
pub fn quadratic_splittings_fp2(f: Fp2, fp_poly: &[u64]) -> Result<Vec<[Poly; 3]>, String> {
    let n = fp_poly.len().saturating_sub(1);
    if !(n == 5 || n == 6) {
        return Err(format!("degree {n} is not 5 or 6"));
    }
    let fe = embed_poly(f, fp_poly);
    let roots = roots_fp2(f, &fe);
    let mut lin = vec![f.one()];
    for &r in &roots {
        lin = mulp(f, &lin, &[f.neg(r), f.one()]);
    }
    let rest = monic(f, &divrem(f, &fe, &lin).0);
    let quads = quadratic_factors(f, &rest);
    if gcd(f, &fe, &derivative(f, &fe)).len() > 1 {
        return Ok(vec![]);
    }
    let mut pts: Vec<Option<E>> = roots.iter().copied().map(Some).collect();
    if n == 5 {
        pts.insert(0, None);
    }
    if pts.len() % 2 != 0 {
        return Ok(vec![]);
    }
    let lc = fe.last().copied().unwrap_or(f.one());
    let mut out = vec![];
    for m in matchings(&pts) {
        if m.len() + quads.len() != 3 {
            continue;
        }
        let mut gs: Vec<Poly> = quads.clone();
        for (a, b) in m {
            gs.push(pair_poly(f, a, b));
        }
        gs.sort_by(|x, y| (x.len(), x.as_slice()).cmp(&(y.len(), y.as_slice())));
        gs[0] = scale(f, &gs[0], lc);
        let split = [gs[0].clone(), gs[1].clone(), gs[2].clone()];
        let prod = mulp(f, &mulp(f, &gs[0], &gs[1]), &gs[2]);
        if prod != fe {
            return Err("splitting does not multiply to f".into());
        }
        out.push(split);
    }
    Ok(out)
}

fn kernel3(f: Fp2, m: &[[E; 3]]) -> Option<(E, E, E)> {
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        let (u, v) = (m[a], m[b]);
        let c = (
            f.sub(f.mul(u[1], v[2]), f.mul(u[2], v[1])),
            f.sub(f.mul(u[2], v[0]), f.mul(u[0], v[2])),
            f.sub(f.mul(u[0], v[1]), f.mul(u[1], v[0])),
        );
        if !(f.is_zero(c.0) && f.is_zero(c.1) && f.is_zero(c.2)) {
            return Some(c);
        }
    }
    None
}

/// Degenerate Richelot cubics over the field of the `Gi` (`isogeny_algos::genus2::split`).
#[allow(clippy::needless_range_loop, clippy::useless_vec)]
pub fn split_cubics(f: Fp2, fsex: &[E], g: &[Poly; 3]) -> Option<(Poly, Poly)> {
    let m: Vec<[E; 3]> = g
        .iter()
        .map(|gi| {
            let c = as3(f, gi);
            [f.neg(c[1]), c[2], f.neg(c[0])]
        })
        .collect();
    let (alpha, beta, gamma) = kernel3(f, &m)?;
    let six = 6usize;
    let mut fz: Poly = vec![(0, 0); 7];
    let mut fc = vec![(0, 0); 7];
    for (k, &c) in fsex.iter().enumerate().take(7) {
        fc[k] = c;
    }
    if f.is_zero(gamma) {
        let r = f.neg(f.div(beta, f.add(alpha, alpha)));
        let lin = vec![r, f.one()];
        let mut pw = vec![f.one()];
        for k in 0..=six {
            fz = addp(f, &fz, &scale(f, &pw, fc[k]));
            pw = mulp(f, &pw, &lin);
        }
    } else {
        let disc = f.add(f.mul(alpha, alpha), f.mul(gamma, beta));
        let sq = f.sqrt(disc)?;
        let r = f.div(f.add(alpha, sq), gamma);
        let s = f.div(f.sub(alpha, sq), gamma);
        let num = vec![r, f.neg(s)];
        let den = vec![f.one(), f.neg(f.one())];
        for k in 0..=six {
            let mut t = vec![fc[k]];
            for _ in 0..k {
                t = mulp(f, &t, &num);
            }
            for _ in k..six {
                t = mulp(f, &t, &den);
            }
            fz = addp(f, &fz, &t);
        }
    }
    fz.resize(7, (0, 0));
    if ![1, 3, 5].iter().all(|&k| f.is_zero(fz[k])) {
        return None;
    }
    let e1 = trim(f, vec![fz[0], fz[2], fz[4], fz[6]]);
    let e2 = trim(f, vec![fz[6], fz[4], fz[2], fz[0]]);
    Some((e1, e2))
}

#[derive(Clone, Debug, Default)]
pub struct ClassHit {
    pub key: (i64, i64),
    pub splittings: usize,
    pub delta0: usize,
    pub gal_delta0: usize,
    pub fp_cubics: usize,
    pub e_ok: usize,
    pub e_mismatch: u64,
}

#[derive(Clone, Debug)]
pub struct PrimeFp2 {
    pub p: u64,
    pub target: usize,
    pub hits: BTreeSet<(i64, i64)>,
    pub gal_hits: BTreeSet<(i64, i64)>,
    pub fp_cubic_hits: BTreeSet<(i64, i64)>,
    pub miss: BTreeSet<(i64, i64)>,
    pub classes: Vec<ClassHit>,
    pub e_mismatches: u64,
    pub no_splitting: usize,
    /// Extra pass over every target-class quintic, not used to choose the method.
    pub extra_delta0_classes: usize,
    pub extra_gal_classes: usize,
    pub extra_delta0_models: u64,
}

impl PrimeFp2 {
    pub fn h_fp2(&self) -> bool {
        self.miss.is_empty()
    }
}

fn traces_of(kind: SplitKind) -> Option<(i64, i64)> {
    match kind {
        SplitKind::Split { t1, t2 } => Some((t1, t2)),
        _ => None,
    }
}

fn scan_model(f: Fp2, poly: &[u64], src: Weil, is_sq: &[bool]) -> ClassHit {
    let mut hit = ClassHit {
        key: (src.t, src.s),
        ..ClassHit::default()
    };
    let Ok(splits) = quadratic_splittings_fp2(f, poly) else {
        return hit;
    };
    hit.splittings = splits.len();
    let fe = embed_poly(f, poly);
    let want = traces_of(src.kind);
    for g in &splits {
        if !f.is_zero(delta(f, g)) {
            continue;
        }
        hit.delta0 += 1;
        let gal = galois_stable(f, g);
        if gal {
            hit.gal_delta0 += 1;
        }
        let Some((e1, e2)) = split_cubics(f, &fe, g) else {
            continue;
        };
        let (Some(c1), Some(c2)) = (fp_coeffs(&e1), fp_coeffs(&e2)) else {
            continue;
        };
        if c1.len() != 4 || c2.len() != 4 {
            continue;
        }
        hit.fp_cubics += 1;
        let t1 = elliptic_trace(&c1, f.p, is_sq);
        let t2 = elliptic_trace(&c2, f.p, is_sq);
        if let (Some(a), Some(b), Some((u, v))) = (t1, t2, want) {
            let (x, y) = if a >= b { (a, b) } else { (b, a) };
            if (x, y) == (u, v) {
                hit.e_ok += 1;
            } else {
                hit.e_mismatch += 1;
            }
        }
    }
    hit
}

pub fn target_keys(p: u64) -> BTreeSet<(i64, i64)> {
    let even = even_sextic_keys(p);
    let d0 = delta0_keys(p);
    quintic_split_models(p)
        .keys()
        .copied()
        .filter(|k| !even.contains(k) && !d0.contains(k))
        .collect()
}

pub fn scan_arm(p: u64, use_last: bool) -> PrimeFp2 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let f = Fp2::new(p, nu);
    let models = quintic_split_models(p);
    let even = even_sextic_keys(p);
    let d0 = delta0_keys(p);
    let targets: BTreeSet<(i64, i64)> = models
        .keys()
        .copied()
        .filter(|k| !even.contains(k) && !d0.contains(k))
        .collect();
    let mut hits = BTreeSet::new();
    let mut gal_hits = BTreeSet::new();
    let mut fp_cubic_hits = BTreeSet::new();
    let mut miss = BTreeSet::new();
    let mut classes = Vec::new();
    let mut e_mismatches = 0u64;
    let mut no_splitting = 0usize;
    for key in &targets {
        let cm = models.get(key).expect("model");
        let poly = if use_last {
            cm.last.as_ref().unwrap()
        } else {
            cm.first.as_ref().unwrap()
        };
        let w = weil_of(p, poly, &is_sq, nu).expect("weil");
        let h = scan_model(f, poly, w, &is_sq);
        e_mismatches += h.e_mismatch;
        if h.splittings == 0 {
            no_splitting += 1;
        }
        if h.delta0 > 0 {
            hits.insert(*key);
        } else {
            miss.insert(*key);
        }
        if h.gal_delta0 > 0 {
            gal_hits.insert(*key);
        }
        if h.fp_cubics > 0 {
            fp_cubic_hits.insert(*key);
        }
        classes.push(h);
    }
    let mut extra_d0 = BTreeSet::new();
    let mut extra_gal = BTreeSet::new();
    let mut extra_models = 0u64;
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let poly = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&poly, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &poly, &is_sq, nu) else {
                            continue;
                        };
                        let key = (w.t, w.s);
                        if !targets.contains(&key) {
                            continue;
                        }
                        let h = scan_model(f, &poly, w, &is_sq);
                        if h.delta0 > 0 {
                            extra_d0.insert(key);
                            extra_models += 1;
                        }
                        if h.gal_delta0 > 0 {
                            extra_gal.insert(key);
                        }
                    }
                }
            }
        }
    }
    PrimeFp2 {
        p,
        target: targets.len(),
        hits,
        gal_hits,
        fp_cubic_hits,
        miss,
        classes,
        e_mismatches,
        no_splitting,
        extra_delta0_classes: extra_d0.len(),
        extra_gal_classes: extra_gal.len(),
        extra_delta0_models: extra_models,
    }
}

pub fn holdout_key(g: &PrimeFp2) -> Option<(i64, i64)> {
    g.miss.union(&g.hits).copied().max()
}

pub fn h_pos_even_sextic_p11() -> bool {
    let p = 11u64;
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let f = Fp2::new(p, nu);
    for a in 0..p {
        for b in 0..p {
            for c in 0..p {
                let poly = even_sextic_poly(p, a, b, c);
                if !is_squarefree(&poly, p) {
                    continue;
                }
                let Some(w) = weil_of(p, &poly, &is_sq, nu) else {
                    continue;
                };
                if !matches!(w.kind, SplitKind::Split { .. }) {
                    continue;
                }
                let h = scan_model(f, &poly, w, &is_sq);
                if h.gal_delta0 > 0 {
                    return true;
                }
            }
        }
    }
    false
}

pub fn h_neg_simple_p5() -> bool {
    let p = 5u64;
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let f = Fp2::new(p, nu);
    let (w, poly) = simple_first_model(p).expect("simple");
    let h = scan_model(f, &poly, w, &is_sq);
    h.gal_delta0 == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 1_394_030_566_419_169_574);
        assert_eq!(ARM_B_U64, 175_677_507_263_304_014);
        assert_eq!(HOLDOUT_U64, 13_061_824_754_250_590_213);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(WALK_PRIMES, [5, 7, 11, 13]);
    }

    #[test]
    fn fp2_arith_and_frob() {
        let p = 7u64;
        let is_sq = squares_table(p);
        let nr = census::nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let x = (3, 2);
        let y = f.inv(x);
        assert_eq!(f.mul(x, y), f.one());
        assert_eq!(f.frob(f.frob(x)), x);
        assert_eq!(f.frob(f.embed(4)), f.embed(4));
        let s = f.sqrt(f.sq(x)).expect("sqrt");
        assert!(s == x || s == f.neg(x));
    }

    #[test]
    fn quadratic_factors_splits_biquadratic() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nr = census::nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let q1 = vec![f.one(), (0, 1), f.one()];
        let q2 = vec![f.embed(2), f.zero(), f.one()];
        let r = mulp(f, &q1, &q2);
        let got = quadratic_factors(f, &r);
        assert_eq!(got.len(), 2, "expected two quadratic factors, got {got:?}");
    }

    #[test]
    fn fp_splitting_embeds_galois_stable() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nr = census::nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let poly = census::quintic_poly([0, 1, 0, 0, 1]);
        if !is_squarefree(&poly, p) {
            return;
        }
        let fp_splits =
            hecdlp_richelot_split_walk_20261209::quadratic_splittings(p, &poly).unwrap_or_default();
        if fp_splits.is_empty() {
            return;
        }
        let fp2 = quadratic_splittings_fp2(f, &poly).expect("fp2");
        assert!(!fp2.is_empty());
        assert!(fp2.iter().any(|g| galois_stable(f, g)));
    }
}
