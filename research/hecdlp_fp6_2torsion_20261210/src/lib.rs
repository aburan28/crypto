//! Richelot `(2,2)` using 2-torsion over `F_{p^6}` on Honda–Tate split classes.
//!
//! `K = F_{p^2}[α]/(g)` for the irreducible cubic remainder `g` of a type
//! `2+3` odd quintic. `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    elliptic_trace, even_sextic_poly, is_squarefree, quintic_poly, squares_table, SplitKind, Weil,
    EXHAUSTIVE_QUINTIC,
};
use hecdlp_fp2_2torsion_20261209 as fp2c;
use hecdlp_fp2_2torsion_20261209::{
    delta as delta_fp2, galois_stable as gal_fp2, quadratic_splittings_fp2, roots_fp2, split_cubics,
    Fp2, E,
};
use hecdlp_glue_split_class_20261209::delta0_keys;
use hecdlp_richelot_split_walk_20261209::{
    even_sextic_keys, quintic_split_models, simple_first_model, weil_of,
};
use std::collections::BTreeSet;

pub const STUDY: &str = "hecdlp_fp6_2torsion_20261210";
pub const MASTER_SEED_HEX: &str =
    "2dcf1c33153bfdec64085eb7b9109cceb56238bc878db9a858eac8fc08bd7a8f";
pub const ARM_A_U64: u64 = 18_126_922_229_524_173_149;
pub const ARM_B_U64: u64 = 6_841_974_599_431_382_019;
pub const HOLDOUT_U64: u64 = 13_173_603_679_677_287_106;
pub const WALK_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;

pub type F6 = [E; 3];
pub type Poly6 = Vec<F6>;

#[derive(Clone, Copy, Debug)]
pub struct Fp6 {
    pub f: Fp2,
    /// Monic cubic `x³ + a x² + b x + c`.
    pub a: E,
    pub b: E,
    pub c: E,
}

impl Fp6 {
    pub fn from_cubic(f: Fp2, g: &[E]) -> Option<Self> {
        let g = trim2(f, g.to_vec());
        if g.len() != 4 {
            return None;
        }
        let lc = g[3];
        if f.is_zero(lc) {
            return None;
        }
        let inv = f.inv(lc);
        Some(Fp6 {
            f,
            a: f.mul(g[2], inv),
            b: f.mul(g[1], inv),
            c: f.mul(g[0], inv),
        })
    }
    pub fn zero(self) -> F6 {
        [self.f.zero(), self.f.zero(), self.f.zero()]
    }
    pub fn one(self) -> F6 {
        [self.f.one(), self.f.zero(), self.f.zero()]
    }
    pub fn alpha(self) -> F6 {
        [self.f.zero(), self.f.one(), self.f.zero()]
    }
    pub fn embed2(self, u: E) -> F6 {
        [u, self.f.zero(), self.f.zero()]
    }
    pub fn embed(self, n: u64) -> F6 {
        self.embed2(self.f.embed(n))
    }
    pub fn is_zero(self, x: F6) -> bool {
        self.f.is_zero(x[0]) && self.f.is_zero(x[1]) && self.f.is_zero(x[2])
    }
    pub fn in_fp2(self, x: F6) -> bool {
        self.f.is_zero(x[1]) && self.f.is_zero(x[2])
    }
    pub fn add(self, x: F6, y: F6) -> F6 {
        [
            self.f.add(x[0], y[0]),
            self.f.add(x[1], y[1]),
            self.f.add(x[2], y[2]),
        ]
    }
    pub fn sub(self, x: F6, y: F6) -> F6 {
        [
            self.f.sub(x[0], y[0]),
            self.f.sub(x[1], y[1]),
            self.f.sub(x[2], y[2]),
        ]
    }
    pub fn neg(self, x: F6) -> F6 {
        [self.f.neg(x[0]), self.f.neg(x[1]), self.f.neg(x[2])]
    }
    pub fn mul(self, x: F6, y: F6) -> F6 {
        let f = self.f;
        let t0 = f.mul(x[0], y[0]);
        let t1 = f.add(f.mul(x[0], y[1]), f.mul(x[1], y[0]));
        let t2 = f.add(f.add(f.mul(x[0], y[2]), f.mul(x[1], y[1])), f.mul(x[2], y[0]));
        let t3 = f.add(f.mul(x[1], y[2]), f.mul(x[2], y[1]));
        let t4 = f.mul(x[2], y[2]);
        // α³ = −a α² − b α − c
        // α⁴ = α·α³ = −a α³ − b α² − c α
        let na = f.neg(self.a);
        let nb = f.neg(self.b);
        let nc = f.neg(self.c);
        let a3 = [nc, nb, na];
        let a4 = [
            f.mul(na, nc),
            f.add(f.mul(na, nb), nc),
            f.add(f.mul(na, na), nb),
        ];
        let mut r = [t0, t1, t2];
        for i in 0..3 {
            r[i] = f.add(r[i], f.mul(t3, a3[i]));
            r[i] = f.add(r[i], f.mul(t4, a4[i]));
        }
        r
    }
    pub fn sq(self, x: F6) -> F6 {
        self.mul(x, x)
    }
    pub fn pow(self, mut b: F6, mut e: u128) -> F6 {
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
    pub fn inv(self, x: F6) -> F6 {
        let q = (self.f.p as u128).pow(6);
        self.pow(x, q - 2)
    }
    pub fn frob_p(self, x: F6) -> F6 {
        self.pow(x, self.f.p as u128)
    }
}

fn trim2(f: Fp2, mut a: Vec<E>) -> Vec<E> {
    while a.last().is_some_and(|&c| f.is_zero(c)) {
        a.pop();
    }
    a
}

fn mul2(f: Fp2, a: &[E], b: &[E]) -> Vec<E> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![f.zero(); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = f.add(r[i + j], f.mul(x, y));
        }
    }
    trim2(f, r)
}

fn eval2(f: Fp2, a: &[E], x: E) -> E {
    a.iter()
        .rev()
        .fold(f.zero(), |acc, &c| f.add(f.mul(acc, x), c))
}

fn inv2(f: Fp2, a: E) -> E {
    f.inv(a)
}

fn divrem2(f: Fp2, a: &[E], b: &[E]) -> (Vec<E>, Vec<E>) {
    let mut r = trim2(f, a.to_vec());
    if b.is_empty() {
        return (vec![], r);
    }
    let db = b.len() - 1;
    let li = inv2(f, b[db]);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![f.zero(); r.len() - db];
    while r.len() > db && !r.is_empty() {
        let k = r.len() - 1 - db;
        let c = f.mul(r[r.len() - 1], li);
        q[k] = c;
        for (j, &bj) in b.iter().enumerate() {
            r[k + j] = f.sub(r[k + j], f.mul(c, bj));
        }
        r = trim2(f, r);
    }
    (trim2(f, q), r)
}

fn monic2(f: Fp2, a: &[E]) -> Vec<E> {
    match a.last() {
        None => vec![],
        Some(&l) => trim2(f, a.iter().map(|&x| f.mul(x, inv2(f, l))).collect()),
    }
}

fn embed2_poly(f: Fp2, a: &[u64]) -> Vec<E> {
    trim2(f, a.iter().map(|&c| f.embed(c)).collect())
}

fn trim6(k: Fp6, mut a: Poly6) -> Poly6 {
    while a.last().is_some_and(|&c| k.is_zero(c)) {
        a.pop();
    }
    a
}

fn mul6(k: Fp6, a: &[F6], b: &[F6]) -> Poly6 {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![k.zero(); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = k.add(r[i + j], k.mul(x, y));
        }
    }
    trim6(k, r)
}

fn scale6(k: Fp6, a: &[F6], c: F6) -> Poly6 {
    trim6(k, a.iter().map(|&x| k.mul(x, c)).collect())
}

fn monic6(k: Fp6, a: &[F6]) -> Poly6 {
    match a.last() {
        None => vec![],
        Some(&l) => scale6(k, a, k.inv(l)),
    }
}

fn frob_poly6(k: Fp6, a: &[F6]) -> Poly6 {
    trim6(k, a.iter().map(|&c| k.frob_p(c)).collect())
}

fn as3_6(k: Fp6, a: &[F6]) -> [F6; 3] {
    [
        a.first().copied().unwrap_or(k.zero()),
        a.get(1).copied().unwrap_or(k.zero()),
        a.get(2).copied().unwrap_or(k.zero()),
    ]
}

fn det3_6(k: Fp6, m: &[[F6; 3]; 3]) -> F6 {
    let t = |a, b, c, d| k.sub(k.mul(a, d), k.mul(b, c));
    let x = k.mul(m[0][0], t(m[1][1], m[1][2], m[2][1], m[2][2]));
    let y = k.mul(m[0][1], t(m[1][0], m[1][2], m[2][0], m[2][2]));
    let z = k.mul(m[0][2], t(m[1][0], m[1][1], m[2][0], m[2][1]));
    k.add(k.sub(x, y), z)
}

pub fn delta6(k: Fp6, g: &[Poly6; 3]) -> F6 {
    let m = [as3_6(k, &g[0]), as3_6(k, &g[1]), as3_6(k, &g[2])];
    det3_6(k, &m)
}

pub fn galois_stable6(k: Fp6, g: &[Poly6; 3]) -> bool {
    let mut a: Vec<Poly6> = g.iter().map(|p| monic6(k, p)).collect();
    a.sort();
    let mut b: Vec<Poly6> = g.iter().map(|p| monic6(k, &frob_poly6(k, p))).collect();
    b.sort();
    a == b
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

fn pair_poly6(k: Fp6, a: Option<F6>, b: Option<F6>) -> Poly6 {
    match (a, b) {
        (Some(u), Some(v)) => vec![k.mul(u, v), k.neg(k.add(u, v)), k.one()],
        (None, Some(r)) | (Some(r), None) => vec![k.neg(r), k.one()],
        (None, None) => unreachable!("one root at infinity"),
    }
}

fn cubic_roots(k: Fp6) -> [F6; 3] {
    let a = k.alpha();
    let q = k.f.p as u128 * k.f.p as u128;
    let a2 = k.pow(a, q);
    let a4 = k.pow(a2, q);
    [a, a2, a4]
}

fn eval_cubic(k: Fp6, x: F6) -> F6 {
    // x³ + a x² + b x + c
    let x2 = k.sq(x);
    let x3 = k.mul(x2, x);
    k.add(
        k.add(x3, k.mul(k.embed2(k.a), x2)),
        k.add(k.mul(k.embed2(k.b), x), k.embed2(k.c)),
    )
}

/// Type `2+3` quadratic splittings over `K = F_{p^2}[α]/(g)`.
pub fn quadratic_splittings_fp6(f: Fp2, fp_poly: &[u64]) -> Result<Vec<[Poly6; 3]>, String> {
    let n = fp_poly.len().saturating_sub(1);
    if n != 5 {
        return Ok(vec![]);
    }
    let fe = embed2_poly(f, fp_poly);
    let roots2 = roots_fp2(f, &fe);
    let mut lin = vec![f.one()];
    for &r in &roots2 {
        lin = mul2(f, &lin, &[f.neg(r), f.one()]);
    }
    let rest = monic2(f, &divrem2(f, &fe, &lin).0);
    if rest.len() != 4 {
        return Ok(vec![]);
    }
    // Remainder degree 3 with no F_{p^2} root: irreducible cubic.
    for &r in &roots2 {
        if f.is_zero(eval2(f, &rest, r)) {
            return Ok(vec![]);
        }
    }
    let Some(k) = Fp6::from_cubic(f, &rest) else {
        return Ok(vec![]);
    };
    let cub = cubic_roots(k);
    for &r in &cub {
        if !k.is_zero(eval_cubic(k, r)) {
            return Err("α-orbit is not the cubic's roots".into());
        }
    }
    let mut pts: Vec<Option<F6>> = roots2.iter().copied().map(|r| Some(k.embed2(r))).collect();
    pts.extend(cub.iter().copied().map(Some));
    pts.insert(0, None);
    if pts.len() != 6 {
        return Ok(vec![]);
    }
    let lc = k.embed2(fe.last().copied().unwrap_or(f.one()));
    let fe6: Poly6 = fe.iter().copied().map(|c| k.embed2(c)).collect();
    let mut out = vec![];
    for m in matchings(&pts) {
        if m.len() != 3 {
            continue;
        }
        let mut gs: Vec<Poly6> = m.iter().map(|&(a, b)| pair_poly6(k, a, b)).collect();
        gs.sort_by(|x, y| (x.len(), x.as_slice()).cmp(&(y.len(), y.as_slice())));
        gs[0] = scale6(k, &gs[0], lc);
        let prod = mul6(k, &mul6(k, &gs[0], &gs[1]), &gs[2]);
        if prod != fe6 {
            return Err("F_p6 splitting does not multiply to f".into());
        }
        out.push([gs[0].clone(), gs[1].clone(), gs[2].clone()]);
    }
    Ok(out)
}

fn poly6_to_fp2(g: &[F6]) -> Option<Vec<E>> {
    if g.iter().any(|c| !(c[1] == (0, 0) && c[2] == (0, 0))) {
        return None;
    }
    Some(g.iter().map(|c| c[0]).collect())
}

fn fp_coeffs(a: &[E]) -> Option<Vec<u64>> {
    if a.iter().any(|c| c.1 != 0) {
        return None;
    }
    Some(a.iter().map(|c| c.0).collect())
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
    pub type23: bool,
}

#[derive(Clone, Debug)]
pub struct PrimeFp6 {
    pub p: u64,
    pub target: usize,
    pub hits: BTreeSet<(i64, i64)>,
    pub gal_hits: BTreeSet<(i64, i64)>,
    pub fp_cubic_hits: BTreeSet<(i64, i64)>,
    pub miss: BTreeSet<(i64, i64)>,
    pub classes: Vec<ClassHit>,
    pub e_mismatches: u64,
    pub type23: usize,
    pub extra_delta0_classes: usize,
    pub extra_gal_classes: usize,
    pub extra_delta0_models: u64,
}

impl PrimeFp6 {
    pub fn h_fp6(&self) -> bool {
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
    let want = traces_of(src.kind);
    let fe2 = embed2_poly(f, poly);
    if let Ok(s2) = quadratic_splittings_fp2(f, poly) {
        for g in &s2 {
            hit.splittings += 1;
            if !f.is_zero(delta_fp2(f, g)) {
                continue;
            }
            hit.delta0 += 1;
            if gal_fp2(f, g) {
                hit.gal_delta0 += 1;
            }
            account_cubics(f, &fe2, g, want, is_sq, &mut hit);
        }
    }
    let s6 = quadratic_splittings_fp6(f, poly).expect("fp6 split");
    if !s6.is_empty() {
        hit.type23 = true;
    }
    if let Some(k) = k_of_model(f, poly) {
        for g in &s6 {
            hit.splittings += 1;
            if !k.is_zero(delta6(k, g)) {
                continue;
            }
            hit.delta0 += 1;
            if galois_stable6(k, g) {
                hit.gal_delta0 += 1;
            }
            if let (Some(a), Some(b), Some(c)) = (
                poly6_to_fp2(&g[0]),
                poly6_to_fp2(&g[1]),
                poly6_to_fp2(&g[2]),
            ) {
                account_cubics(f, &fe2, &[a, b, c], want, is_sq, &mut hit);
            }
        }
    }
    hit
}

fn k_of_model(f: Fp2, poly: &[u64]) -> Option<Fp6> {
    let fe = embed2_poly(f, poly);
    let roots2 = roots_fp2(f, &fe);
    let mut lin = vec![f.one()];
    for &r in &roots2 {
        lin = mul2(f, &lin, &[f.neg(r), f.one()]);
    }
    let rest = monic2(f, &divrem2(f, &fe, &lin).0);
    Fp6::from_cubic(f, &rest)
}

fn account_cubics(
    f: Fp2,
    fe: &[E],
    g: &[Vec<E>; 3],
    want: Option<(i64, i64)>,
    is_sq: &[bool],
    hit: &mut ClassHit,
) {
    let Some((e1, e2)) = split_cubics(f, fe, g) else {
        return;
    };
    let (Some(c1), Some(c2)) = (fp_coeffs(&e1), fp_coeffs(&e2)) else {
        return;
    };
    if c1.len() != 4 || c2.len() != 4 {
        return;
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

pub fn target_keys(p: u64) -> BTreeSet<(i64, i64)> {
    fp2c::target_keys(p)
}

pub fn scan_arm(p: u64, use_last: bool) -> PrimeFp6 {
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
    let mut type23 = 0usize;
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
        if h.type23 {
            type23 += 1;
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
    PrimeFp6 {
        p,
        target: targets.len(),
        hits,
        gal_hits,
        fp_cubic_hits,
        miss,
        classes,
        e_mismatches,
        type23,
        extra_delta0_classes: extra_d0.len(),
        extra_gal_classes: extra_gal.len(),
        extra_delta0_models: extra_models,
    }
}

pub fn holdout_key(g: &PrimeFp6) -> Option<(i64, i64)> {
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
        assert_eq!(ARM_A_U64, 18_126_922_229_524_173_149);
        assert_eq!(ARM_B_U64, 6_841_974_599_431_382_019);
        assert_eq!(HOLDOUT_U64, 13_173_603_679_677_287_106);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(WALK_PRIMES, [5, 7, 11, 13]);
    }

    #[test]
    fn fp6_arith_cubic_root() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nr = census::nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let g = vec![f.embed(1), f.embed(1), f.zero(), f.one()];
        let k = Fp6::from_cubic(f, &g).expect("cubic");
        let a = k.alpha();
        assert!(k.is_zero(eval_cubic(k, a)));
        let y = k.inv(a);
        assert_eq!(k.mul(a, y), k.one());
        let mut x = a;
        for _ in 0..6 {
            x = k.frob_p(x);
        }
        assert_eq!(x, a);
        for r in cubic_roots(k) {
            assert!(k.is_zero(eval_cubic(k, r)));
        }
    }

    #[test]
    fn type23_product_recovers_f() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nr = census::nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let models = quintic_split_models(p);
        let even = even_sextic_keys(p);
        let d0 = delta0_keys(p);
        let mut checked = false;
        for (key, cm) in &models {
            if even.contains(key) || d0.contains(key) {
                continue;
            }
            let poly = cm.first.as_ref().unwrap();
            let splits = quadratic_splittings_fp6(f, poly).expect("split");
            if splits.is_empty() {
                continue;
            }
            checked = true;
            break;
        }
        assert!(checked, "expected at least one type 2+3 splitting at p=5");
    }
}
