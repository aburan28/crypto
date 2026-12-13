//! `F_p`-Richelot walk from split odd quintics to a `Δ = 0` product kernel.
//!
//! Standalone except a path-dep on the frozen census crate. `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    count_hyp_fp, count_hyp_fp2, elliptic_trace, even_sextic_poly, is_squarefree, nonsquare,
    quintic_poly, squares_table, weil_from_counts, SplitKind, Weil, EXHAUSTIVE_QUINTIC,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub const STUDY: &str = "hecdlp_richelot_split_walk_20261209";
pub const MASTER_SEED_HEX: &str =
    "59bce1ad5ffd360e871853aad6afd878e10b1d4935c5616530f674a90700acf8";
pub const ARM_A_U64: u64 = 1_147_315_335_770_252_535;
pub const ARM_B_U64: u64 = 16_916_022_473_355_231_008;
pub const HOLDOUT_U64: u64 = 6_427_441_521_596_337_482;
pub const MAX_DEPTH: u32 = 8;
pub const MAX_NODES: usize = 4000;
pub const WALK_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;

pub type Poly = Vec<u64>;
pub type Quad = [u64; 3];

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn deg(a: &[u64]) -> isize {
    a.len() as isize - 1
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

fn inv(p: u64, a: u64) -> u64 {
    pw(p, a, p - 2)
}

fn sub(p: u64, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    trim(
        (0..n)
            .map(|i| (a.get(i).copied().unwrap_or(0) + p - b.get(i).copied().unwrap_or(0)) % p)
            .collect(),
    )
}

fn addp(p: u64, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    trim(
        (0..n)
            .map(|i| (a.get(i).copied().unwrap_or(0) + b.get(i).copied().unwrap_or(0)) % p)
            .collect(),
    )
}

fn mul(p: u64, a: &[u64], b: &[u64]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + x * y) % p;
        }
    }
    trim(r)
}

fn scale(p: u64, a: &[u64], c: u64) -> Poly {
    trim(a.iter().map(|&x| x * c % p).collect())
}

fn divrem(p: u64, a: &[u64], b: &[u64]) -> (Poly, Poly) {
    let mut r = trim(a.to_vec());
    if b.is_empty() {
        return (vec![], r);
    }
    let db = b.len() - 1;
    let li = inv(p, b[db]);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![0u64; r.len() - db];
    while r.len() > db && !r.is_empty() {
        let k = r.len() - 1 - db;
        let c = r[r.len() - 1] * li % p;
        q[k] = c;
        for (j, &bj) in b.iter().enumerate() {
            r[k + j] = (r[k + j] + p - c * bj % p) % p;
        }
        r = trim(r);
    }
    (trim(q), r)
}

fn monic(p: u64, a: &[u64]) -> Poly {
    match a.last() {
        None => vec![],
        Some(&l) => scale(p, a, inv(p, l)),
    }
}

fn gcd(p: u64, a: &[u64], b: &[u64]) -> Poly {
    let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
    while !b.is_empty() {
        let r = divrem(p, &a, &b).1;
        a = b;
        b = r;
    }
    monic(p, &a)
}

fn powmod(p: u64, base: &[u64], mut e: u64, m: &[u64]) -> Poly {
    let mut r = divrem(p, &[1], m).1;
    let mut b = divrem(p, base, m).1;
    while e > 0 {
        if e & 1 == 1 {
            r = divrem(p, &mul(p, &r, &b), m).1;
        }
        b = divrem(p, &mul(p, &b, &b), m).1;
        e >>= 1;
    }
    r
}

fn derivative(p: u64, a: &[u64]) -> Poly {
    trim(
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| (i as u64 % p) * c % p)
            .collect(),
    )
}

#[allow(dead_code)]
fn eval(p: u64, a: &[u64], x: u64) -> u64 {
    a.iter().rev().fold(0, |acc, &c| (acc * x + c) % p)
}

fn edf(p: u64, h: Poly, d: usize, out: &mut Vec<Poly>) -> bool {
    let n = h.len().saturating_sub(1);
    if n == d {
        out.push(h);
        return true;
    }
    if n == 0 {
        return true;
    }
    let e = ((0..d).fold(1u128, |acc, _| acc * p as u128) - 1) / 2;
    let one: Poly = vec![1];
    let tests = (0..p)
        .map(|a| vec![a, 1])
        .chain((0..p).flat_map(|a| (0..p).map(move |b| vec![b, a, 1])));
    for t in tests {
        let w = sub(p, &powmod(p, &t, e as u64, &h), &one);
        let g = gcd(p, &h, &w);
        let dg = g.len().saturating_sub(1);
        if dg > 0 && dg < n {
            let other = divrem(p, &h, &g).0;
            return edf(p, g, d, out) && edf(p, monic(p, &other), d, out);
        }
    }
    false
}

#[allow(clippy::type_complexity)]
pub fn small_factors(p: u64, f: &[u64]) -> Result<Option<(Vec<u64>, Vec<Poly>)>, String> {
    let fm = monic(p, f);
    if fm.len() <= 1 {
        return Ok(None);
    }
    let n = fm.len() - 1;
    let x: Poly = vec![0, 1];
    let xp = powmod(p, &x, p, &fm);
    let lin = gcd(p, &fm, &sub(p, &xp, &x));
    let rest = monic(p, &divrem(p, &fm, &lin).0);
    let quad = if rest.len() > 1 {
        let mut xp2 = powmod(p, &x, p, &rest);
        xp2 = powmod(p, &xp2, p, &rest);
        gcd(p, &rest, &sub(p, &xp2, &x))
    } else {
        vec![1]
    };
    if lin.len().saturating_sub(1) + quad.len().saturating_sub(1) != n {
        return Ok(None);
    }
    let mut linear = vec![];
    if !edf(p, lin, 1, &mut linear) {
        return Err("edf linear failed".into());
    }
    let mut quads = vec![];
    if !edf(p, quad, 2, &mut quads) {
        return Err("edf quadratic failed".into());
    }
    let mut roots: Vec<u64> = linear.iter().map(|l| (p - l[0]) % p).collect();
    roots.sort_unstable();
    quads.sort();
    Ok(Some((roots, quads)))
}

fn matchings<T: Copy>(pts: &[T]) -> Vec<Vec<(T, T)>> {
    if pts.is_empty() {
        return vec![vec![]];
    }
    let mut out = vec![];
    let first = pts[0];
    for i in 1..pts.len() {
        let rest: Vec<T> = pts[1..]
            .iter()
            .enumerate()
            .filter(|(j, _)| *j + 1 != i)
            .map(|(_, &x)| x)
            .collect();
        for mut m in matchings(&rest) {
            m.insert(0, (first, pts[i]));
            out.push(m);
        }
    }
    out
}

fn as_quad(a: &[u64]) -> Quad {
    [
        a.first().copied().unwrap_or(0),
        a.get(1).copied().unwrap_or(0),
        a.get(2).copied().unwrap_or(0),
    ]
}

/// Every `F_p` quadratic splitting `f = G1 G2 G3` (Smith / ecdb convention).
pub fn quadratic_splittings(p: u64, f: &[u64]) -> Result<Vec<[Quad; 3]>, String> {
    let f = trim(f.to_vec());
    let n = f.len().saturating_sub(1);
    if !(n == 5 || n == 6) {
        return Err(format!("degree {n} is not 5 or 6"));
    }
    let Some((roots, quads)) = small_factors(p, &f)? else {
        return Ok(vec![]);
    };
    let mut pts: Vec<Option<u64>> = roots.iter().map(|&r| Some(r)).collect();
    if n == 5 {
        pts.insert(0, None);
    }
    let lc = f[n];
    let mut out = vec![];
    for m in matchings(&pts) {
        let mut gs: Vec<Poly> = quads.clone();
        for (a, b) in m {
            gs.push(match (a, b) {
                (Some(a), Some(b)) => vec![a * b % p, (2 * p - a - b) % p, 1],
                (None, Some(r)) | (Some(r), None) => vec![(p - r) % p, 1],
                (None, None) => unreachable!("one root at infinity"),
            });
        }
        gs.sort_by(|x, y| (x.len(), x.as_slice()).cmp(&(y.len(), y.as_slice())));
        gs[0] = scale(p, &gs[0], lc);
        let split = [as_quad(&gs[0]), as_quad(&gs[1]), as_quad(&gs[2])];
        let prod = mul(p, &mul(p, &gs[0], &gs[1]), &gs[2]);
        if prod != f {
            return Err(format!("{split:?} does not multiply to f"));
        }
        out.push(split);
    }
    Ok(out)
}

fn bracket(p: u64, a: &Quad, b: &Quad) -> Poly {
    let (a, b) = (trim(a.to_vec()), trim(b.to_vec()));
    sub(p, &mul(p, &derivative(p, &a), &b), &mul(p, &a, &derivative(p, &b)))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Richelot {
    Curve { delta: u64, f: Poly },
    Split { delta: u64, kernel: [Quad; 3] },
    Singular { delta: u64, f: Poly },
}

pub fn richelot(p: u64, g: &[Quad; 3]) -> Richelot {
    let m = |i: usize, j: usize| g[i][j] % p;
    let t = |a: u64, b: u64, c: u64, d: u64| (a * b % p + p - c * d % p) % p;
    let delta = (m(0, 0) * t(m(1, 1), m(2, 2), m(1, 2), m(2, 1)) % p + p
        - m(0, 1) * t(m(1, 0), m(2, 2), m(1, 2), m(2, 0)) % p
        + m(0, 2) * t(m(1, 0), m(2, 1), m(1, 1), m(2, 0)) % p)
        % p;
    if delta == 0 {
        return Richelot::Split {
            delta: 0,
            kernel: *g,
        };
    }
    let h = [
        bracket(p, &g[1], &g[2]),
        bracket(p, &g[2], &g[0]),
        bracket(p, &g[0], &g[1]),
    ];
    let f = scale(p, &mul(p, &mul(p, &h[0], &h[1]), &h[2]), inv(p, delta));
    let n = deg(&f);
    if !(n == 5 || n == 6) || !is_squarefree(&f, p) {
        return Richelot::Singular { delta, f };
    }
    Richelot::Curve { delta, f }
}

fn sqrt_fp(p: u64, a: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    (0..p).find(|&s| s * s % p == a)
}

/// Recover `(E1, E2)` cubics when `Δ = 0` and the involution is `F_p`-rational.
#[allow(clippy::needless_range_loop)]
pub fn split_elliptics(p: u64, fsex: &[u64], g: &[Quad; 3]) -> Option<(Poly, Poly)> {
    let neg = |x: u64| (p - x % p) % p;
    let sub1 = |a: u64, b: u64| (a + p - b % p) % p;
    let mul1 = |a: u64, b: u64| a * b % p;
    let rows: Vec<[u64; 3]> = g
        .iter()
        .map(|gi| [neg(gi[1]), gi[2] % p, neg(gi[0])])
        .collect();
    let mut alpha_beta_gamma = None;
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        let (u, v) = (rows[a], rows[b]);
        let c = (
            sub1(mul1(u[1], v[2]), mul1(u[2], v[1])),
            sub1(mul1(u[2], v[0]), mul1(u[0], v[2])),
            sub1(mul1(u[0], v[1]), mul1(u[1], v[0])),
        );
        if c != (0, 0, 0) {
            alpha_beta_gamma = Some(c);
            break;
        }
    }
    let (alpha, beta, gamma) = alpha_beta_gamma?;
    let mut fc = [0u64; 7];
    for (k, &c) in fsex.iter().enumerate().take(7) {
        fc[k] = c % p;
    }
    let mut fz = vec![0u64; 7];
    if gamma == 0 {
        if alpha == 0 {
            return None;
        }
        let r = neg(beta * inv(p, (alpha + alpha) % p) % p);
        let lin = vec![r, 1];
        let mut pw = vec![1u64];
        for k in 0..=6 {
            fz = addp(p, &fz, &scale(p, &pw, fc[k]));
            pw = mul(p, &pw, &lin);
        }
    } else {
        let disc = (alpha * alpha + gamma * beta) % p;
        let sq = sqrt_fp(p, disc)?;
        let r = (alpha + sq) % p * inv(p, gamma) % p;
        let s = sub1(alpha, sq) * inv(p, gamma) % p;
        let num = vec![r, neg(s)];
        let den = vec![1u64, neg(1)];
        for k in 0..=6 {
            let mut t = vec![fc[k]];
            for _ in 0..k {
                t = mul(p, &t, &num);
            }
            for _ in k..6 {
                t = mul(p, &t, &den);
            }
            fz = addp(p, &fz, &t);
        }
    }
    fz.resize(7, 0);
    if ![1, 3, 5].iter().all(|&k| fz[k] == 0) {
        return None;
    }
    let e1 = trim(vec![fz[0], fz[2], fz[4], fz[6]]);
    let e2 = trim(vec![fz[6], fz[4], fz[2], fz[0]]);
    if e1.len() < 4 || e2.len() < 4 {
        return None;
    }
    Some((e1, e2))
}

pub fn n_inf(f: &[u64], _p: u64, is_sq: &[bool]) -> u64 {
    let n = f.len().saturating_sub(1);
    if n == 5 {
        1
    } else if n == 6 {
        let lc = *f.last().unwrap_or(&0);
        if lc == 0 {
            1
        } else if is_sq[lc as usize] {
            2
        } else {
            0
        }
    } else {
        1
    }
}

pub fn counts(p: u64, f: &[u64], is_sq: &[bool], nu: u64) -> Option<(u64, u64)> {
    if !is_squarefree(f, p) {
        return None;
    }
    let inf = n_inf(f, p, is_sq);
    let n1 = count_hyp_fp(f, p, inf, is_sq);
    let inf2 = if f.len().saturating_sub(1) == 5 { 1 } else { 2 };
    let n2 = count_hyp_fp2(f, p, inf2, is_sq, nu);
    Some((n1, n2))
}

pub fn weil_of(p: u64, f: &[u64], is_sq: &[bool], nu: u64) -> Option<Weil> {
    let (n1, n2) = counts(p, f, is_sq, nu)?;
    weil_from_counts(p, n1, n2)
}

/// Monic model, then the `F_p`-twist that matches `want` if needed.
pub fn match_source(
    p: u64,
    f: &[u64],
    want: (u64, u64),
    is_sq: &[bool],
    nu: u64,
) -> Option<Poly> {
    let m = monic(p, f);
    if m.is_empty() {
        return None;
    }
    if counts(p, &m, is_sq, nu) == Some(want) {
        return Some(m);
    }
    let tw = scale(p, &m, nu);
    if counts(p, &tw, is_sq, nu) == Some(want) {
        return Some(monic(p, &tw));
    }
    None
}

pub fn is_even_sextic_form(p: u64, f: &[u64]) -> bool {
    let mut f = trim(f.to_vec());
    if f.len() != 7 || f[6] == 0 {
        return false;
    }
    f = monic(p, &f);
    f.len() == 7 && f[1] == 0 && f[3] == 0 && f[5] == 0 && f[0] != 0
}

/// True if some translate `f(x+t)` is in the even-sextic box.
#[allow(clippy::needless_range_loop, clippy::useless_vec)]
pub fn has_even_sextic_translate(p: u64, f: &[u64]) -> bool {
    let f = monic(p, f);
    if f.len() < 6 {
        return false;
    }
    let mut padded = vec![0u64; 7];
    for (i, &c) in f.iter().enumerate() {
        if i < 7 {
            padded[i] = c;
        }
    }
    for t in 0..p {
        let lin = vec![t, 1];
        let mut g = vec![0u64; 7];
        let mut pw = vec![1u64];
        for k in 0..=6 {
            g = addp(p, &g, &scale(p, &pw, padded[k]));
            pw = mul(p, &pw, &lin);
        }
        g.resize(7, 0);
        if is_even_sextic_form(p, &g) {
            return true;
        }
    }
    false
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum WalkHit {
    SplitKernel {
        depth: u32,
        traces: Option<(i64, i64)>,
        even_form: bool,
    },
    Miss {
        nodes: usize,
        max_depth_seen: u32,
        reason: &'static str,
    },
}

#[derive(Clone, Debug)]
pub struct WalkReport {
    pub p: u64,
    pub t: i64,
    pub s: i64,
    pub start: Poly,
    pub hit: WalkHit,
    pub l_mismatches: u64,
    pub e_mismatches: u64,
    pub singular: u64,
    pub nodes: usize,
    pub start_splittings: usize,
}

pub fn walk_from(
    p: u64,
    start: &[u64],
    is_sq: &[bool],
    nu: u64,
    max_depth: u32,
    max_nodes: usize,
) -> WalkReport {
    let start = monic(p, start);
    let src = weil_of(p, &start, is_sq, nu).expect("start must have a Weil polynomial");
    let want = (src.n1, src.n2);
    let mut seen: BTreeSet<Poly> = BTreeSet::new();
    let mut q: VecDeque<(Poly, u32)> = VecDeque::new();
    seen.insert(start.clone());
    q.push_back((start.clone(), 0));
    let mut l_mismatches = 0u64;
    let mut e_mismatches = 0u64;
    let mut singular = 0u64;
    let mut max_depth_seen = 0u32;
    let start_splittings = quadratic_splittings(p, &start).map(|s| s.len()).unwrap_or(0);
    while let Some((f, d)) = q.pop_front() {
        max_depth_seen = max_depth_seen.max(d);
        let splits = match quadratic_splittings(p, &f) {
            Ok(s) => s,
            Err(_) => continue,
        };
        for g in splits {
            match richelot(p, &g) {
                Richelot::Split { kernel, .. } => {
                    let traces = split_elliptics(p, &f, &kernel).and_then(|(e1, e2)| {
                        let t1 = elliptic_trace(&e1, p, is_sq)?;
                        let t2 = elliptic_trace(&e2, p, is_sq)?;
                        let (u, v) = if t1 >= t2 { (t1, t2) } else { (t2, t1) };
                        match src.kind {
                            SplitKind::Split { t1: w1, t2: w2 } if (w1, w2) == (u, v) => {
                                Some((u, v))
                            }
                            SplitKind::Split { .. } => {
                                e_mismatches += 1;
                                None
                            }
                            _ => Some((u, v)),
                        }
                    });
                    return WalkReport {
                        p,
                        t: src.t,
                        s: src.s,
                        start,
                        hit: WalkHit::SplitKernel {
                            depth: d,
                            traces,
                            even_form: has_even_sextic_translate(p, &f),
                        },
                        l_mismatches,
                        e_mismatches,
                        singular,
                        nodes: seen.len(),
                        start_splittings,
                    };
                }
                Richelot::Curve { f: img, .. } => {
                    let Some(matched) = match_source(p, &img, want, is_sq, nu) else {
                        l_mismatches += 1;
                        continue;
                    };
                    if d + 1 > max_depth {
                        continue;
                    }
                    if seen.insert(matched.clone()) {
                        q.push_back((matched, d + 1));
                        if seen.len() >= max_nodes {
                            return WalkReport {
                                p,
                                t: src.t,
                                s: src.s,
                                start,
                                hit: WalkHit::Miss {
                                    nodes: seen.len(),
                                    max_depth_seen: max_depth_seen.max(d + 1),
                                    reason: "max_nodes",
                                },
                                l_mismatches,
                                e_mismatches,
                                singular,
                                nodes: seen.len(),
                                start_splittings,
                            };
                        }
                    }
                }
                Richelot::Singular { .. } => {
                    singular += 1;
                }
            }
        }
    }
    WalkReport {
        p,
        t: src.t,
        s: src.s,
        start,
        hit: WalkHit::Miss {
            nodes: seen.len(),
            max_depth_seen,
            reason: "exhausted",
        },
        l_mismatches,
        e_mismatches,
        singular,
        nodes: seen.len(),
        start_splittings,
    }
}

#[derive(Clone, Debug, Default)]
pub struct ClassModels {
    pub first: Option<Poly>,
    pub last: Option<Poly>,
    pub n: u64,
}

pub fn even_sextic_keys(p: u64) -> BTreeSet<(i64, i64)> {
    let c = census::census_even_sextic(p);
    census::split_class_keys(&c).into_iter().collect()
}

pub fn quintic_split_models(p: u64) -> BTreeMap<(i64, i64), ClassModels> {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    let mut map: BTreeMap<(i64, i64), ClassModels> = BTreeMap::new();
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let f = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&f, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &f, &is_sq, nu) else {
                            continue;
                        };
                        if !matches!(w.kind, SplitKind::Split { .. }) {
                            continue;
                        }
                        let e = map.entry((w.t, w.s)).or_default();
                        e.n += 1;
                        if e.first.is_none() {
                            e.first = Some(f.clone());
                        }
                        e.last = Some(f);
                    }
                }
            }
        }
    }
    map
}

pub fn simple_first_model(p: u64) -> Option<(Weil, Poly)> {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let f = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&f, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &f, &is_sq, nu) else {
                            continue;
                        };
                        if matches!(w.kind, SplitKind::Simple) {
                            return Some((w, f));
                        }
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct PrimeWalk {
    pub p: u64,
    pub split_classes: usize,
    pub even_keys: usize,
    pub no_witness: usize,
    pub hits_a: usize,
    pub hits_b: usize,
    pub aa_disagree: usize,
    pub l_mismatches: u64,
    pub e_mismatches: u64,
    /// Extra scan, not used to choose bounds: no-witness classes that contain
    /// at least one quintic with a `Δ = 0` kernel.
    pub delta0_classes: usize,
    pub delta0_models: u64,
    pub reports: Vec<(WalkReport, WalkReport)>,
}

pub fn walk_prime(p: u64) -> PrimeWalk {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    let even = even_sextic_keys(p);
    let models = quintic_split_models(p);
    let mut no_keys: Vec<(i64, i64)> = models.keys().copied().filter(|k| !even.contains(k)).collect();
    no_keys.sort_unstable();
    let mut hits_a = 0;
    let mut hits_b = 0;
    let mut aa_disagree = 0;
    let mut l_mismatches = 0;
    let mut e_mismatches = 0;
    let mut reports = Vec::new();
    let mut delta0_class_keys: BTreeSet<(i64, i64)> = BTreeSet::new();
    let mut delta0_models = 0u64;
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let f = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&f, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &f, &is_sq, nu) else {
                            continue;
                        };
                        if !matches!(w.kind, SplitKind::Split { .. }) {
                            continue;
                        }
                        let key = (w.t, w.s);
                        if even.contains(&key) {
                            continue;
                        }
                        let Ok(splits) = quadratic_splittings(p, &f) else {
                            continue;
                        };
                        if splits
                            .iter()
                            .any(|g| matches!(richelot(p, g), Richelot::Split { .. }))
                        {
                            delta0_models += 1;
                            delta0_class_keys.insert(key);
                        }
                    }
                }
            }
        }
    }
    for key in &no_keys {
        let cm = models.get(key).unwrap();
        let fa = cm.first.as_ref().unwrap();
        let fb = cm.last.as_ref().unwrap();
        let ra = walk_from(p, fa, &is_sq, nu, MAX_DEPTH, MAX_NODES);
        let rb = walk_from(p, fb, &is_sq, nu, MAX_DEPTH, MAX_NODES);
        let ha = matches!(ra.hit, WalkHit::SplitKernel { .. });
        let hb = matches!(rb.hit, WalkHit::SplitKernel { .. });
        if ha {
            hits_a += 1;
        }
        if hb {
            hits_b += 1;
        }
        if ha != hb {
            aa_disagree += 1;
        }
        l_mismatches += ra.l_mismatches + rb.l_mismatches;
        e_mismatches += ra.e_mismatches + rb.e_mismatches;
        reports.push((ra, rb));
    }
    PrimeWalk {
        p,
        split_classes: models.len(),
        even_keys: even.len(),
        no_witness: no_keys.len(),
        hits_a,
        hits_b,
        aa_disagree,
        l_mismatches,
        e_mismatches,
        delta0_classes: delta0_class_keys.len(),
        delta0_models,
        reports,
    }
}

pub fn even_sextic_delta0_count(p: u64, limit: u64) -> (u64, u64) {
    let mut tried = 0u64;
    let mut hits = 0u64;
    'outer: for a in 0..p {
        for b in 0..p {
            for c in 1..p {
                let f = even_sextic_poly(p, a, b, c);
                if !is_squarefree(&f, p) {
                    continue;
                }
                tried += 1;
                if let Ok(splits) = quadratic_splittings(p, &f) {
                    if splits.iter().any(|g| matches!(richelot(p, g), Richelot::Split { .. })) {
                        hits += 1;
                    }
                }
                if tried >= limit {
                    break 'outer;
                }
            }
        }
    }
    (tried, hits)
}

pub fn holdout_key(w: &PrimeWalk) -> Option<(i64, i64)> {
    w.reports
        .iter()
        .map(|(r, _)| (r.t, r.s))
        .max_by_key(|&(t, s)| (t, s))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 1_147_315_335_770_252_535);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(MAX_DEPTH, 8);
        assert_eq!(MAX_NODES, 4000);
    }

    #[test]
    fn even_sextic_has_delta0_at_p11() {
        let (tried, hits) = even_sextic_delta0_count(11, 80);
        assert!(tried > 0);
        assert!(hits > 0, "H-pos: expected a Δ=0 kernel among even-sextics");
    }

    #[test]
    fn richelot_preserves_weil_p7() {
        let p = 7u64;
        let is_sq = squares_table(p);
        let nu = nonsquare(p, &is_sq);
        let f = quintic_poly([1, 0, 1, 0, 1]);
        if !is_squarefree(&f, p) {
            return;
        }
        let src = weil_of(p, &f, &is_sq, nu).unwrap();
        let want = (src.n1, src.n2);
        let splits = quadratic_splittings(p, &f).unwrap();
        let mut checked = 0u32;
        for g in splits {
            if let Richelot::Curve { f: img, .. } = richelot(p, &g) {
                let matched = match_source(p, &img, want, &is_sq, nu);
                assert!(matched.is_some(), "H-L failed on a smooth image");
                checked += 1;
            }
        }
        let _ = checked;
    }

    #[test]
    fn simple_class_never_splits_p5() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nu = nonsquare(p, &is_sq);
        let (w, f) = simple_first_model(p).expect("a simple quintic");
        assert!(matches!(w.kind, SplitKind::Simple));
        let r = walk_from(p, &f, &is_sq, nu, MAX_DEPTH, MAX_NODES);
        assert!(
            matches!(r.hit, WalkHit::Miss { .. }),
            "H-neg: simple class hit Δ=0"
        );
        assert_eq!(r.l_mismatches, 0);
    }

    #[test]
    fn walk_replay_p5_first_class() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nu = nonsquare(p, &is_sq);
        let even = even_sextic_keys(p);
        let models = quintic_split_models(p);
        let key = models
            .keys()
            .copied()
            .find(|k| !even.contains(k))
            .expect("a no-witness split class at p=5");
        let fa = models[&key].first.as_ref().unwrap();
        let a = walk_from(p, fa, &is_sq, nu, MAX_DEPTH, MAX_NODES);
        let b = walk_from(p, fa, &is_sq, nu, MAX_DEPTH, MAX_NODES);
        assert_eq!(format!("{:?}", a.hit), format!("{:?}", b.hit));
        assert_eq!(a.nodes, b.nodes);
        assert_eq!(a.l_mismatches, 0);
        assert_eq!(b.l_mismatches, 0);
    }

    #[test]
    fn quadratic_splittings_multiply() {
        let p = 11u64;
        let f = vec![1, 2, 3, 4, 5, 1];
        if !is_squarefree(&f, p) {
            return;
        }
        let splits = quadratic_splittings(p, &f).unwrap();
        for g in splits {
            let p0 = trim(g[0].to_vec());
            let p1 = trim(g[1].to_vec());
            let p2 = trim(g[2].to_vec());
            assert_eq!(mul(p, &mul(p, &p0, &p1), &p2), trim(f.clone()));
            for x in 0..p {
                let v = eval(p, &f, x);
                let w = eval(p, &p0, x) * eval(p, &p1, x) % p * eval(p, &p2, x) % p;
                assert_eq!(v, w);
            }
        }
    }
}
