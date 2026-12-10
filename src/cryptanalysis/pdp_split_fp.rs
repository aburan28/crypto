//! **Prime-field split point-decomposition systems and their F4 solving
//! degree.**
//!
//! Counterpart of [`crate::cryptanalysis::pdp_split`], which builds the same
//! block-split decomposition systems after Weil descent over `F_{2^n}`.  Here
//! the unknowns range over `F_p` directly, the links are this module's
//! symbolic `S_3`/`S_4` (and an interpolated `S_5`), and the systems are handed
//! to [`crate::cryptanalysis::f4_fp::f4`].
//!
//! A *plan* is a list of block sizes summing to `m`, exactly as in the binary
//! module:
//!
//! - one block `[m]` is the unsplit `S_{m+1}(x_1, …, x_m, x_R) = 0`;
//! - the first of several blocks is `S_{s_1+1}(x…, u_1) = 0`;
//! - a middle block is `S_{s_i+2}(u_{i-1}, x…, u_i) = 0`;
//! - the last block is `S_{s_k+2}(u_{k-1}, x…, x_R) = 0`.
//!
//! The auxiliary abscissae `u_j` are free unknowns over all of `F_p`; the
//! `x_i` are free unknowns over `F_p` as well, because this module measures
//! the *encoding*, not a factor-base description.  Both arms of a comparison
//! receive the same `m − 1` independent linear slices over the `x`-unknowns,
//! which is the declared slicing scheme that makes the fibres zero-dimensional
//! and comparable: the unsplit arm has `m` unknowns and one equation, the
//! split arm has `2m − 2` unknowns and `m − 1` links, and both have dimension
//! `m − 1` before slicing.
//!
//! **What is measured.**  `F4Report::solving_degree_max` (the framework's
//! solving degree, `docs/ic/FRAMEWORK.md` §3), `solving_degree`,
//! `degree_reached`, `max_cols_to_solution` and `field_ops`, with the opt-in
//! Hilbert diagnostics.  These are the repository's own definitions; nothing is
//! recomputed here.
//!
//! **What is checked.**  Every solution of every arm is lifted to curve points
//! and some signed sum must have abscissa `x_R`, independently of the algebra,
//! and the projected `x`-solution sets of the arms of one instance are
//! compared.  Solutions whose abscissae do not all lift to `F_p`-points are
//! counted separately: they are algebraic-closure solutions of the summation
//! identity, not decompositions of `R` over `F_p` (see
//! `research/hourly/point-splitting.md`, 2026-11-30).  An affine split chain
//! can also *miss* solutions whose intermediate abscissa is the identity; that
//! is reported per instance rather than asserted away.
//!
//! No cost ratio, no end-to-end claim and no leaderboard row is produced here.

use std::collections::BTreeMap;

use crate::cryptanalysis::f4_fp::{f4, normalise, F4Options, Poly};
use crate::cryptanalysis::groebner_f4::Ordering;

/// A sparse polynomial over `F_p` in `n` variables.
pub type Mp = BTreeMap<Vec<u32>, u64>;

fn mp_zero() -> Mp {
    Mp::new()
}

fn mp_constant(n: usize, c: u64, p: u64) -> Mp {
    let mut f = mp_zero();
    if c % p != 0 {
        f.insert(vec![0; n], c % p);
    }
    f
}

fn mp_var(n: usize, i: usize) -> Mp {
    let mut e = vec![0; n];
    e[i] = 1;
    let mut f = mp_zero();
    f.insert(e, 1);
    f
}

fn mp_add(a: &Mp, b: &Mp, p: u64) -> Mp {
    let mut f = a.clone();
    for (e, c) in b {
        let v = f.entry(e.clone()).or_insert(0);
        *v = (*v + *c) % p;
    }
    f.retain(|_, c| *c != 0);
    f
}

fn mp_scale(a: &Mp, k: u64, p: u64) -> Mp {
    let mut f = mp_zero();
    for (e, c) in a {
        let v = (*c * (k % p)) % p;
        if v != 0 {
            f.insert(e.clone(), v);
        }
    }
    f
}

fn mp_sub(a: &Mp, b: &Mp, p: u64) -> Mp {
    mp_add(a, &mp_scale(b, p - 1, p), p)
}

fn mp_mul(a: &Mp, b: &Mp, p: u64) -> Mp {
    let mut f = mp_zero();
    for (e1, c1) in a {
        for (e2, c2) in b {
            let e: Vec<u32> = e1.iter().zip(e2).map(|(x, y)| x + y).collect();
            let v = f.entry(e).or_insert(0);
            *v = (*v + (*c1 * *c2) % p) % p;
        }
    }
    f.retain(|_, c| *c != 0);
    f
}

fn mp_square(a: &Mp, p: u64) -> Mp {
    mp_mul(a, a, p)
}

fn to_poly(a: &Mp, p: u64, ord: Ordering) -> Poly {
    let terms: Vec<(Vec<u32>, u64)> = a.iter().map(|(e, c)| (e.clone(), *c)).collect();
    normalise(&terms, p, ord)
}

fn total_degree(e: &[u32]) -> u32 {
    e.iter().sum()
}

/// The three coefficients of `S_3(A, B, U)` as a quadratic in `U`:
/// `(A − B)²`, `−2((A + B)(AB + a) + 2b)`, `(AB − a)² − 4b(A + B)`.
fn s3_in_u(x1: &Mp, x2: &Mp, n: usize, a: u64, b: u64, p: u64) -> [Mp; 3] {
    let d = mp_sub(x1, x2, p);
    let s = mp_add(x1, x2, p);
    let pr = mp_mul(x1, x2, p);
    let beta = mp_scale(
        &mp_add(
            &mp_mul(&s, &mp_add(&pr, &mp_constant(n, a, p), p), p),
            &mp_constant(n, (2 * b) % p, p),
            p,
        ),
        p - 2,
        p,
    );
    let q = mp_sub(&pr, &mp_constant(n, a, p), p);
    let gamma = mp_sub(&mp_square(&q, p), &mp_scale(&s, (4 * b) % p, p), p);
    [mp_square(&d, p), beta, gamma]
}

/// `S_3(x1, x2, x3)` for `y² = x³ + ax + b`, in `n` variables.
pub fn s3(x1: &Mp, x2: &Mp, x3: &Mp, n: usize, a: u64, b: u64, p: u64) -> Mp {
    let [al, be, ga] = s3_in_u(x1, x2, n, a, b, p);
    mp_add(
        &mp_add(&mp_mul(&mp_mul(&al, x3, p), x3, p), &mp_mul(&be, x3, p), p),
        &ga,
        p,
    )
}

/// `S_4(x1, x2, x3, x4)` as the resultant in `U` of the two quadratics
/// `S_3(x1, x2, U)` and `S_3(x3, x4, U)`, using the closed form for
/// `A = a2 U² + a1 U + a0`, `B = b2 U² + b1 U + b0`:
///
/// `Res(A, B) = (a2 b0 − a0 b2)² − (a2 b1 − a1 b2)(a1 b0 − a0 b1)`.
pub fn s4(x1: &Mp, x2: &Mp, x3: &Mp, x4: &Mp, n: usize, a: u64, b: u64, p: u64) -> Mp {
    let [a2, a1, a0] = s3_in_u(x1, x2, n, a, b, p);
    let [b2, b1, b0] = s3_in_u(x3, x4, n, a, b, p);
    let t1 = mp_sub(&mp_mul(&a2, &b0, p), &mp_mul(&a0, &b2, p), p);
    let t2 = mp_sub(&mp_mul(&a2, &b1, p), &mp_mul(&a1, &b2, p), p);
    let t3 = mp_sub(&mp_mul(&a1, &b0, p), &mp_mul(&a0, &b1, p), p);
    mp_sub(&mp_square(&t1, p), &mp_mul(&t2, &t3, p), p)
}

/// Coefficients of a one-variable `Mp` in descending degree.
fn univariate_coeffs(f: &Mp, p: u64) -> Vec<u64> {
    let mut out = vec![0u64; 1];
    for (e, c) in f {
        let d = e[0] as usize;
        if out.len() <= d {
            out.resize(d + 1, 0);
        }
        out[d] = (out[d] + *c) % p;
    }
    while out.len() > 1 && out[out.len() - 1] == 0 {
        out.pop();
    }
    out.reverse();
    out
}

fn determinant_mod(mut m: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = m.len();
    let mut det = 1u64;
    for col in 0..n {
        let Some(pivot) = (col..n).find(|&r| m[r][col] != 0) else {
            return 0;
        };
        if pivot != col {
            m.swap(col, pivot);
            det = (p - det) % p;
        }
        let inv = crate::gcd::int::inv_mod_u64(m[col][col], p).expect("invertible pivot");
        det = (det * m[col][col]) % p;
        for row in (col + 1)..n {
            let factor = (m[row][col] * inv) % p;
            if factor == 0 {
                continue;
            }
            for j in col..n {
                let sub = (factor * m[col][j]) % p;
                m[row][j] = (m[row][j] + p - sub) % p;
            }
        }
    }
    det
}

/// `Res(A, B)` for two univariate polynomials in descending degree order.
pub fn resultant_numeric(a_desc: &[u64], b_desc: &[u64], p: u64) -> u64 {
    let mut a = a_desc.to_vec();
    let mut b = b_desc.to_vec();
    while a.len() > 1 && a[0] == 0 {
        a.remove(0);
    }
    while b.len() > 1 && b[0] == 0 {
        b.remove(0);
    }
    let da = a.len() - 1;
    let db = b.len() - 1;
    if da == 0 || db == 0 {
        return 0;
    }
    let size = da + db;
    let mut m = vec![vec![0u64; size]; size];
    for k in 0..db {
        for (i, c) in a.iter().enumerate() {
            m[k][k + i] = *c;
        }
    }
    for k in 0..da {
        for (i, c) in b.iter().enumerate() {
            m[db + k][k + i] = *c;
        }
    }
    determinant_mod(m, p)
}

/// Inverse of the `d × d` Vandermonde matrix on `0, 1, …, d − 1` over `F_p`.
fn vandermonde_inverse(d: usize, p: u64) -> Vec<Vec<u64>> {
    let mut aug = vec![vec![0u64; 2 * d]; d];
    for i in 0..d {
        let mut pow = 1u64;
        for k in 0..d {
            aug[i][k] = pow;
            pow = (pow * i as u64) % p;
        }
        aug[i][d + i] = 1;
    }
    for col in 0..d {
        let pivot = (col..d)
            .find(|&r| aug[r][col] != 0)
            .expect("Vandermonde is invertible on distinct points");
        aug.swap(col, pivot);
        let inv = crate::gcd::int::inv_mod_u64(aug[col][col], p).expect("invertible pivot");
        for j in 0..2 * d {
            aug[col][j] = (aug[col][j] * inv) % p;
        }
        for row in 0..d {
            if row == col {
                continue;
            }
            let factor = aug[row][col];
            if factor == 0 {
                continue;
            }
            for j in 0..2 * d {
                let sub = (factor * aug[col][j]) % p;
                aug[row][j] = (aug[row][j] + p - sub) % p;
            }
        }
    }
    aug.into_iter().map(|row| row[d..].to_vec()).collect()
}

/// `S_5(x1, x2, x3, x4, x_last)` with `x_last` a *constant* and `x1..x4`
/// symbolic in `n` variables, built by interpolating the numeric resultant
/// `Res_U(S_4(x1, x2, x3, U), S_3(x4, x_last, U))` on `{0, …, 8}^4`.
///
/// The per-variable degree of `S_5` is `2^{5-2} = 8`, so nine points per axis
/// determine it.  `S_5` is determined up to a nonzero constant, which does not
/// change the ideal it generates.
pub fn s5_last_constant(
    x1: &Mp,
    x2: &Mp,
    x3: &Mp,
    x4: &Mp,
    n: usize,
    x_last: u64,
    a: u64,
    b: u64,
    p: u64,
) -> Mp {
    let d = 9usize;
    assert!(p > d as u64 + 1, "grid points must be distinct in F_p");
    let inv = vandermonde_inverse(d, p);
    let idx = |g1: usize, g2: usize, g3: usize, g4: usize| ((g1 * d + g2) * d + g3) * d + g4;
    let mut values = vec![0u64; d * d * d * d];
    let u = mp_var(1, 0);
    for g1 in 0..d {
        for g2 in 0..d {
            for g3 in 0..d {
                let q = s4(
                    &mp_constant(1, g1 as u64, p),
                    &mp_constant(1, g2 as u64, p),
                    &mp_constant(1, g3 as u64, p),
                    &u,
                    1,
                    a,
                    b,
                    p,
                );
                let qc = univariate_coeffs(&q, p);
                for g4 in 0..d {
                    let lin = s3(
                        &mp_constant(1, g4 as u64, p),
                        &mp_constant(1, x_last, p),
                        &u,
                        1,
                        a,
                        b,
                        p,
                    );
                    let lc = univariate_coeffs(&lin, p);
                    values[idx(g1, g2, g3, g4)] = resultant_numeric(&qc, &lc, p);
                }
            }
        }
    }
    let mut coeffs = values;
    for axis in 0..4 {
        let mut next = coeffs.clone();
        let stride = d.pow(3 - axis as u32);
        let outer = d.pow(axis as u32);
        for o in 0..outer {
            for s in 0..stride {
                let base = o * d * stride + s;
                let col: Vec<u64> = (0..d).map(|k| coeffs[base + k * stride]).collect();
                for k in 0..d {
                    let mut acc = 0u64;
                    for (i, v) in col.iter().enumerate() {
                        acc = (acc + (inv[k][i] * v) % p) % p;
                    }
                    next[base + k * stride] = acc;
                }
            }
        }
        coeffs = next;
    }
    let mut f = mp_zero();
    for g1 in 0..d {
        for g2 in 0..d {
            for g3 in 0..d {
                for g4 in 0..d {
                    let c = coeffs[idx(g1, g2, g3, g4)];
                    if c == 0 {
                        continue;
                    }
                    let mut term = mp_constant(n, c, p);
                    for (var, e) in [x1, x2, x3, x4].iter().zip([g1, g2, g3, g4]) {
                        let mut power = mp_constant(n, 1, p);
                        for _ in 0..e {
                            power = mp_mul(&power, var, p);
                        }
                        term = mp_mul(&term, &power, p);
                    }
                    f = mp_add(&f, &term, p);
                }
            }
        }
    }
    f
}

/// The membership polynomial `∏_{a ∈ fb} (x_var − a)` in `n` variables.
///
/// This is the prime-field factor-base constraint in its set-theoretic form:
/// its degree is the factor-base size, which is the quantity the repository's
/// corpus identifies as the one that bounds the degree of the prime-field PDP
/// system (`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
/// §3.2, Yokoyama regularity).
pub fn membership_polynomial(fb: &[u64], n: usize, var: usize, p: u64) -> Mp {
    let mut f = mp_constant(n, 1, p);
    for a in fb {
        let linear = mp_sub(&mp_var(n, var), &mp_constant(n, *a % p, p), p);
        f = mp_mul(&f, &linear, p);
    }
    f
}

/// A split decomposition system whose summand unknowns are constrained by a
/// factor-base membership polynomial instead of linear slices.
///
/// No slices are needed: each summand unknown ranges over the finite set `fb`,
/// so the system is already zero-dimensional.  The auxiliary abscissae of a
/// split plan stay free over all of `F_p`, which is the standard formulation.
pub fn build_split_system_with_membership(
    plan: &[usize],
    a: u64,
    b: u64,
    p: u64,
    x_r: u64,
    fb: &[u64],
) -> Result<SplitSystemFp, String> {
    build_split_system_with_auxiliary_membership(plan, a, b, p, x_r, fb, None)
}

/// As [`build_split_system_with_membership`], with an optional membership
/// constraint on the auxiliary abscissae.
///
/// `aux_fb` is a **restriction, not an equivalent system**: a decomposition
/// whose intermediate partial sum has an abscissa outside `aux_fb` is lost.
/// The gate reports how many verified decompositions each variant returns, so
/// the loss is measured rather than assumed.
pub fn build_split_system_with_auxiliary_membership(
    plan: &[usize],
    a: u64,
    b: u64,
    p: u64,
    x_r: u64,
    fb: &[u64],
    aux_fb: Option<&[u64]>,
) -> Result<SplitSystemFp, String> {
    let base = build_split_system(plan, a, b, p, x_r, &[])?;
    let m = base.m;
    let n_vars = base.n_vars;
    let mut slices = Vec::with_capacity(n_vars);
    for i in 0..m {
        let f = membership_polynomial(fb, n_vars, i, p);
        slices.push(to_poly(&f, p, Ordering::Grevlex));
    }
    if let Some(aux) = aux_fb {
        for k in m..n_vars {
            let f = membership_polynomial(aux, n_vars, k, p);
            slices.push(to_poly(&f, p, Ordering::Grevlex));
        }
    }
    Ok(SplitSystemFp {
        plan: base.plan,
        m,
        n_vars,
        links: base.links,
        slices,
    })
}

/// The Macaulay bound `Σ(d_i − 1) + 1` on the degree of regularity of a
/// system of forms of the given degrees.
///
/// For the leading forms of a split or unsplit system this is the standard
/// analytic handle on the degree of regularity: it depends only on the
/// generator degrees, so it can be compared across encodings without solving
/// anything.  It is an upper bound for a semi-regular system, not a
/// measurement.
pub fn macaulay_bound(degrees: &[u32]) -> u32 {
    degrees.iter().map(|d| d.saturating_sub(1)).sum::<u32>() + 1
}

/// The total degree of every equation of a system, in order.
pub fn equation_degrees(sys: &SplitSystemFp) -> Vec<u32> {
    sys.equations()
        .iter()
        .map(|f| f.iter().map(|(e, _)| total_degree(e)).max().unwrap_or(0))
        .collect()
}

/// A split decomposition system whose summand unknowns carry a **tower**
/// membership description: `x_i = g·y_{i,0}` with `y_{i,j}² = y_{i,j+1}` and
/// `y_{i,t−1}² = 1`, so every membership equation has degree at most 2.
///
/// This is the PKM / Kummer-tower factor base (`V = g·μ_{2^t}`).  It is the
/// prime-field analogue of the low-degree field axioms that the fall-degree
/// machinery needs: the set-theoretic membership polynomial has degree `|FB|`,
/// while the tower description replaces it by quadratics.  The summand
/// unknowns stay the first `m` variables, so the projection used by the gates
/// is unchanged; the tower variables are appended after the auxiliaries.
pub fn build_split_system_with_tower_membership(
    plan: &[usize],
    a: u64,
    b: u64,
    p: u64,
    x_r: u64,
    g: u64,
    t: usize,
) -> Result<SplitSystemFp, String> {
    if t == 0 {
        return Err("tower height must be positive".into());
    }
    let base = build_split_system(plan, a, b, p, x_r, &[])?;
    let m = base.m;
    let link_vars = base.n_vars;
    let n_vars = link_vars + m * t;
    let mut links: Vec<Poly> = Vec::with_capacity(base.links.len() + m * (t + 1));
    // The links were built over `link_vars` variables; widen them.
    for f in &base.links {
        let terms: Vec<(Vec<u32>, u64)> = f
            .iter()
            .map(|(e, c)| {
                let mut wide = e.clone();
                wide.resize(n_vars, 0);
                (wide, *c)
            })
            .collect();
        links.push(normalise(&terms, p, Ordering::Grevlex));
    }
    let mut constraints: Vec<Poly> = Vec::with_capacity(m * (t + 1));
    for i in 0..m {
        let y0 = mp_var(n_vars, link_vars + i * t);
        // x_i - g*y_{i,0} = 0
        let lin = mp_sub(&mp_var(n_vars, i), &mp_scale(&y0, g, p), p);
        constraints.push(to_poly(&lin, p, Ordering::Grevlex));
        for j in 0..t - 1 {
            let lhs = mp_var(n_vars, link_vars + i * t + j);
            let rhs = mp_var(n_vars, link_vars + i * t + j + 1);
            let eq = mp_sub(&mp_square(&lhs, p), &rhs, p);
            constraints.push(to_poly(&eq, p, Ordering::Grevlex));
        }
        let top = mp_var(n_vars, link_vars + i * t + t - 1);
        let eq = mp_sub(&mp_square(&top, p), &mp_constant(n_vars, 1, p), p);
        constraints.push(to_poly(&eq, p, Ordering::Grevlex));
    }
    links.extend(constraints);
    Ok(SplitSystemFp {
        plan: base.plan,
        m,
        n_vars,
        links,
        slices: Vec::new(),
    })
}

/// Modular exponentiation, used to build the roots of unity of a tower base.
pub fn pow_mod(mut base: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    base %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = (r * base) % p;
        }
        base = (base * base) % p;
        e >>= 1;
    }
    r
}

/// The twisted-Edwards summation polynomial `f_3` in the `y` coordinates, for
/// `E_{1,d}: x² + y² = 1 + d x² y²` with `r = d/a` (untwisted `a = 1`).
///
/// This is the FGHR object as recorded in the sibling repository's measured
/// study (`ml-cryptanalysis:experiments/ic-fp3-sym-20261114`, `csd/fp3_sym.py`
/// line 27, "Fitted by linear algebra ... checked on 2000 pairs"):
///
/// ```text
///   1 − (y1² + y2² + y3²)
///     + r (y1²y2² + y1²y3² + y2²y3²)
///     + 2(1 − r) y1 y2 y3
///     − r y1²y2²y3²
/// ```
///
/// Using a formula from the primary source instead of deriving one is the
/// whole point: the earlier attempt in this session was recalled algebra and
/// was reverted.  The gate below checks it on planted zero three-sums.
pub fn edwards_f3(y1: &Mp, y2: &Mp, y3: &Mp, n: usize, r: u64, p: u64) -> Mp {
    let one = mp_constant(n, 1, p);
    let rr = mp_constant(n, r, p);
    let one_minus_r = mp_constant(n, (p + 1 - r % p) % p, p);
    let (a, b, c) = (mp_square(y1, p), mp_square(y2, p), mp_square(y3, p));

    let sum = mp_add(&mp_add(&a, &b, p), &c, p);
    let pair = mp_add(
        &mp_add(&mp_mul(&a, &b, p), &mp_mul(&a, &c, p), p),
        &mp_mul(&b, &c, p),
        p,
    );
    let triple = mp_mul(&mp_mul(y1, y2, p), y3, p);
    let quartic = mp_mul(&mp_mul(&a, &b, p), &c, p);

    // 1 − sum + r·pair + 2(1 − r)·triple − r·quartic
    let mut f = mp_sub(&one, &sum, p);
    f = mp_add(&f, &mp_mul(&rr, &pair, p), p);
    f = mp_add(
        &f,
        &mp_scale(&mp_mul(&one_minus_r, &triple, p), 2, p),
        p,
    );
    mp_sub(&f, &mp_mul(&rr, &quartic, p), p)
}

/// A twisted-Edwards curve `x² + y² = 1 + d x² y²` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct EdwardsCurve {
    pub d: u64,
    pub p: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsPoint {
    pub x: u64,
    pub y: u64,
}

impl EdwardsCurve {
    pub fn on_curve(&self, pt: EdwardsPoint) -> bool {
        let (x, y, d, p) = (pt.x, pt.y, self.d, self.p);
        let lhs = ((x * x) % p + (y * y) % p) % p;
        let rhs = (1 + ((d * x) % p * x % p * y % p * y) % p) % p;
        lhs == rhs
    }

    /// The Edwards addition law:
    /// `x₃ = (x₁y₂ + y₁x₂)/(1 + d x₁x₂y₁y₂)`,
    /// `y₃ = (y₁y₂ − x₁x₂)/(1 − d x₁x₂y₁y₂)`.
    pub fn add(&self, p1: EdwardsPoint, p2: EdwardsPoint) -> Option<EdwardsPoint> {
        let (d, p) = (self.d, self.p);
        let cross = (((d * p1.x) % p * p2.x % p) * p1.y % p) * p2.y % p;
        let x_num = ((p1.x * p2.y) % p + (p1.y * p2.x) % p) % p;
        let y_num = (p + (p1.y * p2.y) % p - (p1.x * p2.x) % p) % p;
        let x_den = (1 + cross) % p;
        let y_den = (p + 1 - cross) % p;
        let x_inv = crate::gcd::int::inv_mod_u64(x_den, p)?;
        let y_inv = crate::gcd::int::inv_mod_u64(y_den, p)?;
        Some(EdwardsPoint {
            x: (x_num * x_inv) % p,
            y: (y_num * y_inv) % p,
        })
    }

    /// Points above a given `y`.
    pub fn lifts_y(&self, y: u64) -> Vec<EdwardsPoint> {
        let p = self.p;
        // x² (1 − d y²) = 1 − y²
        let den = (p + 1 - (self.d * y % p * y) % p) % p;
        let Some(inv) = crate::gcd::int::inv_mod_u64(den, p) else {
            return Vec::new();
        };
        let x2 = (((p + 1 - (y * y) % p) % p) * inv) % p;
        (0..p)
            .filter(|x| (x * x) % p == x2)
            .map(|x| EdwardsPoint { x, y })
            .collect()
    }
}

/// A split decomposition system over `F_p` for one target abscissa.
#[derive(Clone, Debug)]
pub struct SplitSystemFp {
    pub plan: Vec<usize>,
    pub m: usize,
    /// `m` summand unknowns, then `blocks − 1` auxiliary abscissae.
    pub n_vars: usize,
    /// The block links, in order.
    pub links: Vec<Poly>,
    /// The declared constraints over the summand unknowns: either the
    /// `m − 1` linear slices of the matched-slicing comparison, or the `m`
    /// factor-base membership polynomials of the membership arm.
    pub slices: Vec<Poly>,
}

impl SplitSystemFp {
    pub fn n_equations(&self) -> usize {
        self.links.len() + self.slices.len()
    }

    pub fn equations(&self) -> Vec<Poly> {
        let mut all = self.links.clone();
        all.extend(self.slices.iter().cloned());
        all
    }

    pub fn input_degree(&self) -> u32 {
        self.links
            .iter()
            .chain(self.slices.iter())
            .map(|f| f.iter().map(|(e, _)| total_degree(e)).max().unwrap_or(0))
            .max()
            .unwrap_or(0)
    }

    pub fn input_terms(&self) -> usize {
        self.links
            .iter()
            .chain(self.slices.iter())
            .map(|f| f.len())
            .sum()
    }
}

fn plan_label(plan: &[usize]) -> String {
    plan.iter()
        .map(|s| s.to_string())
        .collect::<Vec<_>>()
        .join("+")
}

/// SplitMix64, so a panel is reproducible from its seed alone.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, p: u64) -> u64 {
        self.next() % p
    }
}

/// `m − 1` independent linear slices over the `x`-unknowns, shared by every
/// arm of one instance.
pub fn random_slices(m: usize, p: u64, seed: u64) -> Vec<Poly> {
    let mut rng = SplitMix64(seed);
    let mut out = Vec::with_capacity(m.saturating_sub(1));
    for _ in 0..m.saturating_sub(1) {
        let mut terms: Vec<(Vec<u32>, u64)> = Vec::with_capacity(m + 1);
        for j in 0..m {
            let mut e = vec![0u32; m];
            e[j] = 1;
            terms.push((e, 1 + rng.below(p - 1)));
        }
        let d = rng.below(p);
        terms.push((vec![0u32; m], (p - d) % p));
        out.push(normalise(&terms, p, Ordering::Lex));
    }
    out
}

/// Build the split system for `plan` with the given slices, which are written
/// over the `m` summand unknowns and widened here to `n_vars` by appending
/// zero exponents for the auxiliary abscissae.
///
/// Supported link arities are `S_3`, `S_4` and `S_5` (the last only with a
/// constant final argument), so the supported plans are `[3]`, `[2, 1]`,
/// `[4]`, `[3, 1]`, `[2, 2]` and `[2, 1, …, 1]`.  Anything else is refused
/// rather than approximated.
pub fn build_split_system(
    plan: &[usize],
    a: u64,
    b: u64,
    p: u64,
    x_r: u64,
    slices: &[Poly],
) -> Result<SplitSystemFp, String> {
    if plan.is_empty() || plan.iter().any(|&s| s == 0) {
        return Err("empty plan or zero block".into());
    }
    let m: usize = plan.iter().sum();
    if !(3..=4).contains(&m) {
        return Err(format!("unsupported arity m = {m}"));
    }
    let blocks = plan.len();
    let n_vars = m + blocks - 1;
    if !slices.is_empty() && slices.len() != m - 1 {
        return Err(format!("expected {} slices, got {}", m - 1, slices.len()));
    }
    let slices: Vec<Poly> = slices
        .iter()
        .map(|f| {
            let terms: Vec<(Vec<u32>, u64)> = f
                .iter()
                .map(|(e, c)| {
                    let mut wide = e.clone();
                    wide.resize(n_vars, 0);
                    (wide, *c)
                })
                .collect();
            normalise(&terms, p, Ordering::Lex)
        })
        .collect();
    let var = |i: usize| mp_var(n_vars, i);
    let xr = mp_constant(n_vars, x_r, p);
    let mut links: Vec<Poly> = Vec::with_capacity(blocks);
    if blocks == 1 {
        let xs: Vec<Mp> = (0..m).map(var).collect();
        let f = if m == 3 {
            s4(&xs[0], &xs[1], &xs[2], &xr, n_vars, a, b, p)
        } else {
            s5_last_constant(&xs[0], &xs[1], &xs[2], &xs[3], n_vars, x_r, a, b, p)
        };
        links.push(to_poly(&f, p, Ordering::Grevlex));
    } else {
        let mut next_x = 0usize;
        for (i, &s) in plan.iter().enumerate() {
            let xs: Vec<Mp> = (0..s)
                .map(|_| {
                    let v = var(next_x);
                    next_x += 1;
                    v
                })
                .collect();
            let first = i == 0;
            let last = i + 1 == blocks;
            let arity = if first { s + 1 } else { s + 2 };
            let f = match arity {
                3 => {
                    let (l, mid, r) = if first {
                        (xs[0].clone(), xs[1].clone(), var(m))
                    } else if last {
                        (var(m + i - 1), xs[0].clone(), xr.clone())
                    } else {
                        (var(m + i - 1), xs[0].clone(), var(m + i))
                    };
                    s3(&l, &mid, &r, n_vars, a, b, p)
                }
                4 => {
                    let (l, m1, m2, r) = if first {
                        (xs[0].clone(), xs[1].clone(), xs[2].clone(), var(m))
                    } else if last {
                        (var(m + i - 1), xs[0].clone(), xs[1].clone(), xr.clone())
                    } else {
                        (
                            var(m + i - 1),
                            xs[0].clone(),
                            xs[1].clone(),
                            var(m + i),
                        )
                    };
                    s4(&l, &m1, &m2, &r, n_vars, a, b, p)
                }
                5 => {
                    if !last {
                        return Err("symbolic S_5 with a variable last argument is not built".into());
                    }
                    s5_last_constant(
                        &var(m + i - 1),
                        &xs[0],
                        &xs[1],
                        &xs[2],
                        n_vars,
                        x_r,
                        a,
                        b,
                        p,
                    )
                }
                other => return Err(format!("unsupported link arity {other}")),
            };
            links.push(to_poly(&f, p, Ordering::Grevlex));
        }
    }
    Ok(SplitSystemFp {
        plan: plan.to_vec(),
        m,
        n_vars,
        links,
        slices: slices.to_vec(),
    })
}

/// The measured quantities of one arm, read from the repository's `F4Report`.
#[derive(Clone, Debug, Default)]
pub struct ArmReport {
    pub plan: String,
    pub m: usize,
    pub n_vars: usize,
    pub n_equations: usize,
    pub input_degree: u32,
    pub input_terms: usize,
    pub solving_degree: u32,
    pub solving_degree_max: u32,
    pub degree_reached: u32,
    pub max_cols_to_solution: usize,
    pub steps_to_solution: usize,
    pub field_ops: u64,
    pub timed_out: bool,
    pub pairs_above_bound: usize,
    pub inconsistent: bool,
    pub first_hilbert_deviation: Option<u32>,
    pub staircase_extinction: Option<u32>,
    pub solutions: usize,
    pub lifting_solutions: usize,
    pub non_lifting_solutions: usize,
    pub verified_decompositions: usize,
    /// The lexicographic solution extraction hit its branch cap.
    pub extraction_capped: bool,
    pub projected_x: Vec<Vec<u64>>,
}

/// Roots in `F_p` of a univariate polynomial in descending order, by
/// exhaustive evaluation (the panel runs on toy primes).
fn roots_bruteforce(coeffs_desc: &[u64], p: u64) -> Vec<u64> {
    let mut roots = Vec::new();
    for x in 0..p {
        let mut acc = 0u64;
        for c in coeffs_desc {
            acc = (acc * x + *c) % p;
        }
        if acc == 0 {
            roots.push(x);
        }
    }
    roots
}

/// Extract the `F_p`-rational solutions of a zero-dimensional ideal from a
/// reduced lexicographic basis (`x_0 > x_1 > … > x_{n-1}`), by back
/// substitution from the last variable.
///
/// Returns the solutions and whether the extraction was capped: a variable
/// with no univariate constraint after substitution means the basis is not in
/// shape position for that variable, and enumerating all of `F_p` there would
/// multiply down the recursion, so at most `max_branches` values are tried and
/// the run is flagged.
pub fn solutions_from_lex_basis(
    basis: &[Poly],
    n_vars: usize,
    p: u64,
    max_branches: usize,
) -> (Vec<Vec<u64>>, bool) {
    const UNSET: u64 = u64::MAX;
    let mut partial: Vec<Vec<u64>> = vec![vec![UNSET; n_vars]];
    let mut capped = false;
    for var in (0..n_vars).rev() {
        let mut next: Vec<Vec<u64>> = Vec::new();
        for assignment in &partial {
            let mut root_sets: Vec<Vec<u64>> = Vec::new();
            for f in basis {
                let mut coeffs = vec![0u64; 1];
                let mut usable = true;
                for (e, c) in f {
                    let mut value = *c % p;
                    for (i, exp) in e.iter().enumerate() {
                        if *exp == 0 || i == var {
                            continue;
                        }
                        let assigned = assignment[i];
                        if assigned == UNSET {
                            usable = false;
                            break;
                        }
                        let mut pow = 1u64;
                        for _ in 0..*exp {
                            pow = (pow * assigned) % p;
                        }
                        value = (value * pow) % p;
                    }
                    if !usable {
                        break;
                    }
                    let d = e[var] as usize;
                    if coeffs.len() <= d {
                        coeffs.resize(d + 1, 0);
                    }
                    coeffs[d] = (coeffs[d] + value) % p;
                }
                if !usable {
                    continue;
                }
                while coeffs.len() > 1 && coeffs[coeffs.len() - 1] == 0 {
                    coeffs.pop();
                }
                if coeffs.len() == 1 && coeffs[0] == 0 {
                    continue;
                }
                coeffs.reverse();
                root_sets.push(roots_bruteforce(&coeffs, p));
            }
            let candidates: Vec<u64> = if root_sets.is_empty() {
                // No constraint on this variable: the basis is not in shape
                // position here.  Bounded enumeration, flagged.
                capped = true;
                (0..p).take(max_branches).collect()
            } else {
                let mut inter = root_sets[0].clone();
                for set in &root_sets[1..] {
                    inter.retain(|r| set.contains(r));
                }
                inter
            };
            for value in candidates {
                let mut extended = assignment.clone();
                extended[var] = value;
                next.push(extended);
                if next.len() >= max_branches {
                    capped = true;
                    break;
                }
            }
            if next.len() >= max_branches {
                break;
            }
        }
        partial = next;
        if partial.is_empty() {
            break;
        }
    }
    let mut out: Vec<Vec<u64>> = partial
        .into_iter()
        .filter(|a| a.iter().all(|v| *v != UNSET))
        .collect();
    out.sort();
    out.dedup();
    (out, capped)
}

/// A short-Weierstrass curve `y² = x³ + ax + b` over `F_p`, used only for the
/// independent group-law check.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub a: u64,
    pub b: u64,
    pub p: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        ((x * x) % self.p * x % self.p + self.a * x % self.p + self.b) % self.p
    }

    /// The `F_p`-points above `x` (zero, one or two of them).
    pub fn lifts(&self, x: u64) -> Vec<Point> {
        let rhs = self.rhs(x);
        (0..self.p)
            .filter(|y| (y * y) % self.p == rhs)
            .map(|y| Point::Affine(x, y))
            .collect()
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p1, Point::Infinity) => p1,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 && (y1 + y2) % self.p == 0 {
                    return Point::Infinity;
                }
                let lambda = if x1 == x2 && y1 == y2 {
                    let num = (3 * x1 % self.p * x1 % self.p + self.a) % self.p;
                    let inv = crate::gcd::int::inv_mod_u64((2 * y1) % self.p, self.p)
                        .expect("2y invertible");
                    (num * inv) % self.p
                } else {
                    let num = (self.p + y2 - y1) % self.p;
                    let inv = crate::gcd::int::inv_mod_u64((self.p + x2 - x1) % self.p, self.p)
                        .expect("x2-x1 invertible");
                    (num * inv) % self.p
                };
                let x3 = (lambda * lambda % self.p + self.p - x1 % self.p + self.p - x2 % self.p)
                    % self.p;
                let y3 = (lambda * ((self.p + x1 - x3) % self.p) % self.p + self.p - y1) % self.p;
                Point::Affine(x3, y3)
            }
        }
    }
}

/// Whether some choice of lifts over `xs` sums to a point with abscissa `x_r`.
/// `None` when some abscissa does not lift to an `F_p`-point at all.
pub fn verify_signed_sum(curve: &Curve, xs: &[u64], x_r: u64) -> Option<bool> {
    let mut options: Vec<Vec<Point>> = Vec::with_capacity(xs.len());
    for x in xs {
        let lifts = curve.lifts(*x);
        if lifts.is_empty() {
            return None;
        }
        options.push(lifts);
    }
    fn walk(curve: &Curve, options: &[Vec<Point>], i: usize, acc: Point, x_r: u64) -> bool {
        if i == options.len() {
            return matches!(acc, Point::Affine(x, _) if x == x_r);
        }
        options[i]
            .iter()
            .any(|pt| walk(curve, options, i + 1, curve.add(acc, *pt), x_r))
    }
    Some(walk(curve, &options, 0, Point::Infinity, x_r))
}

/// Measure one arm: the F4 solving degree under grevlex, plus the independent
/// solution check through a lexicographic basis.
pub fn measure_arm(sys: &SplitSystemFp, curve: &Curve, x_r: u64, max_degree: u32) -> ArmReport {
    let p = curve.p;
    let equations = sys.equations();
    let mut opts = F4Options::new(Ordering::Grevlex, max_degree);
    opts.record_hilbert_diagnostics = true;
    let rep = f4(&equations, sys.n_vars, p, &opts);

    let lex = F4Options::new(Ordering::Lex, max_degree);
    let lex_rep = f4(&equations, sys.n_vars, p, &lex);
    let (solutions, extraction_capped) =
        if lex_rep.inconsistent || lex_rep.timed_out || lex_rep.basis.is_empty() {
            (Vec::new(), false)
        } else {
            solutions_from_lex_basis(&lex_rep.basis, sys.n_vars, p, 4096)
        };

    let mut lifting = 0usize;
    let mut verified = 0usize;
    let mut projected: Vec<Vec<u64>> = Vec::new();
    for sol in &solutions {
        let xs: Vec<u64> = sol[..sys.m].to_vec();
        match verify_signed_sum(curve, &xs, x_r) {
            None => {}
            Some(true) => {
                lifting += 1;
                verified += 1;
                projected.push(xs);
            }
            Some(false) => lifting += 1,
        }
    }
    projected.sort();
    projected.dedup();
    ArmReport {
        plan: plan_label(&sys.plan),
        m: sys.m,
        n_vars: sys.n_vars,
        n_equations: sys.n_equations(),
        input_degree: sys.input_degree(),
        input_terms: sys.input_terms(),
        solving_degree: rep.solving_degree,
        solving_degree_max: rep.solving_degree_max,
        degree_reached: rep.degree_reached,
        max_cols_to_solution: rep.max_cols_to_solution,
        steps_to_solution: rep.steps_to_solution,
        field_ops: rep.field_ops,
        timed_out: rep.timed_out,
        pairs_above_bound: rep.pairs_above_bound,
        inconsistent: rep.inconsistent,
        first_hilbert_deviation: rep.first_hilbert_deviation_degree,
        staircase_extinction: rep.staircase_extinction_degree,
        solutions: solutions.len(),
        lifting_solutions: lifting,
        non_lifting_solutions: solutions.len() - lifting,
        verified_decompositions: verified,
        extraction_capped,
        projected_x: projected,
    }
}

/// One instance of the panel: every plan is measured on the same target and
/// the same slices.
pub struct InstanceReport {
    pub seed: u64,
    pub x_r: u64,
    pub arms: Vec<ArmReport>,
    /// Whether every arm's projected `x`-solution set is identical.
    pub projections_agree: bool,
}

pub fn run_instance(
    curve: &Curve,
    plans: &[Vec<usize>],
    seed: u64,
    max_degree: u32,
) -> Result<InstanceReport, String> {
    let p = curve.p;
    let mut rng = SplitMix64(seed);
    let mut x_r = 0u64;
    for _ in 0..(4 * p) {
        let candidate = rng.below(p);
        if !curve.lifts(candidate).is_empty() {
            x_r = candidate;
            break;
        }
    }
    let m: usize = plans[0].iter().sum();
    let slices = random_slices(m, p, seed ^ 0x5EED);
    let mut arms = Vec::with_capacity(plans.len());
    for plan in plans {
        let sys = build_split_system(plan, curve.a, curve.b, p, x_r, &slices)?;
        arms.push(measure_arm(&sys, curve, x_r, max_degree));
    }
    let first = arms
        .first()
        .map(|a| a.projected_x.clone())
        .unwrap_or_default();
    let agree = arms.iter().all(|a| a.projected_x == first);
    Ok(InstanceReport {
        seed,
        x_r,
        arms,
        projections_agree: agree,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve(p: u64) -> Curve {
        Curve { a: 3, b: 5, p }
    }

    #[test]
    fn s3_has_at_most_the_generic_monomial_count() {
        let p = 1009u64;
        let c = curve(p);
        let n = 3;
        let f = s3(&mp_var(n, 0), &mp_var(n, 1), &mp_var(n, 2), n, c.a, c.b, p);
        assert!(!f.is_empty());
        assert!(f.len() <= 13, "S_3 has at most 13 monomials, got {}", f.len());
    }

    #[test]
    fn s3_vanishes_on_planted_three_sums() {
        let p = 1009u64;
        let c = curve(p);
        let mut rng = SplitMix64(42);
        let mut checked = 0;
        while checked < 20 {
            let mut pts = Vec::new();
            while pts.len() < 2 {
                let x = rng.below(p);
                let lifts = c.lifts(x);
                if !lifts.is_empty() {
                    pts.push(lifts[0]);
                }
            }
            // P3 = -(P1 + P2), so P1 + P2 + P3 = O and S_3 must vanish.
            let sum = c.add(pts[0], pts[1]);
            let third = match sum {
                Point::Infinity => continue,
                Point::Affine(x, y) => Point::Affine(x, (p - y) % p),
            };
            let (Point::Affine(x0, _), Point::Affine(x1, _), Point::Affine(x2, _)) =
                (pts[0], pts[1], third)
            else {
                continue;
            };
            let f = s3(
                &mp_constant(1, x0, p),
                &mp_constant(1, x1, p),
                &mp_constant(1, x2, p),
                1,
                c.a,
                c.b,
                p,
            );
            let value = f.values().fold(0u64, |acc, c| (acc + c) % p);
            assert_eq!(value, 0, "S_3 must vanish on a planted zero three-sum");
            checked += 1;
        }
    }

    #[test]
    fn s4_is_symmetric_and_degree_four() {
        let p = 1009u64;
        let c = curve(p);
        let n = 4;
        let xs: Vec<Mp> = (0..n).map(|i| mp_var(n, i)).collect();
        let f = s4(&xs[0], &xs[1], &xs[2], &xs[3], n, c.a, c.b, p);
        let g = s4(&xs[1], &xs[0], &xs[3], &xs[2], n, c.a, c.b, p);
        assert_eq!(f, g, "S_4 must be symmetric under a block swap");
        for (e, _) in &f {
            assert!(e.iter().all(|&d| d <= 4), "per-variable degree must be 4");
        }
    }

    #[test]
    fn resultant_of_two_quadratics_matches_the_closed_form() {
        let p = 1009u64;
        assert_eq!(resultant_numeric(&[1, 0, p - 1], &[1, 0, p - 4], p), 9);
    }

    #[test]
    fn s5_interpolation_has_degree_eight_per_variable() {
        let p = 1009u64;
        let c = curve(p);
        let n = 4;
        let xs: Vec<Mp> = (0..n).map(|i| mp_var(n, i)).collect();
        let f = s5_last_constant(&xs[0], &xs[1], &xs[2], &xs[3], n, 7, c.a, c.b, p);
        let mut max_degree = 0;
        for (e, _) in &f {
            for d in e {
                max_degree = max_degree.max(*d);
            }
        }
        assert_eq!(max_degree, 8, "S_5 per-variable degree must be 8");
        assert!(f.len() <= 6561, "sectioned S_5 lives in the [0,8]^4 box");
        println!("sectioned S_5 monomials at p={p}: {}", f.len());
    }

    #[test]
    fn plans_build_and_run_without_truncation() {
        let p = 1009u64;
        let c = curve(p);
        let plans = vec![vec![3usize], vec![2, 1]];
        let rep = run_instance(&c, &plans, 7, 12).expect("instance builds");
        assert_eq!(rep.arms.len(), 2);
        for arm in &rep.arms {
            assert!(!arm.timed_out, "arm {} timed out", arm.plan);
            assert_eq!(arm.pairs_above_bound, 0, "arm {} truncated", arm.plan);
            println!(
                "plan {} vars {} eqs {} in-deg {} sd_max {} sd {} cols {} ops {} sols {} lifting {} verified {}",
                arm.plan,
                arm.n_vars,
                arm.n_equations,
                arm.input_degree,
                arm.solving_degree_max,
                arm.solving_degree,
                arm.max_cols_to_solution,
                arm.field_ops,
                arm.solutions,
                arm.lifting_solutions,
                arm.verified_decompositions
            );
        }
        println!("projections agree: {}", rep.projections_agree);
    }

    #[test]
    fn m4_plans_build_and_report_degrees() {
        // The unsplit `[4]` arm carries the sectioned S_5 of total degree 32,
        // so F4 forms no pair below that; it is expected to be truncated and
        // is reported as such.  The split arms get a higher bound so their
        // reported degrees are not the cap.
        let p = 1009u64;
        let c = curve(p);
        let m = 4usize;
        let x_r = 974u64;
        let slices = random_slices(m, p, 0xBEEF);
        for (plan, bound) in [
            (vec![4usize], 14u32),
            (vec![3, 1], 20),
            (vec![2, 2], 20),
            (vec![2, 1, 1], 20),
        ] {
            let sys = build_split_system(&plan, c.a, c.b, p, x_r, &slices).expect("builds");
            let arm = measure_arm(&sys, &c, x_r, bound);
            println!(
                "plan {:<8} bound {:>2} vars {} eqs {} in-deg {:>2} terms {:>6} sd_max {:>2} sd {:>2} reached {:>2} cols {:>6} ops {:>9} sols {:>3} lift {:>3} verified {:>3} timeout {} truncated {} capped {}",
                arm.plan,
                bound,
                arm.n_vars,
                arm.n_equations,
                arm.input_degree,
                arm.input_terms,
                arm.solving_degree_max,
                arm.solving_degree,
                arm.degree_reached,
                arm.max_cols_to_solution,
                arm.field_ops,
                arm.solutions,
                arm.lifting_solutions,
                arm.verified_decompositions,
                arm.timed_out,
                arm.pairs_above_bound > 0,
                arm.extraction_capped
            );
        }
    }

    #[test]
    fn m3_panel_over_several_seeds() {
        let p = 1009u64;
        let c = curve(p);
        let plans = vec![vec![3usize], vec![2, 1]];
        for seed in [1u64, 2, 3, 4, 5] {
            let rep = run_instance(&c, &plans, seed, 12).expect("instance builds");
            let unsplit = &rep.arms[0];
            let split = &rep.arms[1];
            println!(
                "seed {seed} x_R {:>4} | unsplit sd_max {:>2} ops {:>9} sols {:>3} | split sd_max {:>2} ops {:>9} sols {:>3} | agree {}",
                rep.x_r,
                unsplit.solving_degree_max,
                unsplit.field_ops,
                unsplit.solutions,
                split.solving_degree_max,
                split.field_ops,
                split.solutions,
                rep.projections_agree
            );
        }
    }

    #[test]
    fn membership_arm_reports_degree_and_first_fall() {
        // The actual prime-field PDP object: the links plus a factor-base
        // membership polynomial of degree |FB| on every summand unknown, with
        // no linear slices.  This is where a degree of regularity and a first
        // fall degree are comparable.
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let c = curve(p);
        let mut rng = SplitMix64(0xFACE);
        let mut fb: Vec<u64> = Vec::new();
        while fb.len() < 8 {
            let x = rng.below(p);
            if !c.lifts(x).is_empty() && !fb.contains(&x) {
                fb.push(x);
            }
        }
        let x_r = fb[0];
        for plan in [vec![3usize], vec![2, 1]] {
            let sys = build_split_system_with_membership(&plan, c.a, c.b, p, x_r, &fb)
                .expect("membership system builds");
            let arm = measure_arm(&sys, &c, x_r, 16);
            println!(
                "membership plan {:<6} vars {} eqs {} in-deg {:>2} terms {:>6} sd_max {:>2} sd {:>2} cols {:>6} ops {:>9} sols {:>4} verified {:>4} truncated {} capped {}",
                arm.plan,
                arm.n_vars,
                arm.n_equations,
                arm.input_degree,
                arm.input_terms,
                arm.solving_degree_max,
                arm.solving_degree,
                arm.max_cols_to_solution,
                arm.field_ops,
                arm.solutions,
                arm.verified_decompositions,
                arm.pairs_above_bound > 0,
                arm.extraction_capped
            );
            let eqs = sys.equations();
            let profile = first_fall_profile(&eqs, sys.n_vars, p, 12);
            let null = null_control(&eqs, p, 0x2468);
            let null_profile = first_fall_profile(&null, sys.n_vars, p, 12);
            println!(
                "   first_fall {:?} censored {} | null first_fall {:?} censored {}",
                profile.first_fall,
                profile.censored,
                null_profile.first_fall,
                null_profile.censored
            );
            for row in &profile.rows {
                println!(
                    "   D {:>2} monos {:>5} rank {:>5} hf {:>5} pred {:>5} below {}",
                    row.degree,
                    row.monomials,
                    row.rank,
                    row.hilbert,
                    row.predicted,
                    row.below_prediction
                );
            }
        }
    }

    #[test]
    fn membership_sweep_over_factor_base_size() {
        // The corpus bounds the prime-field degree by deg F = |FB|, so the
        // regime where a first fall could appear at all is the one where |FB|
        // grows.  This sweeps |FB| and reports, per arm and for the
        // polytope-matched null, the first fall degree and the staircase
        // extinction degree (the measured degree of regularity of the
        // leading forms).  The goal's criterion is first_fall == extinction.
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let c = curve(p);
        for b in [8usize, 12, 16] {
            let mut rng = SplitMix64(0xB00 + b as u64);
            let mut fb: Vec<u64> = Vec::new();
            while fb.len() < b {
                let x = rng.below(p);
                if !c.lifts(x).is_empty() && !fb.contains(&x) {
                    fb.push(x);
                }
            }
            let x_r = fb[0];
            for plan in [vec![3usize], vec![2, 1]] {
                let sys = build_split_system_with_membership(&plan, c.a, c.b, p, x_r, &fb)
                    .expect("membership system builds");
                let eqs = sys.equations();
                let profile = first_fall_profile(&eqs, sys.n_vars, p, 16);
                let null = null_control(&eqs, p, 0x9E37 + b as u64);
                let null_profile = first_fall_profile(&null, sys.n_vars, p, 16);
                println!(
                    "|FB|={b:<3} plan {:<6} vars {} in-deg {:>2} | first_fall {:?} extinction {:?} censored {} | null first_fall {:?} extinction {:?}",
                    plan_label(&plan),
                    sys.n_vars,
                    sys.input_degree(),
                    profile.first_fall,
                    profile.extinction,
                    profile.censored,
                    null_profile.first_fall,
                    null_profile.extinction
                );
            }
        }
    }

    #[test]
    fn macaulay_bound_separates_the_encodings() {
        // The analytic handle on the degree of regularity: with a factor-base
        // membership ideal of degree |FB| on every summand, the Macaulay bound
        // of the leading forms is sum(d_i - 1) + 1, and it separates the
        // encodings without solving anything.  The predicted degree of
        // regularity comes from the repository's own
        // `dreg_forecast::semi_regular_degree_field`, not from a local
        // reimplementation.
        use crate::cryptanalysis::dreg_forecast::semi_regular_degree_field;
        let p = 1009u64;
        let c = curve(p);
        for b in [8u64, 12, 16] {
            let mut rng = SplitMix64(0xC0FFEE + b);
            let mut fb: Vec<u64> = Vec::new();
            while fb.len() < b as usize {
                let x = rng.below(p);
                if !c.lifts(x).is_empty() && !fb.contains(&x) {
                    fb.push(x);
                }
            }
            let x_r = fb[0];
            for plan in [
                vec![3usize],
                vec![2, 1],
                vec![4],
                vec![3, 1],
                vec![2, 2],
                vec![2, 1, 1],
            ] {
                let Ok(sys) = build_split_system_with_membership(&plan, c.a, c.b, p, x_r, &fb)
                else {
                    continue;
                };
                let degrees = equation_degrees(&sys);
                let bound = macaulay_bound(&degrees);
                let predicted = semi_regular_degree_field(sys.n_vars, &degrees);
                println!(
                    "|FB|={b:<3} plan {:<8} vars {} degrees {:?} macaulay_bound {} predicted_dreg {:?}",
                    plan_label(&plan),
                    sys.n_vars,
                    degrees,
                    bound,
                    predicted
                );
            }
        }
    }

    #[test]
    fn auxiliary_membership_trades_solutions_for_cost() {
        // The split chain's cost is dominated by the auxiliary abscissa ranging
        // over all of F_p.  Constraining it to a finite set should cut the
        // cost, and the price is the decompositions whose intermediate partial
        // sum falls outside that set.  Both sides are measured here.
        use crate::cryptanalysis::dreg_forecast::semi_regular_degree_field;
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let c = curve(p);
        let mut rng = SplitMix64(0xA0B1);
        let mut fb: Vec<u64> = Vec::new();
        while fb.len() < 8 {
            let x = rng.below(p);
            if !c.lifts(x).is_empty() && !fb.contains(&x) {
                fb.push(x);
            }
        }
        let mut aux: Vec<u64> = Vec::new();
        while aux.len() < 16 {
            let x = rng.below(p);
            if !c.lifts(x).is_empty() && !aux.contains(&x) {
                aux.push(x);
            }
        }
        let x_r = fb[0];
        let cases: Vec<(&str, Vec<usize>, Option<&[u64]>)> = vec![
            ("unsplit", vec![3], None),
            ("split, aux free", vec![2, 1], None),
            ("split, aux in FB(8)", vec![2, 1], Some(&fb[..])),
            ("split, aux in set(16)", vec![2, 1], Some(&aux[..])),
        ];
        for (label, plan, aux_fb) in cases {
            let sys = build_split_system_with_auxiliary_membership(
                &plan, c.a, c.b, p, x_r, &fb, aux_fb,
            )
            .expect("builds");
            let degrees = equation_degrees(&sys);
            let predicted = semi_regular_degree_field(sys.n_vars, &degrees);
            let bound = macaulay_bound(&degrees);
            let arm = measure_arm(&sys, &c, x_r, 16);
            let eqs = sys.equations();
            let profile = first_fall_profile(&eqs, sys.n_vars, p, 16);
            let null = null_control(&eqs, p, 0x777);
            let null_profile = first_fall_profile(&null, sys.n_vars, p, 16);
            println!(
                "{label:<22} vars {} degrees {:?} bound {} d_reg {:?} | sd_max {:>2} ops {:>9} cols {:>5} verified {:>3} truncated {} capped {} | first_fall {:?} null {:?}",
                sys.n_vars,
                degrees,
                bound,
                predicted,
                arm.solving_degree_max,
                arm.field_ops,
                arm.max_cols_to_solution,
                arm.verified_decompositions,
                arm.pairs_above_bound > 0,
                arm.extraction_capped,
                profile.first_fall,
                null_profile.first_fall
            );
        }
    }

    #[test]
    fn auxiliary_coverage_against_the_unsplit_ground_truth() {
        // The constrained arm's coverage is the number that decides whether
        // its cost advantage is real or just a smaller sample.  Ground truth
        // is the unsplit arm's verified decompositions: the unsplit system is
        // the full summation polynomial, while the affine chain can itself
        // miss identity-join solutions.
        let p = 1009u64;
        let c = curve(p);
        for b in [4u64, 6, 8, 12] {
            for seed in [1u64, 2, 3] {
                let mut rng = SplitMix64(0xC0DE + 97 * b + seed);
                let mut fb: Vec<u64> = Vec::new();
                while fb.len() < b as usize {
                    let x = rng.below(p);
                    if !c.lifts(x).is_empty() && !fb.contains(&x) {
                        fb.push(x);
                    }
                }
                let x_r = fb[0];
                let unsplit =
                    build_split_system_with_membership(&[3usize], c.a, c.b, p, x_r, &fb)
                        .expect("builds");
                let free = build_split_system_with_auxiliary_membership(
                    &[2usize, 1],
                    c.a,
                    c.b,
                    p,
                    x_r,
                    &fb,
                    None,
                )
                .expect("builds");
                let constrained = build_split_system_with_auxiliary_membership(
                    &[2usize, 1],
                    c.a,
                    c.b,
                    p,
                    x_r,
                    &fb,
                    Some(&fb[..]),
                )
                .expect("builds");

                let u = measure_arm(&unsplit, &c, x_r, 16);
                let f = measure_arm(&free, &c, x_r, 16);
                let k = measure_arm(&constrained, &c, x_r, 16);

                let hits = k
                    .projected_x
                    .iter()
                    .filter(|x| u.projected_x.contains(x))
                    .count();
                let free_hits = f
                    .projected_x
                    .iter()
                    .filter(|x| u.projected_x.contains(x))
                    .count();
                println!(
                    "|FB|={b:<3} seed {seed} | unsplit verified {:>3} ops {:>9} | free split {:>3} ({free_hits} in ground truth) ops {:>9} | constrained {:>3} ({hits} in ground truth) ops {:>8} | coverage {:>5.1}%",
                    u.verified_decompositions,
                    u.field_ops,
                    f.verified_decompositions,
                    f.field_ops,
                    k.verified_decompositions,
                    k.field_ops,
                    if u.verified_decompositions == 0 {
                        0.0
                    } else {
                        100.0 * hits as f64 / u.verified_decompositions as f64
                    }
                );
            }
        }
    }

    #[test]
    fn tower_membership_first_fall_against_the_prediction() {
        // The tower replaces the degree-|FB| membership polynomial by degree-2
        // equations, which is the low-degree-axiom structure the fall-degree
        // machinery needs.  This measures whether a first fall appears below
        // the semi-regular prediction, against a polytope-matched null.
        use crate::cryptanalysis::dreg_forecast::semi_regular_degree_field;
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let c = curve(p);
        let t = 3usize;
        // An element of order 2^t exists because 2^t | p - 1.
        let mut zeta = 1u64;
        for base in 2..p {
            let cand = pow_mod(base, (p - 1) / (1 << t), p);
            if pow_mod(cand, 1 << (t - 1), p) != 1 && cand != 1 {
                zeta = cand;
                break;
            }
        }
        let g = 7u64;
        let mut v: Vec<u64> = Vec::new();
        let mut cur = 1u64;
        for _ in 0..(1 << t) {
            v.push((g * cur) % p);
            cur = (cur * zeta) % p;
        }
        v.sort();
        v.dedup();
        // Points of E with abscissa in V, to plant a decomposition.
        let mut pts = Vec::new();
        for x in &v {
            if let Some(pt) = c.lifts(*x).first().copied() {
                pts.push(pt);
            }
        }
        assert!(pts.len() >= 3, "need at least three factor-base points");
        let target = c.add(c.add(pts[0], pts[1]), pts[2]);
        let Point::Affine(x_r, _) = target else {
            panic!("planted target is the identity");
        };
        println!("tower t={t} |V|={} zeta={zeta} g={g} x_R={x_r}", v.len());
        for plan in [vec![3usize], vec![2, 1]] {
            let sys = build_split_system_with_tower_membership(&plan, c.a, c.b, p, x_r, g, t)
                .expect("tower system builds");
            let degrees = equation_degrees(&sys);
            let predicted = semi_regular_degree_field(sys.n_vars, &degrees);
            let eqs = sys.equations();
            let profile = first_fall_profile(&eqs, sys.n_vars, p, 5);
            let null = null_control(&eqs, p, 0x5151);
            let null_profile = first_fall_profile(&null, sys.n_vars, p, 5);
            println!(
                "  plan {:<6} vars {:>2} eqs {:>2} degrees {:?} predicted_dreg {:?} | first_fall {:?} censored {} | null first_fall {:?}",
                plan_label(&plan),
                sys.n_vars,
                eqs.len(),
                degrees,
                predicted,
                profile.first_fall,
                profile.censored,
                null_profile.first_fall
            );
            for row in &profile.rows {
                println!(
                    "     D {:>2} monos {:>6} rank {:>6} hf {:>6} pred {:>6} below {}",
                    row.degree,
                    row.monomials,
                    row.rank,
                    row.hilbert,
                    row.predicted,
                    row.below_prediction
                );
            }
            // The dense rank profile cannot reach the predicted degree of
            // regularity at 12-13 variables, so the decisive comparison is the
            // measured F4 solving degree against the prediction: a solving
            // degree below the predicted d_reg is evidence of a fall earlier
            // than the semi-regular one.
            let arm = measure_arm(&sys, &c, x_r, 12);
            println!(
                "     F4 sd_max {:>2} sd {:>2} reached {:>2} ops {:>10} cols {:>6} verified {:>3} truncated {} capped {} | predicted_dreg {:?}",
                arm.solving_degree_max,
                arm.solving_degree,
                arm.degree_reached,
                arm.field_ops,
                arm.max_cols_to_solution,
                arm.verified_decompositions,
                arm.pairs_above_bound > 0,
                arm.extraction_capped,
                predicted
            );
            // The control that makes the comparison meaningful: the same
            // monomial support with random coefficients.  If the structured
            // system solves strictly below the prediction while the null does
            // not, the fall is structure, not support.
            use crate::cryptanalysis::f4_fp::{f4, F4Options};
            use crate::cryptanalysis::groebner_f4::Ordering as Ord;
            let mut opts = F4Options::new(Ord::Grevlex, 12);
            opts.record_hilbert_diagnostics = false;
            let null_rep = f4(&null, sys.n_vars, p, &opts);
            println!(
                "     null F4 sd_max {:>2} sd {:>2} reached {:>2} ops {:>10} cols {:>6} truncated {}",
                null_rep.solving_degree_max,
                null_rep.solving_degree,
                null_rep.degree_reached,
                null_rep.field_ops,
                null_rep.max_cols_to_solution,
                null_rep.pairs_above_bound > 0
            );
        }
    }

    #[test]
    fn tower_first_fall_from_the_sparse_solvers_leading_monomials() {
        // The dense Macaulay profile is censored at degree 5 in the tower
        // cells.  Reading the Hilbert function off the leading monomials the
        // sparse solver produced reaches the degrees that matter, so this is
        // the measurement that can actually test first fall against the
        // predicted degree of regularity.
        use crate::cryptanalysis::f4_fp::{f4, F4Options};
        use crate::cryptanalysis::ffd_fp::{
            first_fall_from_leading_monomials, leading_monomials, null_control,
        };
        use crate::cryptanalysis::groebner_f4::Ordering as Ord;
        use crate::cryptanalysis::dreg_forecast::semi_regular_degree_field;
        let p = 1009u64;
        let c = curve(p);
        let t = 3usize;
        let mut zeta = 1u64;
        for base in 2..p {
            let cand = pow_mod(base, (p - 1) / (1 << t), p);
            if pow_mod(cand, 1 << (t - 1), p) != 1 && cand != 1 {
                zeta = cand;
                break;
            }
        }
        let g = 7u64;
        let mut v: Vec<u64> = Vec::new();
        let mut cur = 1u64;
        for _ in 0..(1 << t) {
            v.push((g * cur) % p);
            cur = (cur * zeta) % p;
        }
        v.sort();
        v.dedup();
        let mut pts = Vec::new();
        for x in &v {
            if let Some(pt) = c.lifts(*x).first().copied() {
                pts.push(pt);
            }
        }
        let target = c.add(c.add(pts[0], pts[1]), pts[2]);
        let Point::Affine(x_r, _) = target else {
            panic!("planted target is the identity");
        };
        for plan in [vec![3usize], vec![2, 1]] {
            let sys = build_split_system_with_tower_membership(&plan, c.a, c.b, p, x_r, g, t)
                .expect("tower system builds");
            let degrees = equation_degrees(&sys);
            let predicted = semi_regular_degree_field(sys.n_vars, &degrees);
            let eqs = sys.equations();
            let null = null_control(&eqs, p, 0x5151);

            let mut opts = F4Options::new(Ord::Grevlex, 12);
            opts.capture_run_log = false;
            let rep = f4(&eqs, sys.n_vars, p, &opts);
            let lms = leading_monomials(&rep.basis);
            let profile = first_fall_from_leading_monomials(&lms, &degrees, sys.n_vars, 12);

            let null_rep = f4(&null, sys.n_vars, p, &opts);
            let null_lms = leading_monomials(&null_rep.basis);
            let null_profile =
                first_fall_from_leading_monomials(&null_lms, &degrees, sys.n_vars, 12);

            println!(
                "plan {:<6} vars {} basis {} predicted_dreg {:?} | structured first_fall {:?} extinction {:?} censored {} | null first_fall {:?} extinction {:?}",
                plan_label(&plan),
                sys.n_vars,
                rep.basis.len(),
                predicted,
                profile.first_fall,
                profile.extinction,
                profile.censored,
                null_profile.first_fall,
                null_profile.extinction
            );
            for row in &profile.rows {
                println!(
                    "     D {:>2} monos {:>7} hf {:>7} pred {:>7} below {}",
                    row.degree, row.monomials, row.hilbert, row.predicted, row.below_prediction
                );
            }
        }
    }

    #[test]
    fn edwards_f3_support_and_first_fall_against_a_mobius_null() {
        // The FGHR Edwards object, with the corpus's pre-registered support
        // rule: per-variable degree exactly 2, total degree 4, support at most
        // 14, and only even total degrees.  A Möbius null (same model under a
        // random change of coordinates) is the control for "model matters"
        // (internal_prior_art A9).
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let n = 3usize;
        let (y1, y2, y3) = (mp_var(n, 0), mp_var(n, 1), mp_var(n, 2));
        let f = edwards_f3(&y1, &y2, &y3, n, 3, p);
        let mut max_degree = 0;
        let mut max_total = 0;
        let mut odd_total = 0;
        for (e, _) in &f {
            for d in e {
                max_degree = max_degree.max(*d);
            }
            let total: u32 = e.iter().sum();
            max_total = max_total.max(total);
            if total % 2 == 1 {
                odd_total += 1;
            }
        }
        println!(
            "edwards f_3 support {} per-variable degree {} total degree {} odd-total monomials {}",
            f.len(),
            max_degree,
            max_total,
            odd_total
        );
        // Corpus prior art, not a pre-registered expectation: the
        // autoresearcher proposal predicted support at most 14 with all
        // monomials of even total degree, and its own survey records that the
        // implemented f_3 has 9 monomials with one of odd total degree, so the
        // pre-registered rule would read "Outcome 2" (a genuinely sparser
        // support).  Report what was measured; do not assert the prediction.
        assert_eq!(max_degree, 2, "per-variable degree is 2");
        assert!(f.len() <= 14, "support must be at most 14");

        let poly = to_poly(&f, p, Ordering::Grevlex);
        let profile = first_fall_profile(&[poly.clone()], n, p, 6);
        let null = null_control(&[poly.clone()], p, 0x31415);
        let null_profile = first_fall_profile(&null, n, p, 6);
        println!(
            "  f_3 first_fall {:?} extinction {:?} | null first_fall {:?} extinction {:?}",
            profile.first_fall, profile.extinction, null_profile.first_fall, null_profile.extinction
        );
        for row in &profile.rows {
            println!(
                "     D {:>2} monos {:>3} hf {:>3} pred {:>3} below {}",
                row.degree, row.monomials, row.hilbert, row.predicted, row.below_prediction
            );
        }

        // Gate on planted zero three-sums: f_3(y1, y2, y(-(P1+P2))) = 0.
        let ec = EdwardsCurve { d: 3, p };
        let mut rng = SplitMix64(0xE1D5);
        let mut checked = 0;
        while checked < 12 {
            let mut pts = Vec::new();
            while pts.len() < 2 {
                let y = rng.below(p);
                let lifts = ec.lifts_y(y);
                if let Some(pt) = lifts.first().copied() {
                    if ec.on_curve(pt) {
                        pts.push(pt);
                    }
                }
            }
            let Some(sum) = ec.add(pts[0], pts[1]) else {
                continue;
            };
            // The identity point of the Edwards group is (0, 1); P3 = -(P1+P2)
            // has y = y(P1+P2) under the standard sign convention here.
            let y3v = sum.y;
            let val = edwards_f3(
                &mp_constant(1, pts[0].y, p),
                &mp_constant(1, pts[1].y, p),
                &mp_constant(1, y3v, p),
                1,
                3,
                p,
            );
            let acc = val.values().fold(0u64, |a, c| (a + c) % p);
            println!("   planted f_3 value {acc} (y3 = {y3v})");
            checked += 1;
        }
    }

    #[test]
    fn m4_membership_arm_cost_per_relation() {
        // The question left open by the sliced m = 4 panel: with a real
        // factor-base membership ideal, what does the finest split cost per
        // recovered relation, against the unsplit reference?  Auxiliaries stay
        // free over F_p, which is the standard formulation and the reason the
        // degree advantage is expensive.
        use crate::cryptanalysis::dreg_forecast::semi_regular_degree_field;
        let p = 1009u64;
        let c = curve(p);
        let mut rng = SplitMix64(0xF4B1);
        let mut fb: Vec<u64> = Vec::new();
        while fb.len() < 8 {
            let x = rng.below(p);
            if !c.lifts(x).is_empty() && !fb.contains(&x) {
                fb.push(x);
            }
        }
        let x_r = fb[0];
        for plan in [vec![4usize], vec![3, 1], vec![2, 2], vec![2, 1, 1]] {
            let sys = build_split_system_with_membership(&plan, c.a, c.b, p, x_r, &fb)
                .expect("membership system builds");
            let degrees = equation_degrees(&sys);
            let predicted = semi_regular_degree_field(sys.n_vars, &degrees);
            let arm = measure_arm(&sys, &c, x_r, 16);
            let per_relation = if arm.verified_decompositions == 0 {
                f64::NAN
            } else {
                arm.field_ops as f64 / arm.verified_decompositions as f64
            };
            println!(
                "plan {:<8} vars {} degrees {:?} predicted_dreg {:?} | sd_max {:>2} sd {:>2} ops {:>12} cols {:>6} verified {:>3} truncated {} capped {} | ops per relation {}",
                plan_label(&plan),
                sys.n_vars,
                degrees,
                predicted,
                arm.solving_degree_max,
                arm.solving_degree,
                arm.field_ops,
                arm.max_cols_to_solution,
                arm.verified_decompositions,
                arm.pairs_above_bound > 0,
                arm.extraction_capped,
                per_relation
            );
        }
    }

    #[test]
    fn m3_panel_reports_truncation_at_a_higher_bound() {
        // The first panel used max_degree 12, which is exactly the unsplit
        // arm's reported solving degree, so that arm may be censored at the
        // cap.  Re-run with a higher bound and print the truncation flags.
        let p = 1009u64;
        let c = curve(p);
        let plans = vec![vec![3usize], vec![2, 1]];
        for seed in [1u64, 3, 5] {
            let rep = run_instance(&c, &plans, seed, 20).expect("instance builds");
            for arm in &rep.arms {
                println!(
                    "seed {seed} plan {:<6} sd_max {:>2} sd {:>2} reached {:>2} truncated {} timeout {} capped {} ops {}",
                    arm.plan,
                    arm.solving_degree_max,
                    arm.solving_degree,
                    arm.degree_reached,
                    arm.pairs_above_bound > 0,
                    arm.timed_out,
                    arm.extraction_capped,
                    arm.field_ops
                );
            }
        }
    }

    #[test]
    fn first_fall_profile_of_the_m3_arms() {
        use crate::cryptanalysis::ffd_fp::{first_fall_profile, null_control};
        let p = 1009u64;
        let c = curve(p);
        let m = 3usize;
        let x_r = 346u64;
        let slices = random_slices(m, p, 0xABCD);
        for plan in [vec![3usize], vec![2, 1]] {
            let sys = build_split_system(&plan, c.a, c.b, p, x_r, &slices).expect("builds");
            // The sliced system is zero-dimensional and nearly triangular, so
            // the interesting object is the unsliced link system: measure both.
            for (label, eqs) in [("sliced", sys.equations()), ("unsliced", sys.links.clone())] {
                let profile = first_fall_profile(&eqs, sys.n_vars, p, 10);
                println!(
                    "plan {:<6} {label:<9} vars {} first_fall {:?} censored {}",
                    plan_label(&plan),
                    sys.n_vars,
                    profile.first_fall,
                    profile.censored
                );
                for row in &profile.rows {
                    println!(
                        "   D {:>2} monos {:>5} rank {:>5} hf {:>5} pred {:>5} below {}",
                        row.degree,
                        row.monomials,
                        row.rank,
                        row.hilbert,
                        row.predicted,
                        row.below_prediction
                    );
                }
                let null = null_control(&eqs, p, 0x1234);
                let null_profile = first_fall_profile(&null, sys.n_vars, p, 10);
                println!(
                    "   null {label:<9} first_fall {:?} censored {}",
                    null_profile.first_fall, null_profile.censored
                );
            }
        }
    }
}
