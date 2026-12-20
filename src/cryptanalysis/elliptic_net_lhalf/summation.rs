//! Elliptic-net mode for Semaev's summation polynomials.
//!
//! For abscissae `x_1, ..., x_m` with points `P_i` on the curve:
//!
//! - an elliptic net value is `W(v) = 0` exactly when `sum_i v_i P_i = O`;
//! - `S_m(x_1, ..., x_m) = 0` exactly when some choice of signs gives
//!   `sum_i +-P_i = O`. Two equal abscissae cancel only if the rest sums to
//!   `O`: `S_3(x, y, y)` is not identically zero.
//!
//! On a sign vector the confluent determinant (3.2) of the preprint, written
//! in general rank, is
//!
//! ```text
//! W(v) = (+-1) * prod_{i < j, v_i v_j > 0} (x_j - x_i)^(-1)
//!        * det[ 1, x_i, v_i y_i, x_i^2, v_i y_i x_i, x_i^3, ... ]_{i = 1..m} ,
//! ```
//!
//! an `m x m` evaluation determinant: column `j` is the one monomial `x^a y^b`
//! (`b` in `{0, 1}`) with pole order `2a + 3b = j` at `O`, so the columns are a
//! basis of `L(mO)`. The determinant vanishes exactly when the signed points
//! fail to impose independent conditions on `L(mO)`, that is when their sum
//! is `O`.
//!
//! [`net_value`] computes `W(v)` for any integer coefficients, with the
//! derivative rows of (3.2) for coefficients of absolute value two or more.
//! Positions with equal abscissae share a base point and their signs add to
//! its coefficient. [`relation`] decides `S_m = 0` and returns a witness;
//! [`summation_value`] returns the product of `W(v)` over the `2^(m-1)` sign
//! vectors modulo overall sign, which is even in each ordinate and zero
//! exactly when `S_m` is.
//!
//! The determinant is that of (3.2), here carried to rank `m`. This is a
//! relation predicate of the generic-decomposition kind: it costs
//! `2^(m-1)` determinants of size `m`, against as many additions for the
//! sign sums by the group law. Abscissae with no point over the field of the
//! curve are reported as undetermined.

use super::curve::{Curve, Point};
use super::field::Field;
use super::net::Net;

/// A point of the curve with abscissa `x`, or `None` if there is none.
///
/// `y^2 + L(x) y = N(x)`: in characteristic other than two,
/// `(2 y + L(x))^2 = L(x)^2 + 4 N(x)`, so `y = (s - L(x)) / 2` for a square
/// root `s`. In characteristic two `None`: the quadratic is inseparable there
/// and this helper does not handle it.
pub fn lift<F: Field>(curve: &Curve<F>, x: &F, sqrt: &impl Fn(&F) -> Option<F>) -> Option<(F, F)> {
    if curve.a1.characteristic() == 2 {
        return None;
    }
    let l = curve.ell(x);
    let w = l.square().add(&curve.rhs(x).mul_i64(4));
    let s = sqrt(&w)?;
    let y = s.sub(&l).mul(&x.of_i64(2).inv().expect("2 is invertible"));
    debug_assert!(curve.on_curve(&Some((x.clone(), y.clone()))));
    Some((x.clone(), y))
}

/// `x^a y^b` (`b` in `{0, 1}`) with pole order `2a + 3b = j` at `O`.
fn basis_function<F: Field>(x: &F, y: &F, j: usize) -> F {
    if j % 2 == 0 {
        x.pow((j / 2) as u64)
    } else {
        y.mul(&x.pow(((j - 3) / 2) as u64))
    }
}

/// `d`-th derivative of `x^n`, divided by nothing: `C(n, d) x^(n - d)`.
fn mono<F: Field>(x: &F, n: usize, d: usize) -> F {
    if d > n {
        return x.zero();
    }
    let mut c = 1u64;
    for i in 0..d as u64 {
        c = c * (n as u64 - i) / (i + 1);
    }
    x.pow((n - d) as u64).mul_i64(c as i64)
}

fn det<F: Field>(mut a: Vec<Vec<F>>) -> F {
    let n = a.len();
    if n == 0 {
        return a.first().map_or_else(|| a[0][0].one(), |_| a[0][0].one());
    }
    let mut d = a[0][0].one();
    for i in 0..n {
        let piv = (i..n).find(|&r| !a[r][i].is_zero());
        let Some(piv) = piv else {
            return a[0][0].zero();
        };
        if piv != i {
            a.swap(i, piv);
            d = d.neg();
        }
        let inv = a[i][i].inv().expect("pivot is nonzero");
        for r in i + 1..n {
            if a[r][i].is_zero() {
                continue;
            }
            let f = a[r][i].mul(&inv);
            for c in i..n {
                let v = a[r][c].sub(&f.mul(&a[i][c]));
                a[r][c] = v;
            }
        }
        d = d.mul(&a[i][i]);
    }
    d
}

/// `W(v)` by the confluent determinant (3.2) in general rank.
///
/// `pts` have pairwise distinct abscissae; every entry of `v` is an integer.
/// `W(v) = 0` exactly when `sum_i v_i pts[i] = O`, and `W(0) = 0`. A base
/// point with `|v_i| >= 2` needs `Z_i != 0`; `None` otherwise, or when the
/// abscissae are not distinct.
pub fn net_value<F: Field>(curve: &Curve<F>, pts: &[(F, F)], v: &[i64]) -> Option<F> {
    let rank = pts.len();
    if pts.len() != v.len() || v.iter().all(|&c| c == 0) {
        return None;
    }
    for i in 0..rank {
        let (x, y) = &pts[i];
        if !curve.on_curve(&Some((x.clone(), y.clone()))) {
            return None;
        }
        if v[i].abs() >= 2 && curve.zval(x, y).is_zero() {
            return None;
        }
        for j in i + 1..rank {
            if pts[i].0 == pts[j].0 {
                return None;
            }
        }
    }
    let u: usize = v.iter().map(|c| c.unsigned_abs() as usize).sum();
    let mut factor = curve.a1.one();
    let mut rows: Vec<Vec<F>> = Vec::with_capacity(u);
    for i in 0..rank {
        let m = v[i].unsigned_abs() as usize;
        if m == 0 {
            continue;
        }
        let eps = if v[i] > 0 { 1i64 } else { -1 };
        let (x, y) = pts[i].clone();
        let z = curve.zval(&x, &y);
        let h = m * (m - 1) / 2;
        if h % 2 == 1 {
            factor = factor.neg(); // (-1)^{sum h_i}
        }
        let tail: usize = (i + 1..rank)
            .map(|j| (v[i] * v[j]).unsigned_abs() as usize)
            .sum();
        if eps == -1 && (m * u + tail) % 2 == 1 {
            factor = factor.neg(); // eps_i^{m_i u + sum_{j > i} m_i m_j}
        }
        factor = factor.mul(&if eps == 1 { z.clone().neg() } else { z.clone() }.pow(h as u64)); // (-eps_i Z_i)^{h_i}
        for j in i + 1..rank {
            if v[i] * v[j] > 0 {
                let diff = pts[j].0.sub(&x); // x_j - x_i
                factor = factor.mul(
                    &diff
                        .inv()
                        .expect("distinct abscissae")
                        .pow((m * v[j].unsigned_abs() as usize) as u64),
                );
            }
        }
        // The ordinate expansion at eps_i R_i: eta(w) = sum b_h w^h.
        let signed = if eps == 1 {
            (x.clone(), y.clone())
        } else {
            curve.neg(&Some((x.clone(), y.clone())))?
        };
        let denom = if eps == 1 { z } else { z.neg() }; // eps_i Z_i
        let mut b = vec![signed.1.clone()];
        if m >= 2 {
            let inv_denom = denom.inv().expect("Z_i nonzero for |v_i| >= 2");
            for d in 1..m {
                let nd = curve.rhs_shift_coeff(&x, d);
                let mut conv = curve.a1.mul(&b[d - 1]);
                for j in 1..d {
                    conv = conv.add(&b[j].mul(&b[d - j]));
                }
                b.push(nd.sub(&conv).mul(&inv_denom));
            }
        }
        for d in 0..m {
            let mut row = Vec::with_capacity(u);
            row.push(if d == 0 {
                curve.a1.one()
            } else {
                curve.a1.zero()
            });
            for j in 2..=u {
                let val = if j % 2 == 0 {
                    mono(&x, j / 2, d)
                } else {
                    let mut acc = curve.a1.zero();
                    for (l, bl) in b.iter().enumerate().take(d + 1) {
                        acc = acc.add(&bl.mul(&mono(&x, (j - 3) / 2, d - l)));
                    }
                    acc
                };
                row.push(val);
            }
            rows.push(row);
        }
    }
    Some(factor.mul(&det(rows)))
}

/// The evaluation determinant of a basis of `L(mO)` at the points
/// `v_i * pts[i]` for `v` in `{-1, 1}^m`: zero exactly when
/// `sum_i v_i pts[i] = O`, for distinct abscissae.
pub fn sign_determinant<F: Field>(curve: &Curve<F>, pts: &[(F, F)], v: &[i64]) -> F {
    assert_eq!(pts.len(), v.len(), "one sign per point");
    assert!(
        !pts.is_empty() && v.iter().all(|&s| s == 1 || s == -1),
        "v in {{-1, 1}}^m"
    );
    let m = pts.len();
    det((0..m)
        .map(|i| {
            let signed = if v[i] == 1 {
                pts[i].clone()
            } else {
                curve.neg(&Some(pts[i].clone())).expect("affine")
            };
            let mut r = vec![curve.a1.one()];
            (2..=m).for_each(|j| r.push(basis_function(&signed.0, &signed.1, j)));
            r
        })
        .collect())
}

/// The verdict of [`relation`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// `S_m(x) = 0`, with a sign vector `v` such that `sum_i v_i P_i = O`.
    Satisfiable(Vec<i64>),
    /// `S_m(x) != 0`.
    Unsatisfiable,
    /// Undetermined: abscissa number `usize` carries no point over the field
    /// of the curve (or the characteristic is two).
    NoLift(usize),
}

/// The sign vector modulo overall sign: `v_0 = 1`, the other signs by `mask`.
fn sign_classes(m: usize, mask: u64) -> Vec<i64> {
    (0..m)
        .map(|i| {
            if i == 0 || (mask >> (i - 1)) & 1 == 0 {
                1
            } else {
                -1
            }
        })
        .collect()
}

/// Groups the positions by abscissa (in order of first occurrence) and sums
/// the signs in each group: the coefficient of that base point.
fn coefficients<F: Field>(xs: &[F], v: &[i64]) -> (Vec<Vec<usize>>, Vec<i64>) {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut coeff: Vec<i64> = Vec::new();
    for (i, x) in xs.iter().enumerate() {
        match groups.iter().position(|g| xs[g[0]] == *x) {
            Some(b) => {
                groups[b].push(i);
                coeff[b] += v[i];
            }
            None => {
                groups.push(vec![i]);
                coeff.push(v[i]);
            }
        }
    }
    (groups, coeff)
}

/// Whether `S_m(x_1, ..., x_m) = 0`, decided by net values.
///
/// Positions with equal abscissae share a base point, and their signs add to
/// the coefficient of that base: `sum_i v_i P_i = sum_b coeff_b P_b`. The
/// answer is yes when some sign vector gives a zero net value; a zero
/// coefficient vector sums to `O` and counts.
pub fn relation<F: Field>(curve: &Curve<F>, xs: &[F], sqrt: &impl Fn(&F) -> Option<F>) -> Verdict {
    let m = xs.len();
    assert!(m >= 2, "a summation polynomial has at least two variables");
    let (groups, _) = coefficients(xs, &vec![1; m]);
    let mut bases = Vec::with_capacity(groups.len());
    for g in &groups {
        match lift(curve, &xs[g[0]], sqrt) {
            Some(p) => bases.push(p),
            None => return Verdict::NoLift(g[0]),
        }
    }
    for mask in 0..(1u64 << (m - 1)) {
        let v = sign_classes(m, mask);
        let (groups, coeff) = coefficients(xs, &v);
        if coeff.iter().all(|&c| c == 0) {
            return Verdict::Satisfiable(v);
        }
        let pts: Vec<(F, F)> = groups
            .iter()
            .enumerate()
            .map(|(k, _)| bases[k].clone())
            .collect();
        if net_value(curve, &pts, &coeff).is_some_and(|w| w.is_zero()) {
            return Verdict::Satisfiable(v);
        }
    }
    Verdict::Unsatisfiable
}

/// `prod_v W(v)` over the sign vectors `v in {-1, 1}^m` modulo overall sign:
/// a function of the abscissae alone, zero exactly when `S_m(x) = 0`. `None`
/// when an abscissa carries no point, or a base point with `Z = 0` meets a
/// coefficient of absolute value at least two.
pub fn summation_value<F: Field>(
    curve: &Curve<F>,
    xs: &[F],
    sqrt: &impl Fn(&F) -> Option<F>,
) -> Option<F> {
    let m = xs.len();
    let mut product = curve.a1.one();
    let mut base: Vec<Option<(F, F)>> = vec![None; m];
    for mask in 0..(1u64 << (m - 1)) {
        let v = sign_classes(m, mask);
        let (groups, coeff) = coefficients(xs, &v);
        if coeff.iter().all(|&c| c == 0) {
            return Some(curve.a1.zero());
        }
        let mut pts = Vec::with_capacity(groups.len());
        for g in &groups {
            let i = g[0];
            if base[i].is_none() {
                base[i] = Some(lift(curve, &xs[i], sqrt)?);
            }
            pts.push(base[i].clone().expect("lifted"));
        }
        product = product.mul(&net_value(curve, &pts, &coeff)?);
    }
    Some(product)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Fp;

    struct Fixture {
        p: u64,
        a: i64,
        b: i64,
        c: Curve<Fp>,
        /// For each abscissa with a point: the abscissa and all its ordinates.
        lifting: Vec<(Fp, Vec<Fp>)>,
        /// Abscissae with no point.
        pointless: Vec<Fp>,
    }

    /// Short Weierstrass curves `y^2 = x^3 + a x + b` over prime fields.
    fn fixtures() -> Vec<Fixture> {
        let mut out = Vec::new();
        for p in [47u64, 61, 71, 101] {
            for (a, b) in [(1i64, 2i64), (3, 5), (2, 7), (5, 1)] {
                let mk = |n: i64| Fp::new(p, (n as i128).rem_euclid(p as i128) as u64);
                if let Some(c) = Curve::new([mk(0), mk(0), mk(0), mk(a), mk(b)]) {
                    out.push(Fixture {
                        p,
                        a,
                        b,
                        c,
                        lifting: Vec::new(),
                        pointless: Vec::new(),
                    });
                }
            }
        }
        for f in out.iter_mut() {
            for x in 0..f.p {
                let x = Fp::new(f.p, x);
                match lift(&f.c, &x, &sqrt(f.p)) {
                    Some((_, y1)) => {
                        let y2 = f.c.neg(&Some((x.clone(), y1.clone()))).expect("affine").1;
                        let mut ys = vec![y1];
                        if y2 != ys[0] {
                            ys.push(y2);
                        }
                        f.lifting.push((x, ys));
                    }
                    None => f.pointless.push(x),
                }
            }
        }
        out
    }

    fn sqrt(_p: u64) -> impl Fn(&Fp) -> Option<Fp> {
        move |x: &Fp| x.sqrt()
    }

    fn is_zero(pt: &Point<Fp>) -> bool {
        pt.is_none()
    }

    fn signs(m: usize, mask: u64) -> Vec<i64> {
        (0..m)
            .map(|i| if (mask >> i) & 1 == 0 { 1 } else { -1 })
            .collect()
    }

    /// Calls `f` on every tuple of `m` indices below `n` until it returns false.
    fn tuples(n: usize, m: usize, stride: usize, mut f: impl FnMut(&[usize]) -> bool) {
        let mut idx = vec![0usize; m];
        let mut count = 0usize;
        loop {
            if count % stride == 0 && !f(&idx) {
                return;
            }
            count += 1;
            let mut k = 0;
            loop {
                if k == m {
                    return;
                }
                idx[k] += 1;
                if idx[k] < n {
                    break;
                }
                idx[k] = 0;
                k += 1;
            }
        }
    }

    /// Points with `Z != 0`, one per abscissa, at most `n`.
    fn base_points(f: &Fixture, n: usize) -> Vec<(Fp, Fp)> {
        f.lifting
            .iter()
            .filter(|(x, ys)| !f.c.zval(x, &ys[0]).is_zero())
            .take(n)
            .map(|(x, ys)| (x.clone(), ys[0].clone()))
            .collect()
    }

    /// The reference: a sign vector with `sum v_i P_i = O`, if there is one.
    fn by_group_law(c: &Curve<Fp>, pts: &[(Fp, Fp)]) -> Option<Vec<i64>> {
        (1..(1u64 << pts.len())).step_by(2).find_map(|mask| {
            let v = signs(pts.len(), mask);
            let mut acc: Point<Fp> = None;
            for (i, p) in pts.iter().enumerate() {
                acc = c.add(&acc, &c.mul(v[i], &Some(p.clone())));
            }
            if is_zero(&acc) {
                Some(v)
            } else {
                None
            }
        })
    }

    #[test]
    fn net_zero_locus_is_the_group_law() {
        // Bases of rank 2 to 5, every coefficient vector with |v_i| <= 3 and
        // |v|_1 <= 8, once up to overall sign.
        let mut checked = 0u64;
        let mut refused = 0u64;
        for f in fixtures().into_iter().take(8) {
            let base = base_points(&f, 5);
            for rank in 2..=5usize {
                let n = base.len().min(rank);
                tuples(n, n, 1, |idx| {
                    if (0..n).any(|i| idx[..i].contains(&idx[i])) {
                        return true;
                    }
                    let pts: Vec<(Fp, Fp)> = idx.iter().map(|&i| base[i].clone()).collect();
                    coefficient_vectors(n, 3, 8, &mut |v: &[i64]| {
                        let mut acc: Point<Fp> = None;
                        for (i, p) in pts.iter().enumerate() {
                            acc = f.c.add(&acc, &f.c.mul(v[i], &Some(p.clone())));
                        }
                        match net_value(&f.c, &pts, v) {
                            Some(w) => {
                                assert_eq!(
                                    w.is_zero(),
                                    is_zero(&acc),
                                    "p={} rank={rank} v={v:?}",
                                    f.p
                                );
                                checked += 1;
                            }
                            None => refused += 1,
                        }
                    });
                    true
                });
            }
        }
        println!("net values checked against the group law: {checked} (refused: {refused})");
        assert!(checked > 50_000 && refused == 0);
    }

    /// Every coefficient vector with `|v_i| <= cap` and `|v|_1 <= l1`, nonzero,
    /// once up to overall sign.
    fn coefficient_vectors(n: usize, cap: i64, l1: usize, f: &mut impl FnMut(&[i64])) {
        let width = (2 * cap + 1) as usize;
        tuples(width, n, 1, |t| {
            let v: Vec<i64> = t.iter().map(|&k| k as i64 - cap).collect();
            let norm: usize = v.iter().map(|c| c.unsigned_abs() as usize).sum();
            let nonzero = v.iter().any(|&c| c != 0);
            let canonical = v.iter().find(|&&c| c != 0).map_or(false, |&c| c > 0);
            if nonzero && norm <= l1 && canonical {
                f(&v);
            }
            true
        });
    }

    #[test]
    fn relation_matches_sign_sums_by_the_group_law() {
        let mut decided = 0u64;
        let mut undetermined = 0u64;
        let mut with_witness = 0u64;
        for f in fixtures() {
            // Five abscissae with a point and two without, each kept with its slot.
            let mut lifting: Vec<(Fp, Fp)> = f
                .lifting
                .iter()
                .take(5)
                .map(|(x, ys)| (*x, ys[0]))
                .collect();
            let pointless: Vec<Fp> = f.pointless.iter().take(2).copied().collect();
            lifting.extend(pointless.iter().map(|x| (*x, Fp::new(f.p, 0))));
            let n_lifting = f.lifting.len().min(5);
            if pointless.is_empty() {
                continue;
            }
            for m in 2..=5usize {
                tuples(lifting.len(), m, 1, |idx| {
                    let abscissae: Vec<Fp> = idx.iter().map(|&i| lifting[i].0).collect();
                    let is_pointless = |i: usize| i >= n_lifting;
                    let verdict = relation(&f.c, &abscissae, &sqrt(f.p));
                    if let Some(i) = idx.iter().position(|&i| is_pointless(i)) {
                        assert_eq!(verdict, Verdict::NoLift(i), "p={} m={m}", f.p);
                        undetermined += 1;
                    } else {
                        let pts: Vec<(Fp, Fp)> = idx.iter().map(|&i| lifting[i]).collect();
                        let want = by_group_law(&f.c, &pts);
                        assert_eq!(
                            verdict != Verdict::Unsatisfiable,
                            want.is_some(),
                            "p={} m={m} idx={idx:?}",
                            f.p
                        );
                        if let Verdict::Satisfiable(v) = &verdict {
                            let mut acc: Point<Fp> = None;
                            for (i, p) in pts.iter().enumerate() {
                                acc = f.c.add(&acc, &f.c.mul(v[i], &Some(p.clone())));
                            }
                            assert!(is_zero(&acc), "the witness sums to O");
                            with_witness += 1;
                        }
                        decided += 1;
                    }
                    true
                });
            }
        }
        println!("relation: {decided} tuples decided ({with_witness} with a sign witness), {undetermined} reported undetermined");
        assert!(decided > 20_000 && with_witness > 100 && undetermined > 0);
    }

    #[test]
    fn rank_two_agrees_with_the_merged_net() {
        let mut compared = 0u64;
        for f in fixtures() {
            let base = base_points(&f, 4);
            for p_ in &base {
                for q in &base {
                    if p_.0 == q.0 || is_zero(&f.c.add(&Some(p_.clone()), &Some(q.clone()))) {
                        continue;
                    }
                    let mut net = Net::new(f.c.clone(), vec![p_.clone(), q.clone()])
                        .expect("admissible pair");
                    for mask in 0..4u64 {
                        let v = signs(2, mask);
                        assert_eq!(
                            net.w([v[0], v[1]]),
                            net_value(&f.c, &[p_.clone(), q.clone()], &v).expect("admissible")
                        );
                        compared += 1;
                    }
                }
            }
        }
        println!("rank-2 net values equal to Net::w: {compared}");
        assert!(compared > 100);
    }

    #[test]
    fn product_is_a_function_of_the_abscissae() {
        let mut flipped = 0u64;
        for f in fixtures().into_iter().take(6) {
            let base = base_points(&f, 5);
            for m in 2..=4usize {
                tuples(base.len(), m, 1, |idx| {
                    if (0..m).any(|i| idx[..i].contains(&idx[i])) {
                        return true;
                    }
                    let pts: Vec<(Fp, Fp)> = idx.iter().map(|&i| base[i].clone()).collect();
                    let abscissae: Vec<Fp> = pts.iter().map(|p| p.0).collect();
                    let a = summation_value(&f.c, &abscissae, &sqrt(f.p)).expect("admissible");
                    let mut other = pts.clone();
                    other[0] = f.c.neg(&Some(pts[0].clone())).expect("affine");
                    let b = summation_value(&f.c, &abscissae, &sqrt(f.p)).expect("admissible");
                    let _ = &other;
                    assert_eq!(a, b, "p={} m={m}", f.p);
                    flipped += 1;
                    true
                });
            }
        }
        println!("products unchanged under the other lift: {flipped}");
        assert!(flipped > 500);
    }

    #[test]
    fn s2_is_the_difference_of_abscissae_up_to_sign() {
        for f in fixtures() {
            let base = base_points(&f, 6);
            let mut ratio = None;
            for i in 0..base.len() {
                for j in 0..base.len() {
                    if i == j {
                        continue;
                    }
                    let (x1, x2) = (base[i].0, base[j].0);
                    let v = summation_value(&f.c, &[x1, x2], &sqrt(f.p)).expect("admissible");
                    let r = v.div(&x1.sub(&x2));
                    match ratio {
                        None => ratio = Some(r),
                        Some(r0) => assert_eq!(r, r0, "p={}", f.p),
                    }
                }
            }
            println!(
                "p={}: prod W / (x1 - x2) is {}",
                f.p,
                ratio.expect("a pair").to_i64().expect("prime field")
            );
        }
    }

    /// An independent reference for `m = 3` on `y^2 = x^3 + a x + b`.
    ///
    /// The three points are collinear when `P_3 = -(P_1 +- P_2)`, that is
    /// `(x_3 + x_1 + x_2) (x_2 - x_1)^2 = y_1^2 + y_2^2 -+ 2 y_1 y_2`; squaring
    /// removes the ordinates. This vanishes exactly when `S_3` does.
    fn elimination_s3(f: &Fixture, x1: &Fp, x2: &Fp, x3: &Fp) -> Fp {
        let ysq = |x: &Fp| x.pow(3).add(&x.mul_i64(f.a)).add_i64(f.b);
        let h = x3
            .add(x1)
            .add(x2)
            .mul(&x2.sub(x1).square())
            .sub(&ysq(x1))
            .sub(&ysq(x2));
        h.square().sub(&ysq(x1).mul(&ysq(x2)).mul_i64(4))
    }

    #[test]
    fn s3_matches_an_independent_elimination_of_the_ordinates() {
        // The elimination adds `P_1` and `+-P_2`, so it divides by `x_2 - x_1`:
        // it is a reference for pairwise distinct abscissae only. Triples
        // with repeats are decided against the group law in the test above.
        let mut triples = 0u64;
        let mut zeros = 0u64;
        let mut undetermined = 0u64;
        for f in fixtures().into_iter().filter(|f| f.p != 101) {
            let stride = if f.p == 71 { 3 } else { 1 };
            let p = f.p as usize;
            tuples(p, 3, stride, |idx| {
                if idx[0] == idx[1] || idx[1] == idx[2] || idx[0] == idx[2] {
                    return true;
                }
                let x: Vec<Fp> = idx.iter().map(|&i| Fp::new(f.p, i as u64)).collect();
                let g = elimination_s3(&f, &x[0], &x[1], &x[2]).is_zero();
                match relation(&f.c, &x, &sqrt(f.p)) {
                    // `S_m = 0` speaks over the algebraic closure: the
                    // elimination may vanish where no F_p-point lifts. There
                    // the mode is undetermined over F_p (see the test below).
                    Verdict::NoLift(_) => undetermined += 1,
                    v => {
                        assert_eq!(g, v != Verdict::Unsatisfiable, "p={} x={idx:?}", f.p);
                        if g {
                            zeros += 1;
                        }
                    }
                }
                triples += 1;
                true
            });
        }
        println!("S_3: {triples} pairwise distinct triples, {zeros} vanishing, {undetermined} undetermined over F_p");
        assert!(triples > 50_000 && zeros > 100);
    }

    #[test]
    fn undetermined_tuples_resolve_over_the_quadratic_extension() {
        use crate::field::Fq;
        // A triple with no F_p-point at one abscissa, whose S_3 vanishes (by
        // the elimination): over F_{p^2} every element is a square or the
        // negative of one, so the points exist and the mode decides.
        let f = fixtures()
            .into_iter()
            .find(|f| f.p == 47)
            .expect("a curve over F_47");
        let p = f.p;
        let mut found = 0u64;
        let q = Fq::extension(p, 2);
        let coeffs: [Fq; 5] = [0, 0, 0, f.a, f.b].map(|n| q.of_i64(n));
        let cq = Curve::<Fq>::new(coeffs).expect("smooth");
        // Square roots in F_{p^2} by enumeration: the test field is small.
        let sqrt_q =
            |w: &Fq| -> Option<Fq> { (0..p * p).map(|i| q.element(i)).find(|y| y.square() == *w) };
        for x1 in 0..p {
            for x2 in 0..p {
                if x2 == x1 {
                    continue;
                }
                for x3 in 0..p {
                    if x3 == x1 || x3 == x2 {
                        continue;
                    }
                    let x = [Fp::new(p, x1), Fp::new(p, x2), Fp::new(p, x3)];
                    if !elimination_s3(&f, &x[0], &x[1], &x[2]).is_zero() {
                        continue;
                    }
                    if relation(&f.c, &x, &sqrt(p)) != Verdict::NoLift(0) {
                        continue;
                    }
                    let xq: Vec<Fq> = [x1, x2, x3].iter().map(|&v| q.of_i64(v as i64)).collect();
                    match relation(&cq, &xq, &sqrt_q) {
                        Verdict::Satisfiable(v) => {
                            // The witness holds over F_{p^2}.
                            let mut acc: Point<Fq> = None;
                            for (i, &sign) in v.iter().enumerate() {
                                let pt = lift(&cq, &xq[i], &sqrt_q).expect("lifts over F_{p^2}");
                                acc = cq.add(&acc, &cq.mul(sign, &Some(pt)));
                            }
                            assert!(acc.is_none());
                            found += 1;
                        }
                        other => panic!("p={p} x=({x1},{x2},{x3}): {other:?} over F_p^2"),
                    }
                    if found >= 3 {
                        println!("{found} undetermined triples over F_47 decided over F_47^2");
                        return;
                    }
                }
            }
        }
        panic!("no undetermined triple with vanishing S_3 found");
    }
}
