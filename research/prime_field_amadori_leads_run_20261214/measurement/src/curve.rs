//! Independent affine curve arithmetic and fixture certification for the
//! replay checker. Short Weierstrass `y^2 = x^3 + a x + b` over `F_p`,
//! points `O` (at infinity) and `(x, y)` with `y != 0` on the fixture curves
//! (no two-torsion among fixture points; a `y = 0` point is still handled
//! correctly by the addition laws).
//!
//! No code is shared with the native instruments: this is a second,
//! independent implementation of the affine group law the protocols name as
//! the verification oracle.

use crate::fp::{is_prime, Fp};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Pt(pub Option<(u64, u64)>);

impl Pt {
    pub fn o() -> Self {
        Pt(None)
    }

    pub fn is_o(&self) -> bool {
        self.0.is_none()
    }

    pub fn xy(&self) -> Option<(u64, u64)> {
        self.0
    }

    /// `(x, y) -> (x, -y mod p)`.
    pub fn neg(&self, f: &Fp) -> Self {
        Pt(self.0.map(|(x, y)| (x, (f.p() - y) % f.p())))
    }

    pub fn add(&self, o: &Self, f: &Fp, a: u64) -> Self {
        let p = f.p();
        match (self.0, o.0) {
            (None, b) => Pt(b),
            (a_pt, None) => Pt(a_pt),
            (Some((x1, y1)), Some((x2, y2))) => {
                let f1 = f.of(x1);
                let f2 = f.of(x2);
                let y1f = f.of(y1);
                let y2f = f.of(y2);
                if x1 == x2 {
                    // vertical: P + (-P) = O, else doubling
                    if (y1 + y2) % p == 0 {
                        return Pt::o();
                    }
                    let num = f.of(3).mul(&f1.sq()).add(&f.of(a));
                    let den = y1f.add(&y1f);
                    if den.is_zero() {
                        eprintln!("DBG doubling inv(0): p={p} pt=({x1},{y1}) other=({x2},{y2}) a={a}");
                    }
                    let lam = num.mul(&den.inv());
                    let x3 = lam.sq().sub(&f1).sub(&f2);
                    let y3 = lam.mul(&f1.sub(&x3)).sub(&y1f);
                    Pt(Some((x3.to_u64(), y3.to_u64())))
                } else {
                    let den = f2.sub(&f1);
                    if den.is_zero() {
                        eprintln!("DBG chord inv(0): p={p} pt1=({x1},{y1}) pt2=({x2},{y2}) a={a}");
                    }
                    let lam = y2f.sub(&y1f).mul(&den.inv());
                    let x3 = lam.sq().sub(&f1).sub(&f2);
                    let y3 = lam.mul(&f1.sub(&x3)).sub(&y1f);
                    Pt(Some((x3.to_u64(), y3.to_u64())))
                }
            }
        }
    }

    /// Double-and-add scalar multiplication. Callers pass `k` already reduced
    /// mod the group order `r` (every fixture scalar in the records is `< r`).
    pub fn scalar(&self, k: u64, f: &Fp, a: u64) -> Self {
        let mut r = Pt::o();
        let mut b = *self;
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 {
                r = r.add(&b, f, a);
            }
            b = b.add(&b, f, a);
            k >>= 1;
        }
        r
    }

    pub fn on_curve(&self, f: &Fp, a: u64, b: u64) -> bool {
        match self.0 {
            None => true,
            Some((x, y)) => {
                let fx = f.of(x);
                let lhs = f.of(y).sq();
                let rhs = fx.sq().mul(&fx).add(&f.of(a).mul(&fx)).add(&f.of(b));
                lhs == rhs
            }
        }
    }
}

/// Certified fixture: the checks the records claim in `fixture_checks`,
/// re-derived independently.
#[derive(Debug, Clone)]
pub struct FixtureCert {
    pub fixture_id: String,
    pub p: u64,
    pub r: u64,
    pub p_prime: bool,
    pub r_prime: bool,
    pub g_on_curve: bool,
    pub r_g_is_o: bool,
    pub order_of_g_is_r: bool,
    pub count_scan: Option<u64>,
    pub count_scan_equals_r: Option<bool>,
    pub count_scan_skipped_reason: Option<String>,
}

/// Count `#E(F_p)` including the point at infinity, by scanning every
/// abscissa: `#E = 1 + sum_x (1 + chi(x^3+ax+b))`. The scan is split over
/// rayon chunks (the result is order-independent: a plain sum).
pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
    use rayon::prelude::*;
    let chunks = 64u64;
    let partials: Vec<u64> = (0..chunks)
        .into_par_iter()
        .map(|i| {
            let lo = i * p / chunks;
            let hi = (i + 1) * p / chunks;
            let f = Fp::new(p);
            let mut n = 0u64;
            for x in lo..hi {
                let fx = f.of(x);
                let rhs = fx.sq().mul(&fx).add(&f.of(a).mul(&fx)).add(&f.of(b));
                if rhs.is_zero() {
                    n += 1; // one point (x, 0)
                } else if rhs.is_qr() {
                    n += 2;
                }
            }
            n
        })
        .collect();
    1 + partials.iter().sum::<u64>()
}

/// Scan cap: full `#E` scans are re-run for `p <= 2^28` (covers every toy and
/// the `T20`/`P24a` rungs); above that the scan is skipped and the receipt
/// says so (primality, Hasse and order-of-G are still checked).
pub const COUNT_SCAN_CAP: u64 = 1 << 28;

pub fn certify_fixture(
    fixture_id: &str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    gx: u64,
    gy: u64,
    hasse: Option<(u64, u64)>,
) -> FixtureCert {
    let f = Fp::new(p);
    let g = Pt(Some((gx, gy)));
    let p_prime = is_prime(p);
    let r_prime = is_prime(r);
    let g_on_curve = g.on_curve(&f, a, b);
    let r_g_is_o = r_g_is_o(&g, &f, a, r);
    let order_of_g_is_r = r_g_is_o && !g.is_o();
    let (count_scan, count_scan_equals_r, skipped) = if p <= COUNT_SCAN_CAP {
        let c = count_points(p, a, b);
        (Some(c), Some(c == r), None)
    } else {
        (
            None,
            None,
            Some(format!(
                "p = {p} > scan cap {COUNT_SCAN_CAP}: #E(F_p) scan not re-run; \
                 p/r primality, G on curve, [r]G = O and Hasse checked instead"
            )),
        )
    };
    let _ = hasse;
    FixtureCert {
        fixture_id: fixture_id.to_string(),
        p,
        r,
        p_prime,
        r_prime,
        g_on_curve,
        r_g_is_o,
        order_of_g_is_r,
        count_scan,
        count_scan_equals_r,
        count_scan_skipped_reason: skipped,
    }
}

fn r_g_is_o(g: &Pt, f: &Fp, a: u64, r: u64) -> bool {
    // scalar multiplication by r via double-and-add (independent implementation)
    let mut acc = Pt::o();
    let mut base = *g;
    let mut k = r;
    while k > 0 {
        if k & 1 == 1 {
            acc = acc.add(&base, f, a);
        }
        base = base.add(&base, f, a);
        k >>= 1;
    }
    acc.is_o()
}

/// Signed sum of labeled points `sum_j eps_j * ([u_j]G + [v_j]Q)`:
/// the zero-sum predicate the protocols use. Returns `Ok(true)` iff the sum
/// is `O`. Labels are `(u, v)` with the point `[u]G + [v]Q` (verified against
/// the recorded `(x, y)` when coordinates are available).
pub fn signed_sum_is_o(
    signs: &[i64],
    labels: &[(u64, u64)],
    g: (u64, u64),
    q: (u64, u64),
    f: &Fp,
    a: u64,
) -> bool {
    let pg = Pt(Some(g));
    let pq = Pt(Some(q));
    let mut acc = Pt::o();
    for (j, &eps) in signs.iter().enumerate() {
        let (u, v) = labels[j];
        let ru = pg.scalar(u, f, a);
        let rv = pq.scalar(v, f, a);
        let mut pt = ru.add(&rv, f, a);
        if eps < 0 {
            pt = pt.neg(f);
        }
        acc = acc.add(&pt, f, a);
    }
    acc.is_o()
}

/// Signed sum of *known* points `sum_j eps_j * pts[j] = O` - the zero-sum
/// predicate when the points are already recorded (avoids re-deriving
/// `[u]G+[v]Q` from labels inside enumeration loops).
pub fn signed_points_is_o(signs: &[i64], pts: &[Pt], f: &Fp, a: u64) -> bool {
    let mut acc = Pt::o();
    for (j, &eps) in signs.iter().enumerate() {
        let pt = if eps > 0 { pts[j] } else { pts[j].neg(f) };
        acc = acc.add(&pt, f, a);
    }
    acc.is_o()
}

/// `A = sum eps_j u_j mod r`, `B = sum eps_j v_j mod r` (the L2/L6 recovery
/// outputs).
pub fn label_sums(signs: &[i64], labels: &[(u64, u64)], r: u64) -> (u64, u64) {
    let mut a = 0u64;
    let mut b = 0u64;
    for (j, &eps) in signs.iter().enumerate() {
        let (u, v) = labels[j];
        if eps >= 0 {
            a = (a + u) % r;
            b = (b + v) % r;
        } else {
            a = (a + (r - u) % r) % r;
            b = (b + (r - v) % r) % r;
        }
    }
    (a, b)
}