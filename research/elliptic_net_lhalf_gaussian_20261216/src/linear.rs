//! Linear-phase lattice sums on a rational coset, by half-translate doubling.
//!
//! [`lattice_sum`] computes
//!
//! ```text
//! T(G, F, c, xi) = sum_{x in F Z^r + c} exp(-pi ||x||_G^2) e(xi^t x)
//! ```
//!
//! the way Appendix A of Zhang (2026) and Appendix F of Kiltz (2026) specify:
//! the exact minimum `d_{h,a}` and all minimizers of every half-translate
//! coset `h + F a/2 + F Z^r`, tables of `(count, phase sum)` at `tau = 2^J`,
//! then `J` applications of the doubling identity down to `tau = 1`.
//!
//! Structure (cosets, minima, ties, the constants `R, u, v, J`) is exact
//! rational arithmetic. The tables are `f64`, so the error budget of the
//! papers (`p0` fractional bits, error `2^{-t}`) is reported but not achieved.

use crate::closest::{closest, closest_blocks, Closest};
use crate::error::{Error, Res};
use crate::linalg::Mat;
use crate::rat::{dot, lcm, Rat};
use std::f64::consts::PI;

/// A complex number in `f64`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C {
    pub re: f64,
    pub im: f64,
}

impl C {
    pub const ZERO: C = C { re: 0.0, im: 0.0 };
    pub const ONE: C = C { re: 1.0, im: 0.0 };

    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: C) -> C {
        C {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: C) -> C {
        C {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, o: C) -> C {
        C {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    pub fn scale(self, s: f64) -> C {
        C {
            re: self.re * s,
            im: self.im * s,
        }
    }

    pub fn conj(self) -> C {
        C {
            re: self.re,
            im: -self.im,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn div(self, o: C) -> C {
        let den = o.re * o.re + o.im * o.im;
        C {
            re: (self.re * o.re + self.im * o.im) / den,
            im: (self.im * o.re - self.re * o.im) / den,
        }
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
}

impl std::ops::Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C::add(self, o)
    }
}
impl std::ops::Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        C::sub(self, o)
    }
}
impl std::ops::Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C::mul(self, o)
    }
}
impl std::ops::Div for C {
    type Output = C;
    fn div(self, o: C) -> C {
        C::div(self, o)
    }
}

/// `exp(-pi x)` for `x >= 0`.
pub fn gauss(x: f64) -> f64 {
    if x <= 0.0 {
        1.0
    } else {
        (-PI * x).exp()
    }
}

/// `e(theta) = exp(2 pi i theta)` for a rational `theta`, reduced modulo one
/// exactly before any rounding.
pub fn phase(theta: Rat) -> C {
    let ang = 2.0 * PI * theta.frac().to_f64();
    C {
        re: ang.cos(),
        im: ang.sin(),
    }
}

/// Which paper's constants select the number of doubling levels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scheme {
    /// Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*, Appendix A.
    Zhang2026,
    /// Kiltz, *Elliptic Curve Discrete Logarithms in L[1/2, 2] Time*, Appendix F.
    Kiltz2026,
}

#[derive(Clone, Debug)]
enum Structure {
    General,
    /// `G = diag(B, B^-1)`, `F = [[I, 0], [-D^t, I]]`: enumerate blockwise.
    Blocks {
        b: Mat,
        d: Mat,
    },
}

#[derive(Clone, Debug)]
pub struct Lattice {
    pub f: Mat,
    pub g: Mat,
    pub c: Vec<Rat>,
    pub xi: Vec<Rat>,
    structure: Structure,
}

impl Lattice {
    /// A general rational coset. `F` nonsingular, `G` symmetric positive
    /// definite, all of the same rank.
    pub fn new(f: Mat, g: Mat, c: Vec<Rat>, xi: Vec<Rat>) -> Res<Lattice> {
        let r = c.len();
        if g.r != r || xi.len() != r {
            return Err(Error::new("Lattice::new: size mismatch"));
        }
        if f.r != r || f.det() == Rat::zero() {
            return Err(Error::new(
                "Lattice::new: F is not nonsingular of the right rank",
            ));
        }
        if !g.is_symmetric() || !g.is_positive_definite() {
            return Err(Error::new(
                "Lattice::new: G is not symmetric positive definite",
            ));
        }
        Ok(Lattice {
            f,
            g,
            c,
            xi,
            structure: Structure::General,
        })
    }

    /// The coset in the form that Poisson summation produces:
    /// `G = diag(B, B^-1)`, `F = [[I, 0], [-D^t, I]]` and the paper's
    /// `c = (c1, c2)`, so the points are `(w1 + c1, w2 + c2 - D^t w1)`.
    pub fn poisson(b: Mat, d: Mat, c1: Vec<Rat>, c2: Vec<Rat>, xi: Vec<Rat>) -> Res<Lattice> {
        let s = c1.len();
        if d.r != s || c2.len() != s {
            return Err(Error::new("Lattice::poisson: size mismatch"));
        }
        if !b.is_symmetric() || !b.is_positive_definite() {
            return Err(Error::new(
                "Lattice::poisson: B is not symmetric positive definite",
            ));
        }
        let binv = b.inv().expect("B invertible");
        let i = Mat::identity(s);
        let z = Mat::zeros(s);
        let f = Mat::blocks(vec![vec![&i, &z], vec![&d.tr().neg(), &i]]);
        let g = Mat::block_diag(&b, &binv);
        let c: Vec<Rat> = c1.into_iter().chain(c2).collect();
        Ok(Lattice {
            f,
            g,
            c,
            xi,
            structure: Structure::Blocks { b, d },
        })
    }

    pub fn rank(&self) -> usize {
        self.c.len()
    }

    fn shift(&self, h: usize, a: usize) -> Vec<Rat> {
        let r = self.c.len();
        let half: Vec<Rat> = (0..r)
            .map(|i| Rat::int(((a >> i) & 1) as i128).mul(Rat::half()))
            .collect();
        let fh = self.f.mul_vec(&half);
        (0..r)
            .map(|i| fh[i].add(if h == 1 { self.c[i] } else { Rat::zero() }))
            .collect()
    }

    fn closest_of(&self, h: usize, a: usize) -> Res<Closest> {
        let r = self.c.len();
        let half: Vec<Rat> = (0..r)
            .map(|i| Rat::int(((a >> i) & 1) as i128).mul(Rat::half()))
            .collect();
        let fh = self.f.mul_vec(&half);
        match &self.structure {
            Structure::General => {
                let shift: Vec<Rat> = (0..r)
                    .map(|i| fh[i].add(if h == 1 { self.c[i] } else { Rat::zero() }))
                    .collect();
                closest(&self.f, &shift, &self.g)
            }
            Structure::Blocks { b, d } => {
                // x = F w + shift with shift = F (a/2) + h c. In the block
                // form x = (w1 + s1, w2 + s2 - D^t (w1 + s1)), so
                // s1 = shift1 and s2 = shift2 + D^t shift1.
                let s = r / 2;
                let s1: Vec<Rat> = (0..s)
                    .map(|i| fh[i].add(if h == 1 { self.c[i] } else { Rat::zero() }))
                    .collect();
                let rest: Vec<Rat> = (0..s)
                    .map(|i| fh[s + i].add(if h == 1 { self.c[s + i] } else { Rat::zero() }))
                    .collect();
                let corr = d.tr().mul_vec(&s1);
                let s2: Vec<Rat> = (0..s).map(|i| rest[i].add(corr[i])).collect();
                closest_blocks(b, d, &s1, &s2)
            }
        }
    }

    /// `d_{h,a}`: the exact minimum of `||x||_G^2` on the coset
    /// `h + F a/2 + F Z^r`, with `h` in `{0, c}` (index 0 or 1) and `a` a
    /// bitmask of `{0,1}^r`.
    pub fn minimum(&self, h: usize, a: usize) -> Res<Rat> {
        self.closest_of(h, a).map(|cl| cl.d)
    }

    /// The point `F w + c` of the target coset.
    pub fn point(&self, w: &[i128]) -> Vec<Rat> {
        let wr: Vec<Rat> = w.iter().map(|&t| Rat::int(t)).collect();
        let x = self.f.mul_vec(&wr);
        (0..x.len()).map(|i| x[i].add(self.c[i])).collect()
    }

    /// `(F w + c)^t G (F w + c)` and `xi^t (F w + c)`, both exact.
    pub fn norm2_and_phase(&self, w: &[i128]) -> (Rat, Rat) {
        let x = self.point(w);
        (self.g.quad(&x), dot(&self.xi, &x))
    }
}

/// The papers' constants for one lattice and one target precision.
#[derive(Clone, Debug)]
pub struct Params {
    pub scheme: Scheme,
    pub rank: usize,
    /// `R = g0 q0^2`, the common denominator of all squared norms. `None` when
    /// it does not fit in 128 bits; `log2_r` is then a floating estimate.
    pub r_const: Option<u128>,
    pub log2_r: f64,
    /// `u`: the exponent in the mass bound `M_tau <= 2^u`.
    pub u: u32,
    /// `v = r + 3u + 12` (Zhang) or `r + 3u + 16` (Kiltz).
    pub v: u32,
    /// The number of doubling levels.
    pub j: u32,
    /// `p0`, the fractional bits the papers' error budget asks of the tables.
    pub p0: u32,
    /// Whether `u` and `J` came from exact integer arithmetic or from a
    /// floating estimate rounded up.
    pub exact: bool,
}

fn lcm_den(vals: impl Iterator<Item = Rat>, acc: &mut i128) {
    for v in vals {
        *acc = lcm(*acc, v.d);
    }
}

/// `R = g0 q0^2` with `q0` a common denominator of `F/2` and `c`, `g0` one of `G`.
fn common_denominator(l: &Lattice) -> Res<(Option<u128>, f64)> {
    let mut q0 = 1i128;
    let half = Rat::half();
    lcm_den(l.f.a.iter().map(|v| v.mul(half)), &mut q0);
    lcm_den(l.c.iter().copied(), &mut q0);
    let mut g0 = 1i128;
    lcm_den(l.g.a.iter().copied(), &mut g0);
    // R = g0 * q0^2 in 128 bits if it fits; otherwise log2 R = log2 g0 + 2 log2 q0.
    let rq = q0.checked_mul(q0);
    match rq
        .and_then(|q| g0.checked_mul(q))
        .and_then(|v| u128::try_from(v).ok())
    {
        Some(r) => Ok((Some(r), (r as f64).log2())),
        None => {
            if q0 <= 0 || g0 <= 0 {
                return Err(Error::new("common denominator is not positive"));
            }
            Ok((None, (g0 as f64).log2() + 2.0 * (q0 as f64).log2()))
        }
    }
}

/// The papers' `u`, `v`, `J`, `p0`.
pub fn params(l: &Lattice, t: u32, scheme: Scheme) -> Res<Params> {
    let r = l.rank();
    if r == 0 {
        return Ok(Params {
            scheme,
            rank: 0,
            r_const: Some(0),
            log2_r: 0.0,
            u: 0,
            v: 0,
            j: 0,
            p0: t,
            exact: true,
        });
    }
    let (r_const, log2_r) = common_denominator(l)?;
    // X = 2^r r! (1 + R)^(r + 1); M_tau < U with U the least power of two above X
    // (Zhang) and M_tau <= X, u = ceil(log2 X) (Kiltz).
    let v_add = match scheme {
        Scheme::Zhang2026 => 12,
        Scheme::Kiltz2026 => 16,
    };
    let (u, exact) = match r_const {
        Some(rc) => {
            let mut x: u128 = 1;
            let mut ok = true;
            for _ in 0..r {
                x = match x.checked_mul(2) {
                    Some(y) => y,
                    None => {
                        ok = false;
                        break;
                    }
                };
            }
            if ok {
                for k in 2..=r as u64 {
                    x = match x.checked_mul(k as u128) {
                        Some(y) => y,
                        None => {
                            ok = false;
                            break;
                        }
                    };
                }
            }
            if ok {
                for _ in 0..=r {
                    x = match x.checked_mul(rc + 1) {
                        Some(y) => y,
                        None => {
                            ok = false;
                            break;
                        }
                    };
                }
            }
            if ok {
                let bits = 128 - x.leading_zeros();
                let u = match scheme {
                    // Least power of two strictly larger than X: 2^bits.
                    Scheme::Zhang2026 => bits,
                    // ceil(log2 X).
                    Scheme::Kiltz2026 => 128 - (x - 1).leading_zeros(),
                };
                (u, true)
            } else {
                (float_u(r, log2_r)?, false)
            }
        }
        None => (float_u(r, log2_r)?, false),
    };
    let v = (r as u32)
        .checked_add(3 * u)
        .and_then(|x| x.checked_add(v_add))
        .ok_or_else(|| Error::new("params: v overflows"))?;
    // B0 = 1 + R (t + u + 5 v + 16); J = max(6, 2 ceil(log2 B0)).
    let (j, exact_j) = match r_const.filter(|_| exact) {
        Some(rc) => {
            let k = t as u128 + u as u128 + 5 * v as u128 + 16;
            let b0 = rc.checked_mul(k).and_then(|x| x.checked_add(1));
            match b0 {
                Some(b0) => {
                    let ceil_log2_b0 = 128 - (b0 - 1).leading_zeros();
                    (std::cmp::max(6, 2 * ceil_log2_b0), true)
                }
                None => (float_j(log2_r, t, u, v)?, false),
            }
        }
        _ => (float_j(log2_r, t, u, v)?, false),
    };
    let p0 = t
        .checked_add(j.saturating_add(5).saturating_mul(v))
        .ok_or_else(|| Error::new("params: p0 overflows"))?;
    Ok(Params {
        scheme,
        rank: r,
        r_const,
        log2_r,
        u,
        v,
        j,
        p0,
        exact: exact && exact_j,
    })
}

/// `log2(1 + R)` from `log2 R`, without forming `R`.
fn log2_one_plus(log2_r: f64) -> f64 {
    if log2_r > 50.0 {
        log2_r
    } else {
        (1.0 + 2f64.powi(log2_r as i32)).log2()
    }
}

fn float_u(r: usize, log2_r: f64) -> Res<u32> {
    let mut lf = 0f64;
    for k in 2..=r as u64 {
        lf += (k as f64).log2();
    }
    // log2 X = r + log2(r!) + (r + 1) log2(1 + R).
    let lx = r as f64 + lf + (r as f64 + 1.0) * log2_one_plus(log2_r);
    // A power of two that is strictly above X for either scheme.
    let u = lx.ceil() as u32 + 1;
    if u > 4_000 {
        return Err(Error::new(format!("params: u = {u} is out of range")));
    }
    Ok(u)
}

fn float_j(log2_r: f64, t: u32, u: u32, v: u32) -> Res<u32> {
    // B0 = 1 + R (t + u + 5v + 16); log2 B0 = log2(1 + R) + log2(t + u + 5v + 16) + epsilon.
    let lb = log2_one_plus(log2_r) + (t as f64 + u as f64 + 5.0 * v as f64 + 16.0).log2();
    let j = std::cmp::max(6, 2 * (lb.ceil() as u32 + 1));
    if j > 8_000 {
        return Err(Error::new(format!("params: J = {j} is out of range")));
    }
    Ok(j)
}

/// Counted work of one evaluation.
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub params_rank: usize,
    pub u: u32,
    pub v: u32,
    pub j: u32,
    pub p0: u32,
    pub cosets: usize,
    /// Minimizers of each coset, indexed `h * 2^r + a`.
    pub minimizers: Vec<usize>,
    pub closest_examined: u64,
    pub levels: u32,
    /// Doubling steps: each is one weight, two products and one square root or division.
    pub doubling_steps: u64,
    pub exp_evals: u64,
    pub phase_evals: u64,
}

thread_local! {
    /// Diagnostic: when `Some(j)`, [`lattice_sum`] stops at `tau = 2^j` and
    /// [`last_tables`] returns the tables there.
    static STOP_AT: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
    static TABLES: std::cell::RefCell<Option<(Vec<f64>, Vec<C>)>> = const { std::cell::RefCell::new(None) };
}

/// Diagnostic: the tables `(M_tau, Z_tau)` of the most recent [`lattice_sum`]
/// that stopped at `tau = 2^j`, indexed `h * 2^r + a`.
pub fn last_tables() -> Option<(Vec<f64>, Vec<C>)> {
    TABLES.with(|t| t.borrow().clone())
}

/// Diagnostic: run `f` with [`lattice_sum`] stopping at `tau = 2^j`.
pub fn with_stop_at<R>(j: Option<u64>, f: impl FnOnce() -> R) -> R {
    STOP_AT.with(|c| c.set(j));
    TABLES.with(|t| *t.borrow_mut() = None);
    let out = f();
    STOP_AT.with(|c| c.set(None));
    out
}

/// `T(G, F, c, xi)` by half-translate doubling, with the papers' constants.
pub fn lattice_sum(l: &Lattice, t: u32, scheme: Scheme) -> Res<(C, Report)> {
    crate::error::guarded("lattice_sum", || lattice_sum_inner(l, t, scheme))?
}

fn lattice_sum_inner(l: &Lattice, t: u32, scheme: Scheme) -> Res<(C, Report)> {
    let r = l.rank();
    let p = params(l, t, scheme)?;
    let mut rep = Report {
        params_rank: r,
        u: p.u,
        v: p.v,
        j: p.j,
        p0: p.p0,
        cosets: 2 << r,
        ..Default::default()
    };
    if r == 0 {
        rep.levels = 0;
        rep.minimizers = vec![1];
        return Ok((phase(Rat::zero()).scale(gauss(l.g.quad(&[]).to_f64())), rep));
    }
    let n = 1usize << r;
    let mut d = vec![Rat::zero(); 2 * n];
    let mut m = vec![0.0f64; 2 * n];
    let mut z = vec![C::ZERO; 2 * n];
    for h in 0..2 {
        for a in 0..n {
            let cl = l.closest_of(h, a)?;
            let idx = h * n + a;
            d[idx] = cl.d;
            rep.minimizers.push(cl.pts.len());
            rep.closest_examined += cl.examined;
            let mut acc = C::ZERO;
            for x in &cl.pts {
                acc = acc.add(phase(dot(&l.xi, x)));
                rep.phase_evals += 1;
            }
            m[idx] = cl.pts.len() as f64;
            z[idx] = acc;
        }
    }
    // Stop at tau = 2^stop when asked (the tables there are returned).
    let stop = STOP_AT.with(|c| c.get());
    for level in (1..=p.j).rev() {
        let tau = 2f64.powi(level as i32 - 1);
        let mut m1 = vec![0.0f64; 2 * n];
        let mut z1 = vec![C::ZERO; 2 * n];
        for h in 0..2 {
            for a in 0..n {
                let mut am = 0.0f64;
                let mut az = C::ZERO;
                for b in 0..n {
                    let delta = d[h * n + (a ^ b)].add(d[b]).sub(d[h * n + a]);
                    if delta < Rat::zero() {
                        return Err(Error::new(format!(
                            "doubling: d_(h,a xor b) + d_(0,b) - d_(h,a) = {delta} < 0 at h={h}, a={a}, b={b}"
                        )));
                    }
                    let w = gauss(2.0 * tau * delta.to_f64());
                    rep.exp_evals += 1;
                    am += w * m[h * n + (a ^ b)] * m[b];
                    az = az.add(z[h * n + (a ^ b)].mul(z[b]).scale(w));
                }
                rep.doubling_steps += 1;
                let mm = am.sqrt().max(1.0);
                m1[h * n + a] = mm;
                z1[h * n + a] = az.scale(1.0 / mm);
            }
        }
        m = m1;
        z = z1;
        rep.levels += 1;
        if stop == Some((level - 1) as u64) {
            TABLES.with(|t| *t.borrow_mut() = Some((m.clone(), z.clone())));
            return Ok((C::ZERO, rep));
        }
    }
    let value = z[n].scale(gauss(d[n].to_f64()));
    if !value.is_finite() {
        return Err(Error::new("lattice_sum: not finite in f64"));
    }
    Ok((value, rep))
}

/// The reference: the truncated sum over `w in [-k, k]^r` of the target coset.
pub fn lattice_sum_direct(l: &Lattice, k: i128) -> C {
    let r = l.rank();
    let mut acc = C::ZERO;
    let mut w = vec![-k; r];
    loop {
        let (q, th) = l.norm2_and_phase(w.as_slice());
        acc = acc.add(phase(th).scale(gauss(q.to_f64())));
        let mut i = 0;
        loop {
            if i == r {
                return acc;
            }
            w[i] += 1;
            if w[i] <= k {
                break;
            }
            w[i] = -k;
            i += 1;
        }
    }
}

/// `M_tau` and `Z_tau` of the coset `(h, a)` at `tau = 2^j`, summed directly
/// over `w in [-k, k]^r`: the oracle for the doubling identity.
pub fn tables_direct(l: &Lattice, h: usize, a: usize, tau: u32, k: i128) -> Res<(f64, C)> {
    crate::error::guarded("tables_direct", || tables_direct_inner(l, h, a, tau, k))?
}

fn tables_direct_inner(l: &Lattice, h: usize, a: usize, tau: u32, k: i128) -> Res<(f64, C)> {
    let r = l.rank();
    let cl = l.closest_of(h, a)?;
    let shift = l.shift(h, a);
    let mut acc_m = 0.0;
    let mut acc_z = C::ZERO;
    let mut w = vec![-k; r];
    let tau = 2f64.powi(tau as i32);
    loop {
        let wr: Vec<Rat> = w.iter().map(|&x| Rat::int(x)).collect();
        let x: Vec<Rat> = (0..r).map(|i| l.f.mul_vec(&wr)[i].add(shift[i])).collect();
        let (q, th) = (l.g.quad(&x), dot(&l.xi, &x));
        let g = gauss(tau * q.sub(cl.d).to_f64());
        acc_m += g;
        acc_z = acc_z.add(phase(th).scale(g));
        let mut i = 0;
        loop {
            if i == r {
                return Ok((acc_m, acc_z));
            }
            w[i] += 1;
            if w[i] <= k {
                break;
            }
            w[i] = -k;
            i += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(n: i128, d: i128) -> Rat {
        Rat::new(n, d)
    }

    fn upstream(c: Rat, xi: Rat) -> Lattice {
        Lattice::new(
            Mat::from_rows(&[&[r(4, 3)]]),
            Mat::from_rows(&[&[r(13, 17)]]),
            vec![c],
            vec![xi],
        )
        .unwrap()
    }

    #[test]
    fn params_match_hand_computation() {
        // F = 4/3, c = F/2: q0 = 3, g0 = 17, R = 153; X = 2 * 1 * 154^2 = 47432.
        let l = upstream(r(2, 3), r(3, 8));
        let z = params(&l, 40, Scheme::Zhang2026).unwrap();
        assert_eq!(z.r_const, Some(153));
        assert_eq!(
            z.u, 16,
            "2^16 = 65536 is the least power of two above 47432"
        );
        assert_eq!(z.v, 1 + 48 + 12);
        // B0 = 1 + 153 (40 + 16 + 5*61 + 16) = 1 + 153 * 377 = 57682; ceil(log2) = 16.
        assert_eq!(z.j, 32);
        assert!(z.exact);
        let k = params(&l, 40, Scheme::Kiltz2026).unwrap();
        assert_eq!(k.u, 16, "ceil(log2 47432) = 16");
        assert_eq!(k.v, 1 + 48 + 16);
        // B0 = 1 + 153 (40 + 16 + 5*65 + 16) = 1 + 153 * 397 = 60742; ceil(log2) = 16.
        assert_eq!(k.j, 32);
    }

    #[test]
    fn truncation_bound_of_the_papers_holds() {
        // With the papers' J, U exp(-pi (2^J - 1) / R) < 2^{-p0} / 16.
        for scheme in [Scheme::Zhang2026, Scheme::Kiltz2026] {
            for (c, xi) in [(r(2, 3), r(3, 8)), (r(4, 9), r(-4, 9))] {
                let l = upstream(c, xi);
                for t in [10u32, 40, 200] {
                    let p = params(&l, t, scheme).unwrap();
                    let rc = p.r_const.unwrap() as f64;
                    let top = p.u as f64
                        - PI * ((2f64.powi(p.j as i32)) - 1.0) / rc / std::f64::consts::LN_2;
                    assert!(
                        top < -(p.p0 as f64) - 4.0,
                        "{scheme:?} t={t}: log2(top) = {top}, -p0-4 = {}",
                        -(p.p0 as f64) - 4.0
                    );
                }
            }
        }
    }

    #[test]
    fn tied_nearest_points_cancel_exactly() {
        // Upstream check_gaussian.py: table(1, 1, 0) has Z = 0 for c = F/2, xi = 1/(2F).
        let l = upstream(r(2, 3), r(3, 8));
        let (v, _) = lattice_sum(&l, 40, Scheme::Zhang2026).unwrap();
        assert!(v.abs() < 1e-14, "{v:?}");
        let (v, _) = lattice_sum(&l, 40, Scheme::Kiltz2026).unwrap();
        assert!(v.abs() < 1e-14, "{v:?}");
    }
}
