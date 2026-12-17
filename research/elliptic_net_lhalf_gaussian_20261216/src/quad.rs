//! Quadratic phases: the parent sum rebuilt from a single Gram column.
//!
//! [`theta`] computes
//!
//! ```text
//! sum_{z in Z^s} exp(-pi ||z - a||_A^2) e(Q(z))
//! ```
//!
//! as in Appendix A of Zhang (2026) and Appendix G of Kiltz (2026): split
//! `z = 2x + eps`; form the Gram entries `S_eps conj(S_eta)` of the child sums
//! by Poisson summation, each an average over `rho in {0,1}^s` of one
//! linear-phase sum [`lattice_sum`] in rank `2s`; recurse into the single
//! child of largest diagonal entry; divide its column by that child.
//!
//! All child data (centers, linear terms, constants, the Poisson coset) is
//! exact. The sums are `f64`.

#![allow(clippy::needless_range_loop)]

use crate::error::{Error, Res};
use crate::linalg::Mat;
use crate::linear::{gauss, lattice_sum, phase, Lattice, Report, Scheme, C};
use crate::rat::{dot, Rat};

/// `Q(z) = z^t C z + l^t z + k` with `C = C^t`.
#[derive(Clone, Debug)]
pub struct Quad {
    pub c: Mat,
    pub l: Vec<Rat>,
    pub k: Rat,
}

impl Quad {
    pub fn new(c: Mat, l: Vec<Rat>, k: Rat) -> Res<Quad> {
        if c.r != l.len() || !c.is_symmetric() {
            return Err(Error::new(
                "Quad::new: C must be symmetric of the size of l",
            ));
        }
        Ok(Quad { c, l, k })
    }

    pub fn eval(&self, z: &[Rat]) -> Rat {
        self.c.quad(z).add(dot(&self.l, z)).add(self.k)
    }
}

#[derive(Clone, Debug)]
struct Child {
    /// `a_eps = (a - eps) / 2`.
    a: Vec<Rat>,
    /// `b_eps = 4 C eps + 2 l`.
    b: Vec<Rat>,
    /// `c_eps = eps^t C eps + l^t eps + k`.
    k: Rat,
}

#[derive(Clone, Debug)]
struct Node {
    /// `A`, symmetric positive definite.
    a: Mat,
    center: Vec<Rat>,
    q: Quad,
}

#[derive(Clone, Debug, Default)]
pub struct QuadReport {
    /// `s`.
    pub s: usize,
    /// The least `h` with `2^h >= ||A0^{-1}||_inf` (largest absolute row sum).
    pub h: u32,
    /// The depth at which the stopping rule applied.
    pub depth: u32,
    /// Levels that formed a Gram matrix.
    pub levels: u32,
    /// Levels that returned zero because the largest diagonal entry was at most `4 tau^2`.
    pub zero_returns: u32,
    /// The linear-phase work underneath.
    pub lattice: Report,
}

fn add_reports(acc: &mut Report, r: &Report) {
    acc.cosets += r.cosets;
    acc.closest_examined += r.closest_examined;
    acc.levels += r.levels;
    acc.doubling_steps += r.doubling_steps;
    acc.exp_evals += r.exp_evals;
    acc.phase_evals += r.phase_evals;
}

fn children(node: &Node) -> Vec<Child> {
    let s = node.center.len();
    let c4 = node.q.c.scale(Rat::int(4));
    (0..1usize << s)
        .map(|e| {
            let eps: Vec<Rat> = (0..s).map(|i| Rat::int(((e >> i) & 1) as i128)).collect();
            let c4e = c4.mul_vec(&eps);
            Child {
                a: (0..s)
                    .map(|i| node.center[i].sub(eps[i]).mul(Rat::half()))
                    .collect(),
                b: (0..s)
                    .map(|i| c4e[i].add(node.q.l[i].mul(Rat::int(2))))
                    .collect(),
                k: node.q.c.quad(&eps).add(dot(&node.q.l, &eps)).add(node.q.k),
            }
        })
        .collect()
}

fn gram_entry(
    node: &Node,
    e: usize,
    eta: usize,
    ch: &[Child],
    t: u32,
    scheme: Scheme,
) -> Res<(C, Report)> {
    let s = node.center.len();
    let b = node.a.scale(Rat::int(2));
    let d = node.q.c.scale(Rat::int(4));
    let ap: Vec<Rat> = (0..s).map(|i| ch[e].a[i].add(ch[eta].a[i])).collect();
    let bp: Vec<Rat> = (0..s).map(|i| ch[e].a[i].sub(ch[eta].a[i])).collect();
    let cp = ch[e].k.sub(ch[eta].k);
    let det_b = b.det().to_f64();
    let j0 = 1usize << s;
    let mut acc = C::ZERO;
    let mut rep = Report::default();
    for rho in 0..j0 {
        let rv: Vec<Rat> = (0..s).map(|i| Rat::int(((rho >> i) & 1) as i128)).collect();
        let f: Vec<Rat> = (0..s)
            .map(|i| ch[e].b[i].sub(ch[eta].b[i]).add(rv[i]).mul(Rat::half()))
            .collect();
        let g: Vec<Rat> = (0..s)
            .map(|i| ch[e].b[i].add(ch[eta].b[i]).sub(rv[i]).mul(Rat::half()))
            .collect();
        let xi: Vec<Rat> = f
            .iter()
            .copied()
            .chain(bp.iter().map(|x| x.neg()))
            .collect();
        let s1: Vec<Rat> = ap.iter().map(|x| x.neg()).collect();
        let s2: Vec<Rat> = g.iter().map(|x| x.neg()).collect();
        let lat = Lattice::poisson(b.clone(), d.clone(), s1, s2, xi)?;
        let (tv, r) = lattice_sum(&lat, t, scheme)?;
        add_reports(&mut rep, &r);
        // D0 = e(c' + f^t a') / sqrt(det B).
        let d0 = phase(cp.add(dot(&f, &ap))).scale(1.0 / det_b.sqrt());
        acc = acc.add(tv.mul(d0));
    }
    Ok((acc.scale(1.0 / j0 as f64), rep))
}

/// The whole Gram matrix `S_eps conj(S_eta)` of the children of `(A, a, Q)`,
/// by Poisson summation. The algorithm needs only its diagonal and one column;
/// the full matrix is exposed so that tests can check every entry.
pub fn gram_matrix(
    a: &Mat,
    center: &[Rat],
    q: &Quad,
    t: u32,
    scheme: Scheme,
) -> Res<(Vec<Vec<C>>, Report)> {
    let node = Node {
        a: a.clone(),
        center: center.to_vec(),
        q: q.clone(),
    };
    let ch = children(&node);
    let j0 = 1usize << center.len();
    let mut out = vec![vec![C::ZERO; j0]; j0];
    let mut rep = Report::default();
    for e in 0..j0 {
        for eta in 0..j0 {
            let (v, r) = gram_entry(&node, e, eta, &ch, t, scheme)?;
            add_reports(&mut rep, &r);
            out[e][eta] = v;
        }
    }
    Ok((out, rep))
}

struct Ctx {
    p: u32,
    h: u32,
    s: usize,
    /// The target passed to each linear-phase sum. It fixes their `J`; in the
    /// papers it is `p_G + u + V + 12` bits, which only matters for the
    /// error budget, not for the structure.
    t: u32,
    scheme: Scheme,
}

/// `2^{2k - h} >= 64 (s + m + 1)^2`: the stopping rule.
fn stopping(k: u32, m: u32, h: u32, s: usize) -> bool {
    if 2 * k < h {
        return false;
    }
    let e = 2 * k - h;
    let sm = s as u128 + m as u128 + 1;
    let need = 64u128 * sm.saturating_mul(sm);
    if e >= 127 {
        return need < (1u128 << 127);
    }
    (1u128 << e) >= need
}

const MAX_DEPTH: u32 = 512;

fn rec(node: &Node, k: u32, ctx: &Ctx, rep: &mut QuadReport) -> Res<C> {
    let s = ctx.s;
    if k > MAX_DEPTH {
        return Err(Error::new(format!("theta: depth {k} exceeds {MAX_DEPTH}")));
    }
    let m = ctx.p + (s as u32 + 6) * k;
    rep.depth = rep.depth.max(k);
    if s == 0 || stopping(k, m, ctx.h, s) {
        // The nearest integer vector, ties resolved upward.
        let zs: Vec<Rat> = node.center.iter().map(|c| Rat::int(c.round())).collect();
        let dz: Vec<Rat> = (0..s).map(|i| zs[i].sub(node.center[i])).collect();
        let v = phase(node.q.eval(&zs)).scale(gauss(node.a.quad(&dz).to_f64()));
        return if v.is_finite() {
            Ok(v)
        } else {
            Err(Error::new(format!(
                "theta: the retained term is not finite at depth {k}"
            )))
        };
    }
    let ch = children(node);
    let j0 = 1usize << s;
    let mut diag = vec![C::ZERO; j0];
    for e in 0..j0 {
        let (v, r) = gram_entry(node, e, e, &ch, ctx.t, ctx.scheme)?;
        add_reports(&mut rep.lattice, &r);
        diag[e] = v;
    }
    let mut star = 0;
    for e in 1..j0 {
        if diag[e].re > diag[star].re {
            star = e;
        }
    }
    // delta = 2^{-m}, tau = delta / (16 J0): if the largest diagonal entry is
    // at most 4 tau^2, every child has magnitude below 3 tau and zero is exact.
    let tau2 = 2f64.powi(-(2 * m as i32)) / (256.0 * (j0 as f64).powi(2));
    if diag[star].re <= 4.0 * tau2 {
        rep.zero_returns += 1;
        return Ok(C::ZERO);
    }
    let mut col = vec![C::ZERO; j0];
    col[star] = diag[star];
    for eta in 0..j0 {
        if eta != star {
            // G[eta][star] = S_eta conj(S_star): the column of index star.
            let (v, r) = gram_entry(node, eta, star, &ch, ctx.t, ctx.scheme)?;
            add_reports(&mut rep.lattice, &r);
            col[eta] = v;
        }
    }
    let child = Node {
        a: node.a.scale(Rat::int(4)),
        center: ch[star].a.clone(),
        q: Quad {
            c: node.q.c.scale(Rat::int(4)),
            l: ch[star].b.clone(),
            k: ch[star].k,
        },
    };
    let s_star = rec(&child, k + 1, ctx, rep)?;
    let den = s_star.conj();
    if !den.is_finite() || den.abs() == 0.0 {
        return Err(Error::new(format!(
            "theta: the selected child sum is {} at depth {k}; f64 cannot carry it \
             (the centers of this instance are not near integers along the path)",
            den.abs()
        )));
    }
    let mut parent = C::ZERO;
    for v in &col {
        parent = parent.add(*v);
    }
    let parent = parent.div(den);
    rep.levels += 1;
    if !parent.is_finite() {
        return Err(Error::new(format!(
            "theta: the parent sum is not finite at depth {k}"
        )));
    }
    Ok(parent)
}

/// The quadratic-phase sum, with the papers' stopping rule and single-child
/// recursion. `p` is the requested target `2^{-p}` in the papers' budget.
pub fn theta(a0: &Mat, center: &[Rat], q: &Quad, p: u32, scheme: Scheme) -> Res<(C, QuadReport)> {
    theta_with_t(a0, center, q, p, scheme, 20)
}

/// [`theta`] with the target precision `t` of the inner linear-phase sums
/// chosen by the caller. It changes their `J` only; the exact value of the
/// sum does not depend on it, so the spread over `t` measures the rounding of
/// the inner sums.
pub fn theta_with_t(
    a0: &Mat,
    center: &[Rat],
    q: &Quad,
    p: u32,
    scheme: Scheme,
    t: u32,
) -> Res<(C, QuadReport)> {
    let s = center.len();
    if a0.r != s || q.c.r != s {
        return Err(Error::new("theta: size mismatch"));
    }
    if !a0.is_symmetric() || !a0.is_positive_definite() {
        return Err(Error::new("theta: A0 is not symmetric positive definite"));
    }
    let inv = a0.inv().expect("A0 invertible");
    let row_sum = inv.max_row_sum();
    let mut h = 0u32;
    while Rat::pow2(h) < row_sum {
        h += 1;
    }
    let mut rep = QuadReport {
        s,
        h,
        ..Default::default()
    };
    let node = Node {
        a: a0.clone(),
        center: center.to_vec(),
        q: q.clone(),
    };
    let ctx = Ctx { p, h, s, t, scheme };
    let value = crate::error::guarded("theta", || rec(&node, 0, &ctx, &mut rep))??;
    Ok((value, rep))
}

/// The reference: the truncated sum over `z in [-k, k]^s`.
pub fn theta_direct(a: &Mat, center: &[Rat], q: &Quad, k: i128) -> C {
    let s = center.len();
    let mut acc = C::ZERO;
    let mut z = vec![-k; s];
    loop {
        let zr: Vec<Rat> = z.iter().map(|&t| Rat::int(t)).collect();
        let dz: Vec<Rat> = (0..s).map(|i| zr[i].sub(center[i])).collect();
        acc = acc.add(phase(q.eval(&zr)).scale(gauss(a.quad(&dz).to_f64())));
        let mut i = 0;
        loop {
            if i == s {
                return acc;
            }
            z[i] += 1;
            if z[i] <= k {
                break;
            }
            z[i] = -k;
            i += 1;
        }
    }
}

/// A child sum `S_eps` by direct truncation, for tests of the Gram entries.
pub fn child_direct(a: &Mat, center: &[Rat], q: &Quad, eps: &[i128], k: i128) -> C {
    let s = center.len();
    let a4 = a.scale(Rat::int(4));
    let ce: Vec<Rat> = (0..s)
        .map(|i| center[i].sub(Rat::int(eps[i])).mul(Rat::half()))
        .collect();
    let e: Vec<Rat> = eps.iter().map(|&t| Rat::int(t)).collect();
    let c4 = q.c.scale(Rat::int(4));
    let c4e = c4.mul_vec(&e);
    let lin: Vec<Rat> = (0..s)
        .map(|i| c4e[i].add(q.l[i].mul(Rat::int(2))))
        .collect();
    let konst = q.c.quad(&e).add(dot(&q.l, &e)).add(q.k);
    theta_direct(
        &a4,
        &ce,
        &Quad {
            c: c4,
            l: lin,
            k: konst,
        },
        k,
    )
}
