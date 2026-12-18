//! Appendix A: the least excess over the minimum against the denominator bound.
//!
//! The linear-phase routine starts its doubling at `tau = 2^J` with the
//! tables initialised by the closest points alone. The paper bounds the
//! omitted mass by `U exp(-pi (2^J - 1) / R)`, because every squared norm lies
//! in `R^{-1} Z`, so every excess over the minimum is at least `1/R`. On a
//! given coset the least excess can be much larger than `1/R`.
//!
//! This module computes the least excess exactly on a box and reports what a
//! start at `tau = 2^{J'}` would omit, where `J'` is the paper's formula with
//! `1/R` replaced by that least excess and `u`, `v` left unchanged. The
//! omitted mass itself is summed directly in `f64`; it is a diagnostic, not a
//! certified bound.

use elliptic_net_lhalf_gaussian::error::{Error, Res};
use elliptic_net_lhalf_gaussian::linalg::Mat;
use elliptic_net_lhalf_gaussian::linear::{params, Lattice, Scheme};
use elliptic_net_lhalf_gaussian::rat::Rat;
use std::cmp::Ordering;

/// A Poisson coset with the blocks that describe it.
pub type Coset = (Lattice, Mat, Mat, Vec<Rat>, Vec<Rat>);

/// The Poisson coset of the upstream quadratic instance at depth `k`:
/// `B = 2 * 4^k * 5/7`, `D = 8/9`, centre `(-1/6, 11/10)`, as in the kernel's
/// own test. Returned with the blocks that `closest_blocks` needs.
pub fn poisson_coset(k: usize) -> Res<Coset> {
    let b = Rat::new(10 * 4i128.pow(k as u32), 7);
    let bm = Mat::from_rows(&[&[b]]);
    let dm = Mat::from_rows(&[&[Rat::new(8, 9)]]);
    let c1 = vec![Rat::new(-1, 6)];
    let c2 = vec![Rat::new(11, 10)];
    let l = Lattice::poisson(
        bm.clone(),
        dm.clone(),
        c1.clone(),
        c2.clone(),
        vec![Rat::half(), Rat::new(-3, 5)],
    )?;
    Ok((l, bm, dm, c1, c2))
}

/// Everything measured on one coset.
#[derive(Clone, Debug)]
pub struct Gap {
    pub scheme: &'static str,
    pub depth: usize,
    pub log2_b: f64,
    pub log2_r: f64,
    pub u: u32,
    pub v: u32,
    pub j: u32,
    pub p0: u32,
    pub minimizers: usize,
    /// The exact minimum and the exact least positive excess on the box.
    pub min: Rat,
    pub gap: Rat,
    /// `log2(least excess * R)`: at least zero when the paper's bound holds.
    pub log2_gap_r: f64,
    /// The paper's `J` with `1/R` replaced by `1 / (least excess)`.
    pub j_gap: u32,
    /// `log2` of `M_tau - (number of minimizers)` at `tau = 2^J` and at `tau = 2^{J'}`.
    pub tail_paper_log2: f64,
    pub tail_gap_log2: f64,
    /// `log2(eta / 16) = -p0 - 4`: what the paper allows the start to omit.
    pub threshold_log2: f64,
    /// `log2` of the tail at `2^{J'}` on a box of twice the radius (a check on the box).
    pub tail_gap_wide_log2: f64,
    /// `log2` of the least excess and of `1 / R`.
    pub log2_gap: f64,
    pub log2_inv_r: f64,
    /// `p0` recomputed with `J'` in place of `J`.
    pub p0_gap: u32,
}

pub fn tail_log2(l: &Lattice, min: &Rat, tau_log: u32, radius: i128) -> f64 {
    let r = l.rank();
    let tau = 2f64.powi(tau_log as i32);
    let mut w = vec![-radius; r];
    let mut xs = Vec::new();
    loop {
        let (q, _) = l.norm2_and_phase(&w);
        let e = q.sub(*min).to_f64();
        if e > 0.0 {
            xs.push(tau * e);
        }
        let mut i = 0;
        loop {
            if i == r {
                break;
            }
            w[i] += 1;
            if w[i] <= radius {
                break;
            }
            w[i] = -radius;
            i += 1;
        }
        if i == r {
            break;
        }
    }
    let least = xs.iter().copied().fold(f64::INFINITY, f64::min);
    if least.is_infinite() {
        return f64::NEG_INFINITY;
    }
    let k = std::f64::consts::PI / std::f64::consts::LN_2;
    let sum: f64 = xs.iter().map(|&x| (-(x - least) * k).exp2()).sum();
    -least * k + sum.log2()
}

/// Measure one coset at target precision `2^{-t}`.
pub fn gap(parts: &Coset, depth: usize, t: u32, scheme: Scheme, radius: i128) -> Res<Gap> {
    let (l, _, _, _, _) = parts;
    let p = params(l, t, scheme)?;
    // Coset `(h, a) = (1, 0)`: the shifted coset `F Z^r + c` that `norm2_and_phase` reads.
    let min = l.minimum(1, 0)?;
    let r = l.rank();

    // The exact least positive excess on the box, and the number of minimizers.
    let mut w = vec![-radius; r];
    let (mut minimizers, mut least) = (0usize, None::<Rat>);
    loop {
        let (q, _) = l.norm2_and_phase(&w);
        let e = q.sub(min);
        if e.cmp_rat(Rat::zero()) == Ordering::Less {
            return Err(Error::new(
                "gap: minimum(1, 0) is not the minimum of the coset",
            ));
        }
        if e.is_zero() {
            minimizers += 1;
        } else if least.is_none_or(|g| e.cmp_rat(g) == Ordering::Less) {
            least = Some(e);
        }
        let mut i = 0;
        loop {
            if i == r {
                break;
            }
            w[i] += 1;
            if w[i] <= radius {
                break;
            }
            w[i] = -radius;
            i += 1;
        }
        if i == r {
            break;
        }
    }
    let gap = least.ok_or_else(|| Error::new("gap: no positive excess on the box"))?;
    let log2_gap_r = p.log2_r - gap.to_f64().log2();

    // The paper's J with 1/R replaced by 1/gap; u and v unchanged.
    let b0 = 1.0 + (1.0 / gap.to_f64()) * (t as f64 + p.u as f64 + 5.0 * p.v as f64 + 16.0);
    let j_gap = (2.0 * b0.log2().ceil()).max(6.0) as u32;

    Ok(Gap {
        scheme: match scheme {
            Scheme::Zhang2026 => "Zhang2026",
            Scheme::Kiltz2026 => "Kiltz2026",
        },
        depth,
        log2_b: (10.0 * 4f64.powi(depth as i32) / 7.0).log2(),
        log2_r: p.log2_r,
        u: p.u,
        v: p.v,
        j: p.j,
        p0: p.p0,
        minimizers,
        min,
        gap,
        log2_gap_r,
        j_gap,
        tail_paper_log2: tail_log2(l, &min, p.j, radius),
        tail_gap_log2: tail_log2(l, &min, j_gap, radius),
        threshold_log2: -(p.p0 as f64) - 4.0,
        tail_gap_wide_log2: tail_log2(l, &min, j_gap, 2 * radius),
        log2_gap: gap.to_f64().log2(),
        log2_inv_r: -p.log2_r,
        p0_gap: t + (j_gap + 5) * p.v,
    })
}
