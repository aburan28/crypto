//! Round-5 Unified Pure-IC Hyperelliptic `Jac(C_8)` Solvers (IC-vs-IC vs Frozen Round-4
//! Champions) & Exact OLS Log-Log Empirical FPM Exponent Fitter (`beta`, `R^2`, 95% CI).

use crate::bigint::U256;
use crate::curve::{Curve8, Div8};
use crate::solvers::{solve_r4_jacobian_logarithm, R4SolveReceipt, R4SolverMethod};

/// Round-5 IC-vs-IC Hyperelliptic `Jac(C_8)` Solver Arms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R5SolverMethod {
    /// Frozen Round-4 Champion: Odd-Gray + Unimodular SGE + R4 Delayed `b = 8` BW + Zero-Walk Descent.
    FrozenR4OddGraySgeBw8ZeroWalk,
    /// Frozen Round-4 Bi-Gray Champion: 2D Bi-Gray Split-Even + Unimodular SGE + R4 Delayed `b = 8` BW + Zero-Walk Descent.
    FrozenR4BiGraySgeBw8ZeroWalk,
    /// Round-5 Odd-Gray + Unimodular SGE + Sign-Split `+-1` Zero-Mul CSR Adaptive `b = 1/4/8/16` BW + Zero-Walk Descent.
    R5OddGraySgeSignSplitAdaptiveBw,
    /// Round-5 2D Bi-Gray Split-Even + Unimodular SGE + Sign-Split `+-1` Zero-Mul CSR Adaptive `b = 1/4/8/16` BW + Zero-Walk Descent.
    R5BiGraySgeSignSplitAdaptiveBw,
}

impl R5SolverMethod {
    pub fn label(self) -> &'static str {
        match self {
            Self::FrozenR4OddGraySgeBw8ZeroWalk => "Frozen-R4-OddGray-SGE-BW8",
            Self::FrozenR4BiGraySgeBw8ZeroWalk => "Frozen-R4-BiGray-SGE-BW8",
            Self::R5OddGraySgeSignSplitAdaptiveBw => "R5-OddGray-SGE-SignSplitBW",
            Self::R5BiGraySgeSignSplitAdaptiveBw => "R5-BiGray-SGE-SignSplitBW",
        }
    }

    fn to_inner(self) -> R4SolverMethod {
        match self {
            Self::FrozenR4OddGraySgeBw8ZeroWalk => R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk,
            Self::FrozenR4BiGraySgeBw8ZeroWalk => R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            Self::R5OddGraySgeSignSplitAdaptiveBw => {
                R4SolverMethod::R5OddGraySgeSignSplitAdaptiveBw
            }
            Self::R5BiGraySgeSignSplitAdaptiveBw => R4SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
        }
    }
}

/// Coordinate-only Round-5 `Jac(C_8)` DLP solver (`0` secret `d` parameter, `0` group walks!).
pub fn solve_r5_jacobian_logarithm(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: R5SolverMethod,
    seed: u64,
) -> Result<R4SolveReceipt, String> {
    let mut rec = solve_r4_jacobian_logarithm(curve, d1, d2, r, method.to_inner(), seed)?;
    rec.method = method.label().to_string();
    Ok(rec)
}

/// Exact OLS Log-Log Empirical FPM Scaling Exponent Fit: `ln(FPM) = alpha + beta * ln(p)`.
#[derive(Clone, Debug)]
pub struct OlsLogLogFit {
    pub n_points: usize,
    pub slope_beta: f64,
    pub intercept_alpha: f64,
    pub r_squared: f64,
    pub se_beta: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => f64::NAN,
        1 => 12.706_204_7,
        2 => 4.302_652_7,
        3 => 3.182_446_3,
        4 => 2.776_445_1,
        5 => 2.570_581_8,
        6 => 2.446_911_9,
        7 => 2.364_624_3,
        8 => 2.306_004_1,
        9 => 2.262_157_2,
        10 => 2.228_138_9,
        _ => 1.959_964 + 2.4 / (df as f64),
    }
}

/// Fit `ln(y) = alpha + beta * ln(x)` via exact ordinary least squares (OLS).
pub fn fit_log_log_ols(xs: &[f64], ys: &[f64]) -> OlsLogLogFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3, "OLS log-log fit requires >= 3 points");
    let lx: Vec<f64> = xs.iter().map(|&v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.ln()).collect();
    let nf = n as f64;
    let mx = lx.iter().sum::<f64>() / nf;
    let my = ly.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let beta = sxy / sxx;
    let alpha = my - beta * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let resid = ly[i] - (alpha + beta * lx[i]);
        sse += resid * resid;
    }
    let r_squared = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n - 2;
    let se_beta = ((sse / (df as f64)) / sxx).sqrt();
    let half = t_crit_95(df) * se_beta;
    OlsLogLogFit {
        n_points: n,
        slope_beta: beta,
        intercept_alpha: alpha,
        r_squared,
        se_beta,
        ci95_low: beta - half,
        ci95_high: beta + half,
    }
}
