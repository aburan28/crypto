//! Baseline-Rho: Coordinate-only Distinguished-Point Pollard rho on `Jac(C_2)(F_p)`
//! supporting both `+-1` negation folding (`sqrt(2)` speedup on general quintics)
//! and `+-zeta_5^k` order-10 automorphism folding (`sqrt(10)` speedup on `y^2 = x^5 + a`).

use std::collections::HashMap;

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{fadd, finv, fmul, fneg, fpow, fsqr, fsub, mix64, OpCount, Rng64};

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered: Option<u64>,
    pub steps: u64,
    pub restarts: u32,
    pub dp_stored: usize,
    pub setup_ops: OpCount,
    pub walk_ops: OpCount,
    pub verify_ops: OpCount,
}

impl RhoResult {
    pub fn total_ops(&self) -> OpCount {
        self.setup_ops + self.walk_ops + self.verify_ops
    }
}

#[inline]
fn hash_divisor(d: &DivisorG2) -> u64 {
    let mut h = d.deg as u64;
    h = mix64(h ^ d.u[0]);
    h = mix64(h ^ d.u[1]);
    h = mix64(h ^ d.v[0]);
    mix64(h ^ d.v[1])
}

/// Canonicalize `w` under `+-1` (`w` vs `-w`), updating `(alpha, beta) mod r`.
#[inline]
fn canonicalize_neg2(
    curve: &CurveG2,
    r: u64,
    w: DivisorG2,
    alpha: u64,
    beta: u64,
    ops: &mut OpCount,
) -> (DivisorG2, u64, u64) {
    let nw = curve.negate(&w, ops);
    if nw < w {
        (nw, fneg(r, alpha, ops), fneg(r, beta, ops))
    } else {
        (w, alpha, beta)
    }
}

/// Canonicalize `w` under `< -1, zeta_5 >` (order 10), updating `(alpha, beta) mod r`.
#[inline]
fn canonicalize_auto10(
    curve: &CurveG2,
    r: u64,
    lambda_powers: &[u64; 5],
    w: DivisorG2,
    alpha: u64,
    beta: u64,
    ops: &mut OpCount,
) -> (DivisorG2, u64, u64) {
    let mut best_div = w;
    let mut best_k = 0usize;
    let mut best_neg = false;

    let nw0 = curve.negate(&w, ops);
    if nw0 < best_div {
        best_div = nw0;
        best_neg = true;
    }

    for k in 1..5 {
        let zk = curve.apply_zeta5(&w, k, ops);
        if zk < best_div {
            best_div = zk;
            best_k = k;
            best_neg = false;
        }
        let nzk = curve.negate(&zk, ops);
        if nzk < best_div {
            best_div = nzk;
            best_k = k;
            best_neg = true;
        }
    }

    let mult = if best_neg {
        fneg(r, lambda_powers[best_k], ops)
    } else {
        lambda_powers[best_k]
    };
    let na = if mult == 1 {
        alpha
    } else {
        fmul(r, alpha, mult, ops)
    };
    let nb = if mult == 1 {
        beta
    } else {
        fmul(r, beta, mult, ops)
    };
    (best_div, na, nb)
}

/// Discover the `zeta_5` eigenvalue `lambda mod r` from coordinates `d1` alone.
fn discover_zeta5_lambda(
    curve: &CurveG2,
    d1: &DivisorG2,
    r: u64,
    ops: &mut OpCount,
) -> Option<[u64; 5]> {
    curve.zeta5_powers?;
    if r <= 5 || r % 5 != 1 {
        return None;
    }
    let target = curve.apply_zeta5(d1, 1, ops);
    let exp = (r - 1) / 5;
    let mut root5 = 1u64;
    for g in 2..r {
        let c = fpow(r, g, exp, ops);
        if c != 1 {
            root5 = c;
            break;
        }
    }
    let mut cand = root5;
    for _ in 1..=4 {
        if curve.cantor_scalar_mul(d1, cand, ops) == target {
            let l2 = fsqr(r, cand, ops);
            let l3 = fmul(r, l2, cand, ops);
            let l4 = fsqr(r, l2, ops);
            return Some([1, cand, l2, l3, l4]);
        }
        cand = fmul(r, cand, root5, ops);
    }
    None
}

/// Run coordinate-only Distinguished-Point Pollard rho using Cantor Jacobian arithmetic.
pub fn solve_pollard_rho(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    use_zeta5: bool,
) -> RhoResult {
    let mut res = RhoResult {
        recovered: None,
        steps: 0,
        restarts: 0,
        dp_stored: 0,
        setup_ops: OpCount::ZERO,
        walk_ops: OpCount::ZERO,
        verify_ops: OpCount::ZERO,
    };

    if r < 2
        || d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut res.setup_ops)
        || !curve.is_valid_divisor(d2, &mut res.setup_ops)
    {
        return res;
    }
    if !curve
        .cantor_scalar_mul(d1, r, &mut res.setup_ops)
        .is_identity()
        || !curve
            .cantor_scalar_mul(d2, r, &mut res.setup_ops)
            .is_identity()
    {
        return res;
    }
    if d2.is_identity() {
        res.recovered = Some(0);
        return res;
    }
    if d1 == d2 {
        let chk = curve.cantor_scalar_mul(d1, 1, &mut res.verify_ops);
        if &chk == d2 {
            res.recovered = Some(1);
        }
        return res;
    }

    let lambda_powers = if use_zeta5 {
        discover_zeta5_lambda(curve, d1, r, &mut res.setup_ops)
    } else {
        None
    };

    let mut rng = Rng64::new(seed ^ 0x7F4A_7C15_9E37_79B9);
    const NUM_JUMPS: usize = 32;
    let mut jump_divs = Vec::with_capacity(NUM_JUMPS);
    let mut jump_a = [0u64; NUM_JUMPS];
    let mut jump_b = [0u64; NUM_JUMPS];
    for j in 0..NUM_JUMPS {
        let aj = 1 + rng.gen_range(r - 1);
        let bj = 1 + rng.gen_range(r - 1);
        let da = curve.cantor_scalar_mul(d1, aj, &mut res.setup_ops);
        let db = curve.cantor_scalar_mul(d2, bj, &mut res.setup_ops);
        let dj = curve.cantor_add(&da, &db, &mut res.setup_ops);
        if dj.is_identity() {
            jump_divs.push(*d1);
            jump_a[j] = 1;
            jump_b[j] = 0;
        } else {
            jump_divs.push(dj);
            jump_a[j] = aj;
            jump_b[j] = bj;
        }
    }

    // Choose DP mask ~ r^{1/4} capped at [2..=6] bits so DP overhead is <2% of walk length.
    let r_bits = 64 - r.leading_zeros();
    let dp_bits = (r_bits / 5).clamp(2, 5);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut dp_table: HashMap<DivisorG2, (u64, u64)> = HashMap::new();
    let max_steps = ((r as f64).sqrt() as u64).saturating_mul(24).max(2048);

    while res.steps < max_steps && res.restarts < 32 {
        let a0 = rng.gen_range(r);
        let b0 = rng.gen_range(r);
        let da = curve.cantor_scalar_mul(d1, a0, &mut res.walk_ops);
        let db = curve.cantor_scalar_mul(d2, b0, &mut res.walk_ops);
        let raw0 = curve.cantor_add(&da, &db, &mut res.walk_ops);

        let (mut w, mut alpha, mut beta) = if let Some(ref lp) = lambda_powers {
            canonicalize_auto10(curve, r, lp, raw0, a0, b0, &mut res.walk_ops)
        } else {
            canonicalize_neg2(curve, r, raw0, a0, b0, &mut res.walk_ops)
        };

        let mut tort_w = w;
        let mut tort_a = alpha;
        let mut tort_b = beta;
        let mut power = 1u64;
        let mut lam = 0u64;

        loop {
            if res.steps >= max_steps {
                break;
            }
            let h = hash_divisor(&w);
            if (h & dp_mask) == 0 {
                if let Some(&(old_a, old_b)) = dp_table.get(&w) {
                    if beta != old_b {
                        let num = fsub(r, old_a, alpha, &mut res.walk_ops);
                        let den = fsub(r, beta, old_b, &mut res.walk_ops);
                        let d_hat =
                            fmul(r, num, finv(r, den, &mut res.walk_ops), &mut res.walk_ops);
                        let chk = curve.cantor_scalar_mul(d1, d_hat, &mut res.verify_ops);
                        res.dp_stored = dp_table.len();
                        if &chk == d2 {
                            res.recovered = Some(d_hat);
                            return res;
                        } else {
                            // Non-cyclic subgroup mismatch: target not in <d1>.
                            return res;
                        }
                    } else {
                        res.restarts += 1;
                        break;
                    }
                } else {
                    dp_table.insert(w, (alpha, beta));
                }
            }

            let idx = (h as usize) & (NUM_JUMPS - 1);
            let next_raw = curve.cantor_add(&w, &jump_divs[idx], &mut res.walk_ops);
            let next_a = fadd(r, alpha, jump_a[idx], &mut res.walk_ops);
            let next_b = fadd(r, beta, jump_b[idx], &mut res.walk_ops);
            res.steps += 1;

            let (nw, na, nb) = if let Some(ref lp) = lambda_powers {
                canonicalize_auto10(curve, r, lp, next_raw, next_a, next_b, &mut res.walk_ops)
            } else {
                canonicalize_neg2(curve, r, next_raw, next_a, next_b, &mut res.walk_ops)
            };
            w = nw;
            alpha = na;
            beta = nb;

            // Brent O(1)-memory guard against short non-DP cycles:
            if w == tort_w {
                if beta != tort_b {
                    let num = fsub(r, tort_a, alpha, &mut res.walk_ops);
                    let den = fsub(r, beta, tort_b, &mut res.walk_ops);
                    let d_hat = fmul(r, num, finv(r, den, &mut res.walk_ops), &mut res.walk_ops);
                    let chk = curve.cantor_scalar_mul(d1, d_hat, &mut res.verify_ops);
                    res.dp_stored = dp_table.len();
                    if &chk == d2 {
                        res.recovered = Some(d_hat);
                        return res;
                    } else {
                        return res;
                    }
                } else {
                    res.restarts += 1;
                    break;
                }
            }
            lam += 1;
            if lam == power {
                tort_w = w;
                tort_a = alpha;
                tort_b = beta;
                power <<= 1;
                lam = 0;
            }
        }
    }

    res.dp_stored = dp_table.len();
    res
}
