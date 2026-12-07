//! Genus-2 Mumford divisor point-splitting oracles:
//! - `Baseline`: Pellet pseudo-remainder character + Frobenius `x^p mod u` + Cantor-Zassenhaus.
//! - `Lead G2-L1 (Table)`: Direct Vieta discriminant `Delta = u_1^2 - 4*u_0` + table character/sqrt.
//! - `Lead G2-L1 (Alg)`: Space-`O(1)` Vieta discriminant + scalar Legendre + Tonelli-Shanks.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    fadd, fdbl, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64, TonelliShanks,
};

/// Split support of a non-identity reduced genus-2 divisor: 1 or 2 affine points `(x, y)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitPoints {
    pub count: u8,
    pub pts: [(u64, u64); 2],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    BaselinePelletFrobCz,
    VietaTable,
    VietaAlgebraic,
}

impl SplitMode {
    pub const fn name(self) -> &'static str {
        match self {
            Self::BaselinePelletFrobCz => "baseline_pellet_frob_cz",
            Self::VietaTable => "g2_l1_vieta_table",
            Self::VietaAlgebraic => "g2_l1_vieta_algebraic",
        }
    }
}

/// Pellet-Stickelberger pseudo-remainder discriminant character on `u(x) = x^2 + u1*x + u0`.
/// Mirrors `genus_ladder::disc_character` at degree 2.
pub fn pellet_disc_character_deg2(p: u64, u0: u64, u1: u64, chi: &[i8], ops: &mut OpCount) -> i8 {
    // u(x) = x^2 + u1*x + u0, u'(x) = 2*x + u1
    let b1 = fdbl(p, 1, ops);
    let b0 = u1;
    let mut sign: i8 = chi[(p - 1) as usize]; // (-1)^{2*1/2} = -1
                                              // Pseudo-remainder of a = [u0, u1, 1] by b = [b0, b1] (delta = 2 steps):
                                              // Step 0 (top = 2): r <- b1*[u0, u1] - 1*[0, b0] = [b1*u0, b1*u1 - b0]
    let mut r0 = fmul(p, u0, b1, ops);
    let r1 = fsub(p, fmul(p, u1, b1, ops), b0, ops);
    // Step 1 (top = 1): r <- b1*[r0] - r1*[b0]
    r0 = fsub(p, fmul(p, r0, b1, ops), fmul(p, r1, b0, ops), ops);
    if r0 == 0 {
        return 0;
    }
    // m = 2, nn = 1, dr = 0, delta = 2 => m + dr + delta*nn = 4 (even), m*nn = 2 (even)
    // Next loop: a = [b0, b1] (m = 1), b = [r0] (nn = 0) => m % 2 == 1 => sign * chi[r0]
    sign *= chi[r0 as usize];
    sign
}

/// Residue `[c0, c1]` representing `c1*x + c0` in `F_p[x] / (x^2 + u1*x + u0)`.
#[inline]
fn mod_u2_sqr(p: u64, u0: u64, u1: u64, a: [u64; 2], ops: &mut OpCount) -> [u64; 2] {
    // (a1*x + a0)^2 = a1^2 * x^2 + 2*a0*a1*x + a0^2
    // x^2 == -u1*x - u0 (mod u)
    let a0_sq = fsqr(p, a[0], ops);
    let a1_sq = fsqr(p, a[1], ops);
    let cross = fdbl(p, fmul(p, a[0], a[1], ops), ops);
    let c1 = fsub(p, cross, fmul(p, a1_sq, u1, ops), ops);
    let c0 = fsub(p, a0_sq, fmul(p, a1_sq, u0, ops), ops);
    [c0, c1]
}

#[inline]
fn mod_u2_mul_xpa(
    p: u64,
    u0: u64,
    u1: u64,
    a: [u64; 2],
    shift: u64,
    ops: &mut OpCount,
) -> [u64; 2] {
    // (a1*x + a0)*(x + shift) = a1*x^2 + (a0 + a1*shift)*x + a0*shift
    let top_u1 = fmul(p, a[1], u1, ops);
    let top_u0 = fmul(p, a[1], u0, ops);
    if shift == 0 {
        let c1 = fsub(p, a[0], top_u1, ops);
        let c0 = fneg(p, top_u0, ops);
        [c0, c1]
    } else {
        let c1 = fsub(
            p,
            fadd(p, a[0], fmul(p, a[1], shift, ops), ops),
            top_u1,
            ops,
        );
        let c0 = fsub(p, fmul(p, a[0], shift, ops), top_u0, ops);
        [c0, c1]
    }
}

fn pow_xpa_mod_u2(p: u64, u0: u64, u1: u64, shift: u64, exp: u64, ops: &mut OpCount) -> [u64; 2] {
    let mut res = [shift, 1u64];
    let bits = 64 - exp.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        res = mod_u2_sqr(p, u0, u1, res, ops);
        if ((exp >> i) & 1) == 1 {
            res = mod_u2_mul_xpa(p, u0, u1, res, shift, ops);
        }
    }
    res
}

/// Baseline Frobenius test `x^p == x (mod u(x))` for degree-2 `u(x) = x^2 + u1*x + u0`.
pub fn frobenius_splits_deg2(p: u64, u0: u64, u1: u64, ops: &mut OpCount) -> bool {
    let xp = pow_xpa_mod_u2(p, u0, u1, 0, p, ops);
    xp[0] == 0 && xp[1] == 1
}

/// Baseline probabilistic Cantor-Zassenhaus root extraction for split squarefree `x^2 + u1*x + u0`.
pub fn cz_roots_deg2(
    p: u64,
    u0: u64,
    u1: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<[u64; 2]> {
    let exp = (p - 1) / 2;
    for _ in 0..64 {
        let shift = rng.gen_range(p);
        let h = pow_xpa_mod_u2(p, u0, u1, shift, exp, ops);
        // h(x) - 1 = h1*x + (h0 - 1)
        let h1 = h[1];
        let h0 = fsub(p, h[0], 1, ops);
        if h1 == 0 {
            continue;
        }
        // Monic linear candidate g(x) = x + h0 * h1^{-1}: check if u(-g0) == 0 via remainder.
        let inv_h1 = finv(p, h1, ops);
        let g0 = fmul(p, h0, inv_h1, ops);
        let r1 = fneg(p, g0, ops);
        // Remainder of x^2 + u1*x + u0 mod (x - r1) is r1^2 + u1*r1 + u0:
        let rem = fadd(
            p,
            fadd(p, fsqr(p, r1, ops), fmul(p, u1, r1, ops), ops),
            u0,
            ops,
        );
        if rem == 0 {
            let r2 = fsub(p, fneg(p, u1, ops), r1, ops);
            if r1 == r2 {
                return None;
            }
            return Some(if r1 <= r2 { [r1, r2] } else { [r2, r1] });
        }
    }
    None
}

/// Baseline point splitter: Pellet prefilter + Frobenius `x^p mod u` + Cantor-Zassenhaus.
pub fn split_divisor_baseline(
    p: u64,
    d: &DivisorG2,
    tables: &FieldTables,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<SplitPoints> {
    match d.deg {
        0 => None,
        1 => {
            let x = fneg(p, d.u[0], ops);
            Some(SplitPoints {
                count: 1,
                pts: [(x, d.v[0]), (0, 0)],
            })
        }
        2 => {
            let (u0, u1) = (d.u[0], d.u[1]);
            if pellet_disc_character_deg2(p, u0, u1, &tables.chi, ops) != 1 {
                return None;
            }
            if !frobenius_splits_deg2(p, u0, u1, ops) {
                return None;
            }
            let [r1, r2] = cz_roots_deg2(p, u0, u1, rng, ops)?;
            let y1 = fadd(p, fmul(p, d.v[1], r1, ops), d.v[0], ops);
            let y2 = fadd(p, fmul(p, d.v[1], r2, ops), d.v[0], ops);
            Some(SplitPoints {
                count: 2,
                pts: [(r1, y1), (r2, y2)],
            })
        }
        _ => None,
    }
}

/// Lead G2-L1 (Table): Zero-Frobenius Quadratic Vieta Discriminant Point Splitting.
///
/// Computes `Delta = u_1^2 - 4*u_0` (`1 fsqr + 3 fadd`), tests quadratic character via
/// `tables.chi[Delta]`, and extracts `(-u_1 +- sqrt(Delta))/2` + Vieta complement `-u_1 - r_1`.
pub fn split_divisor_vieta_table(
    p: u64,
    d: &DivisorG2,
    tables: &FieldTables,
    include_double_roots: bool,
    ops: &mut OpCount,
) -> Option<SplitPoints> {
    match d.deg {
        0 => None,
        1 => {
            let x = fneg(p, d.u[0], ops);
            Some(SplitPoints {
                count: 1,
                pts: [(x, d.v[0]), (0, 0)],
            })
        }
        2 => {
            let (u0, u1) = (d.u[0], d.u[1]);
            let u1_sq = fsqr(p, u1, ops);
            let four_u0 = fdbl(p, fdbl(p, u0, ops), ops);
            let delta = fsub(p, u1_sq, four_u0, ops);
            let chi = tables.chi[delta as usize];
            if chi < 0 {
                return None;
            }
            if chi == 0 {
                if !include_double_roots {
                    return None;
                }
                let r1 = fmul(p, fneg(p, u1, ops), tables.inv2, ops);
                let y1 = fadd(p, fmul(p, d.v[1], r1, ops), d.v[0], ops);
                return Some(SplitPoints {
                    count: 2,
                    pts: [(r1, y1), (r1, y1)],
                });
            }
            let s = tables.sqrt_tab[delta as usize] as u64;
            let neg_u1 = fneg(p, u1, ops);
            let r1 = fmul(p, fadd(p, neg_u1, s, ops), tables.inv2, ops);
            let r2 = fsub(p, neg_u1, r1, ops);
            let (a, b) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
            let ya = fadd(p, fmul(p, d.v[1], a, ops), d.v[0], ops);
            let yb = fadd(p, fmul(p, d.v[1], b, ops), d.v[0], ops);
            Some(SplitPoints {
                count: 2,
                pts: [(a, ya), (b, yb)],
            })
        }
        _ => None,
    }
}

/// Lead G2-L1 (Algebraic `O(1)`-memory): Direct Vieta discriminant + scalar Legendre + Tonelli-Shanks.
pub fn split_divisor_vieta_algebraic(
    p: u64,
    d: &DivisorG2,
    ts: &TonelliShanks,
    include_double_roots: bool,
    ops: &mut OpCount,
) -> Option<SplitPoints> {
    match d.deg {
        0 => None,
        1 => {
            let x = fneg(p, d.u[0], ops);
            Some(SplitPoints {
                count: 1,
                pts: [(x, d.v[0]), (0, 0)],
            })
        }
        2 => {
            let (u0, u1) = (d.u[0], d.u[1]);
            let u1_sq = fsqr(p, u1, ops);
            let four_u0 = fdbl(p, fdbl(p, u0, ops), ops);
            let delta = fsub(p, u1_sq, four_u0, ops);
            if delta == 0 {
                if !include_double_roots {
                    return None;
                }
                let r1 = fmul(p, fneg(p, u1, ops), ts.inv2, ops);
                let y1 = fadd(p, fmul(p, d.v[1], r1, ops), d.v[0], ops);
                return Some(SplitPoints {
                    count: 2,
                    pts: [(r1, y1), (r1, y1)],
                });
            }
            if ts.legendre(delta, ops) != 1 {
                return None;
            }
            let s = ts.sqrt_known_square(delta, ops);
            let neg_u1 = fneg(p, u1, ops);
            let r1 = fmul(p, fadd(p, neg_u1, s, ops), ts.inv2, ops);
            let r2 = fsub(p, neg_u1, r1, ops);
            let (a, b) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
            let ya = fadd(p, fmul(p, d.v[1], a, ops), d.v[0], ops);
            let yb = fadd(p, fmul(p, d.v[1], b, ops), d.v[0], ops);
            Some(SplitPoints {
                count: 2,
                pts: [(a, ya), (b, yb)],
            })
        }
        _ => None,
    }
}

#[derive(Clone, Debug)]
pub struct SplitMicrobenchRow {
    pub p: u64,
    pub candidates: u64,
    pub splits_squarefree: u64,
    pub baseline_ops: OpCount,
    pub vieta_table_ops: OpCount,
    pub vieta_alg_ops: OpCount,
}

/// Head-to-head microbenchmark of `Baseline (Pellet + x^p mod u + CZ)` vs `G2-L1 Vieta`
/// on `num_candidates` pseudo-random Jacobian walk divisors on `curve`.
pub fn benchmark_point_splitting(
    curve: &CurveG2,
    d_step: &DivisorG2,
    num_candidates: usize,
    seed: u64,
) -> SplitMicrobenchRow {
    let p = curve.p;
    let mut setup_ops = OpCount::ZERO;
    let tables = FieldTables::new_counted(p, &mut setup_ops);
    let mut ts_setup_ops = OpCount::ZERO;
    let ts = TonelliShanks::new_counted(p, &mut ts_setup_ops);
    let _ = ts_setup_ops;

    let mut walk_ops = OpCount::ZERO;
    let mut cur = *d_step;
    let mut cands = Vec::with_capacity(num_candidates);
    for _ in 0..num_candidates {
        cur = curve.harley_add(&cur, d_step, &mut walk_ops);
        if cur.is_identity() {
            cur = *d_step;
        }
        cands.push(cur);
    }

    let mut rng_base = Rng64::new(seed ^ 0x1111_2222_3333_4444);
    let mut baseline_ops = OpCount::ZERO;
    let mut vieta_table_ops = OpCount::ZERO;
    let mut vieta_alg_ops = OpCount::ZERO;
    let mut splits_sqf = 0u64;

    for d in &cands {
        let r_base = split_divisor_baseline(p, d, &tables, &mut rng_base, &mut baseline_ops);
        let r_vt = split_divisor_vieta_table(p, d, &tables, false, &mut vieta_table_ops);
        let r_va = split_divisor_vieta_algebraic(p, d, &ts, false, &mut vieta_alg_ops);
        assert_eq!(
            r_base, r_vt,
            "G2-L1 Vieta-Table must match Baseline splitting identically"
        );
        assert_eq!(
            r_base, r_va,
            "G2-L1 Vieta-Alg must match Baseline splitting identically"
        );
        if r_base.is_some() {
            splits_sqf += 1;
        }
    }

    SplitMicrobenchRow {
        p,
        candidates: num_candidates as u64,
        splits_squarefree: splits_sqf,
        baseline_ops,
        vieta_table_ops,
        vieta_alg_ops,
    }
}
