//! Factor-base construction & Lead G4-L4 `Zeta_9` / `Zeta_3` automorphism-equivariant
//! orbit folding on `C_4: y^2 = x^9 + a` (`p == 1 mod 18`).

use crate::curve::{Curve4, Div4};
use crate::field::{FieldTables, ModR, OpCounter};
use crate::order::primitive_root_prime;

pub const NO_COL: u32 = u32::MAX;

/// Automorphism symmetry data `(zeta in F_p^*, zeta_inv, lambda mod r, ord in {3, 9})`
/// satisfying `phi_zeta(D_1) == [lambda] D_1` on the order-`r` subgroup `<D_1>`.
#[derive(Clone, Copy, Debug)]
pub struct ZetaAutomorphism {
    pub ord: usize,
    pub zeta: u64,
    pub zeta_inv: u64,
    pub lambda: u128,
}

/// Discover and certify the `Zeta_9` (or `Zeta_3`) automorphism eigenvalue `lambda mod r`
/// purely from `(curve, d1, r)` (ZERO secret access!), charging all group/field ops to `setup_ops`.
pub fn discover_zeta_automorphism(
    curve: &Curve4,
    d1: &Div4,
    r: u128,
    setup_ops: &mut OpCounter,
) -> Option<ZetaAutomorphism> {
    curve.cyclic_a?;
    let p = curve.p();
    if p % 18 != 1 || d1.is_identity() {
        return None;
    }
    let g_fp = primitive_root_prime(p);
    let mr = ModR::new(r);

    // Try order 9 first (requires r == 1 mod 9), then order 3 (requires r == 1 mod 3):
    for &ord in &[9usize, 3usize] {
        let ord_u128 = ord as u128;
        if !(r - 1).is_multiple_of(ord_u128) {
            continue;
        }
        let zeta = curve.fp.pow(g_fp, (p - 1) / (ord as u64), setup_ops);
        let zeta_inv = curve.fp.inv(zeta, setup_ops);
        let d1_img = curve.apply_zeta(d1, zeta, zeta_inv, setup_ops);
        if d1_img == *d1 {
            continue;
        }

        // Find an element of exact order `ord` in (Z/rZ)^*:
        let exp_r = (r - 1) / ord_u128;
        let exp_sub = (r - 1) / 3;
        let mut g_ord = 1u128;
        for base in 2u128..200u128 {
            if base >= r {
                break;
            }
            if mr.pow(base, exp_sub, setup_ops) != 1 {
                g_ord = mr.pow(base, exp_r, setup_ops);
                break;
            }
        }
        if g_ord == 1 {
            continue;
        }

        let mut cand = 1u128;
        for k in 1..ord {
            cand = mr.mul(cand, g_ord, setup_ops);
            if ord == 9 && k % 3 == 0 {
                continue;
            }
            if curve.scalar_mul(d1, cand, setup_ops) == d1_img {
                return Some(ZetaAutomorphism {
                    ord,
                    zeta,
                    zeta_inv,
                    lambda: cand,
                });
            }
        }
    }
    None
}

/// One rational degree-1 curve place `(x, y_can)` (`1 <= y_can <= (p-1)/2`) available for sieving.
#[derive(Clone, Copy, Debug)]
pub struct SievePlace {
    pub x: u32,
    pub y_can: u32,
    pub col: u32,
    pub weight: u128,
}

/// Degree-1 factor base over `F_p`, supporting:
/// - Full unfolded (`nb = all`)
/// - Reduced `2LP` unfolded (`nb = ceil(c * p^{3/4})`)
/// - Lead G4-L4 `Zeta_9` / `Zeta_3` orbit-folded (`nb_cols` shrunk by `9x` / `3x`!)
#[derive(Clone, Debug)]
pub struct FactorBase {
    pub p: u64,
    pub r: u128,
    pub n_cols: usize,
    pub fold_order: usize,
    /// Lookup by abscissa `x in 0..p`: column index or `NO_COL`.
    pub col_of_x: Vec<u32>,
    /// Lookup by abscissa `x in 0..p`: canonical `y_can in 1..=(p-1)/2` (`0` if `y=0` or QNR).
    pub y_can_of_x: Vec<u32>,
    /// Lookup by abscissa `x in 0..p`: `lambda^k mod r` (`1` when unfolded).
    pub weight_of_x: Vec<u128>,
    /// Lookup by abscissa `x in 0..p`: true if `[P_x - inf]` projects to `0 mod r` (2-torsion or fixed `x=0` under `zeta`).
    pub zero_log_x: Vec<bool>,
    /// For folded LPs: canonical orbit representative `x_rep` and `lambda^k mod r` for any rational `x` outside `FB`.
    pub lp_rep_of_x: Vec<u32>,
    /// All rational places mapped into `0..n_cols` (used by the quintic-residual sieve!).
    pub sieve_places: Vec<SievePlace>,
}

impl FactorBase {
    /// GTTD `2LP` target factor-base size `ceil(c * p^{3/4})` at `g = 4`.
    pub fn gttd_nb_g4(p: u64, c_base: f64) -> usize {
        ((c_base * (p as f64).powf(0.75)).ceil() as usize).max(12)
    }

    pub fn build(
        curve: &Curve4,
        tables: &FieldTables,
        r: u128,
        max_cols: Option<usize>,
        auto: Option<ZetaAutomorphism>,
        setup_ops: &mut OpCounter,
    ) -> Self {
        let p = curve.p();
        let n_p = p as usize;
        let mr = ModR::new(r);

        let mut col_of_x = vec![NO_COL; n_p];
        let mut y_can_of_x = vec![0u32; n_p];
        let mut weight_of_x = vec![1u128; n_p];
        let mut zero_log_x = vec![false; n_p];
        let mut lp_rep_of_x: Vec<u32> = (0..p as u32).collect();
        let mut sieve_places = Vec::new();

        // Enumerate rational curve abscissae x in 0..p:
        for x in 0..p {
            let y2 = curve.f.eval(x, &curve.fp, setup_ops);
            match tables.chi[y2 as usize] {
                0 => {
                    zero_log_x[x as usize] = true; // 2-torsion point (x, 0) has order 2 => 0 mod odd r
                }
                1 => {
                    y_can_of_x[x as usize] = tables.sqrt[y2 as usize];
                }
                _ => {}
            }
        }

        if let Some(za) = auto {
            // x = 0 is fixed by phi_zeta; since lambda != 1 mod r, (1 - lambda) * log(P_0) == 0 => log(P_0) == 0 mod r!
            if y_can_of_x[0] != 0 {
                zero_log_x[0] = true;
            }
            let mut visited = vec![false; n_p];
            visited[0] = true;
            let mut n_cols = 0usize;
            let cap = max_cols.unwrap_or(usize::MAX);

            for x0 in 1..p {
                if visited[x0 as usize] || y_can_of_x[x0 as usize] == 0 {
                    continue;
                }
                // Build the full <zeta>-orbit starting from minimum element x0:
                // Since we iterate x0 from 1..p in ascending order, the first unvisited element of an orbit IS its minimum!
                let mut xs = Vec::with_capacity(za.ord);
                let mut x_cur = x0;
                let mut lam_cur = 1u128;
                for k in 0..za.ord {
                    visited[x_cur as usize] = true;
                    lp_rep_of_x[x_cur as usize] = x0 as u32;
                    weight_of_x[x_cur as usize] = lam_cur;
                    xs.push((x_cur, lam_cur));
                    if k + 1 < za.ord {
                        x_cur = curve.fp.mul(x_cur, za.zeta, setup_ops);
                        lam_cur = mr.mul(lam_cur, za.lambda, setup_ops);
                    }
                }

                if n_cols < cap {
                    let col = n_cols as u32;
                    n_cols += 1;
                    let yc = y_can_of_x[x0 as usize];
                    for &(xk, wk) in &xs {
                        col_of_x[xk as usize] = col;
                        sieve_places.push(SievePlace {
                            x: xk as u32,
                            y_can: yc,
                            col,
                            weight: wk,
                        });
                    }
                }
            }

            Self {
                p,
                r,
                n_cols,
                fold_order: za.ord,
                col_of_x,
                y_can_of_x,
                weight_of_x,
                zero_log_x,
                lp_rep_of_x,
                sieve_places,
            }
        } else {
            let cap = max_cols.unwrap_or(usize::MAX);
            let mut n_cols = 0usize;
            for x in 0..p {
                let yc = y_can_of_x[x as usize];
                if yc == 0 {
                    continue;
                }
                if n_cols < cap {
                    let col = n_cols as u32;
                    n_cols += 1;
                    col_of_x[x as usize] = col;
                    sieve_places.push(SievePlace {
                        x: x as u32,
                        y_can: yc,
                        col,
                        weight: 1,
                    });
                }
            }
            Self {
                p,
                r,
                n_cols,
                fold_order: 1,
                col_of_x,
                y_can_of_x,
                weight_of_x,
                zero_log_x,
                lp_rep_of_x,
                sieve_places,
            }
        }
    }

    /// Resolve a curve point `(x, y)` (`y^2 == f_9(x)`) into either:
    /// - `ZeroLog` (`0 mod r`)
    /// - `Fb(col, coeff_mod_r)`
    /// - `Lp(lp_rep_x, coeff_mod_r)`
    #[inline]
    pub fn classify_point(&self, x: u64, y: u64, mr: &ModR, ops: &mut OpCounter) -> PointClass {
        if y == 0 || self.zero_log_x[x as usize] {
            return PointClass::ZeroLog;
        }
        let yc = u64::from(self.y_can_of_x[x as usize]);
        debug_assert!(yc != 0 && (y == yc || y + yc == self.p));
        let base_w = self.weight_of_x[x as usize];
        let signed_w = if y == yc { base_w } else { mr.neg(base_w, ops) };
        let col = self.col_of_x[x as usize];
        if col != NO_COL {
            PointClass::Fb(col, signed_w)
        } else {
            PointClass::Lp(self.lp_rep_of_x[x as usize], signed_w)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointClass {
    ZeroLog,
    Fb(u32, u128),
    Lp(u32, u128),
}
