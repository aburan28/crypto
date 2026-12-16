//! Lead R4-L3 & R4-L4 Algebraic Sieving + Zero-Walk Algebraic Target Descent:
//! 1. **2D Bi-Gray Split-Even (`Y^2 = F_{12}(X)`) Padé Sieve (`BiGrayEven3`)**:
//!    - Axis 1: 3-bit binary-reflected sign cube (`eps in {+-1}^3`, `8` states) updating `s_pos/s_neg`
//!      via exact Lagrange-residue shifts in strictly `1 fadd, 0 fmul, 0 finv` per signed FB point!
//!    - Axis 2: Orthogonal linear-shift Gray code `a in 0..(2^k)` (`32..256` states per sign state),
//!      harvesting BOTH `a == 0` exact degree-`<= 6` Padé residuals (`p0_mult = 3`, `7x` smoother!)
//!      AND `a != 0` degree-`7` `0LP/1LP/2LP` residuals at `~0.017 fmul/FB/plane` amortized setup!
//! 2. **Zero-Walk Algebraic 2-Level `1LP` Tree Target Descent (`descend_target_zero_walk`)**:
//!    - ZERO random group-walk steps and ZERO step tables!
//!    - Deterministic single FB-point Cantor shifts `W = W_0 +- P_j` (`deg 5 + deg 1` single reduction!)
//!      + `EvenModel5` Padé degree-`<= 5` (`k in {0, 1, 2}`) + `R4-L1a` Pellet discriminant prefilter
//!      + Level-1 algebraic `1LP` resolution (anchoring `L_1` in a zero-group-op split-even pencil)!

use std::collections::{BTreeMap, BTreeSet};

use crate::block_wiedemann8::{IntRelRow, LpUnionFind};
use crate::curve::{Div5, HyperCurve5, GENUS};
use crate::even_pade::{EvenModel5, FusedEvenGray4, GrayCodeStepTable};
use crate::field::{
    fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, FieldTables, OpCounter, SplitMix64,
};
use crate::pellet_ntt::{pellet_is_completely_split, FrobeniusChain};
use crate::poly::{build_mumford_from_points, cz_roots, quad_roots_det, Poly};

#[inline]
pub fn sign_for_y(y: u64, y_canon: u64, p: u64) -> i64 {
    if y_canon == 0 || y == y_canon {
        1
    } else {
        debug_assert_eq!((y + y_canon) % p, 0);
        -1
    }
}

/// Lead R4-L3: 3-point Lagrange-residue sign-cube stepper for Axis 1 of the 2D Bi-Gray Sieve!
/// Shares ONE fused `3 + 3 * m` batch inversion across BOTH `+Y_i` and `-Y_i` and derives
/// `inv_u3[i] = 1 / u_3(X_i)` directly from the same reciprocals!
pub struct BiGrayEven3 {
    pub p: u64,
    pub u3: Poly,
    pub two_y_l: [Poly; 3],
    pub delta_s: [Vec<u64>; 3],
    pub inv_u3: Vec<u64>,
}

impl BiGrayEven3 {
    pub fn build(
        p: u64,
        xs3: [u64; 3],
        ys3: [u64; 3],
        xs_act: &[u64],
        ops: &mut OpCounter,
    ) -> Self {
        let mut u3 = Poly::constant(1, p);
        for &x in &xs3 {
            u3 = u3.mul(&Poly::x_minus(x, p), p, ops);
        }
        let m = xs_act.len();
        let mut all_denoms = Vec::with_capacity(3 + 3 * m);
        for j in 0..3 {
            let mut prod = 1u64;
            for (k, &xk) in xs3.iter().enumerate() {
                if k != j {
                    prod = fp_mul(p, prod, fp_sub(p, xs3[j], xk, ops), ops);
                }
            }
            all_denoms.push(prod);
        }
        for &xj in &xs3 {
            for &xi in xs_act {
                all_denoms.push(fp_sub(p, xi, xj, ops));
            }
        }
        let all_invs = fp_batch_inv(p, &all_denoms, ops);

        let mut two_y_l = [Poly::ZERO; 3];
        let mut delta_s: [Vec<u64>; 3] = [
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
        ];
        for j in 0..3 {
            let two_yj = fp_add(p, ys3[j], ys3[j], ops);
            let scale_j = fp_mul(p, two_yj, all_invs[j], ops);
            let mut lj_num = Poly::constant(1, p);
            for (k, &xk) in xs3.iter().enumerate() {
                if k != j {
                    lj_num = lj_num.mul(&Poly::x_minus(xk, p), p, ops);
                }
            }
            two_y_l[j] = lj_num.scale(scale_j, p, ops);
            let base = 3 + j * m;
            for pos in 0..m {
                delta_s[j].push(fp_mul(p, scale_j, all_invs[base + pos], ops));
            }
        }
        let mut inv_u3 = Vec::with_capacity(m);
        for pos in 0..m {
            let p01 = fp_mul(p, all_invs[3 + pos], all_invs[3 + m + pos], ops);
            inv_u3.push(fp_mul(p, p01, all_invs[3 + 2 * m + pos], ops));
        }
        Self {
            p,
            u3,
            two_y_l,
            delta_s,
            inv_u3,
        }
    }

    /// Flip Axis-1 sign bit `j` on BOTH `s_pos` and `s_neg` (`1 fadd, 0 fmul, 0 finv` per signed FB pt!).
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn apply_sign_flip_pair(
        &self,
        r3: &mut Poly,
        s_pos: &mut [u64],
        s_neg: &mut [u64],
        has_neg: &[bool],
        bit: usize,
        bit_went_0_to_1: bool,
        ops: &mut OpCounter,
    ) {
        let p = self.p;
        let ds = &self.delta_s[bit];
        if bit_went_0_to_1 {
            *r3 = r3.sub(&self.two_y_l[bit], p, ops);
            for i in 0..ds.len() {
                let d = ds[i];
                s_pos[i] = fp_add(p, s_pos[i], d, ops);
                if has_neg[i] {
                    s_neg[i] = fp_add(p, s_neg[i], d, ops);
                }
            }
        } else {
            *r3 = r3.add(&self.two_y_l[bit], p, ops);
            for i in 0..ds.len() {
                let d = ds[i];
                s_pos[i] = fp_sub(p, s_pos[i], d, ops);
                if has_neg[i] {
                    s_neg[i] = fp_sub(p, s_neg[i], d, ops);
                }
            }
        }
    }
}

/// Telemetry returned by the 2D Bi-Gray Split-Even Padé Sieve.
#[derive(Clone, Debug, Default)]
pub struct BiGrayStats {
    pub trials: u64,
    pub rels_by_lp: [u64; 3],
    pub a0_deg6_rels: u64,
    pub anz_deg7_rels: u64,
    pub planes_swept: u64,
}

/// Lead R4-L3: 2D Bi-Gray Split-Even (`Y^2 = F_{12}(X)`) Padé Norm Sieve!
///
/// Sweeps `8` Axis-1 sign-cube states (`eps in {+-1}^3`) x `2^gray_bits` Axis-2 linear-shift states
/// (`a in 0..(2^gray_bits)`), harvesting BOTH `a == 0` exact degree-`<= 6` residuals (`p0_mult = 3`)
/// AND `a != 0` degree-`7` `0LP/1LP/2LP` residuals with strictly `0 fmul, 0 finv, 1 fadd` per signed
/// FB point along BOTH axes!
#[allow(clippy::too_many_arguments)]
pub fn collect_bigray_even_int_rows(
    curve: &HyperCurve5,
    em: &EvenModel5,
    all_places: &[(u64, u64)],
    n_fb: usize,
    n_base_cols: usize,
    allow_lp: bool,
    target_excess: usize,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> (Vec<IntRelRow>, BiGrayStats) {
    let p = curve.p;
    let n_all = all_places.len();
    let mut all_map: BTreeMap<u64, (usize, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let &(p0_idx, p0_yc) = all_map.get(&em.x0).unwrap();
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

    let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], ops);
    let non_weier: Vec<usize> = (0..even_fb.len()).filter(|&i| even_fb[i].2 != 0).collect();
    if non_weier.len() < 6 {
        return (Vec::new(), BiGrayStats::default());
    }

    let mut rows: Vec<IntRelRow> = Vec::new();
    let mut seen: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let mut st = BiGrayStats::default();

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_bs: Vec<u64> = Vec::new();

    let mut gray_bits = 1usize;
    while (1u64 << (gray_bits + 1)) < p && gray_bits < 8 {
        gray_bits += 1;
    }
    let n_a_steps = (1usize << gray_bits).min((p - 1) as usize);

    let max_outer = if allow_lp { 80 } else { 240 };
    for _outer in 0..max_outer {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        let mut base_pos = [0usize; 3];
        let mut fb3 = [0usize; 3];
        let mut xs3 = [0u64; 3];
        let mut ys3 = [0u64; 3];
        let mut ys3_adj = [0u64; 3];
        let mut k = 0;
        while k < 3 {
            let pick = non_weier[rng.gen_range_usize(non_weier.len())];
            if base_pos[..k].contains(&pick) {
                continue;
            }
            let (fbi, bx, by, yinf) = even_fb[pick];
            base_pos[k] = pick;
            fb3[k] = fbi;
            xs3[k] = bx;
            ys3[k] = by;
            ys3_adj[k] = fp_sub(p, by, yinf, ops);
            k += 1;
        }
        let (_u3_chk, mut r3) = build_mumford_from_points(p, &xs3, &ys3_adj, ops);

        let mut act_fbi: Vec<u32> = Vec::with_capacity(even_fb.len());
        let mut act_x: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut act_y: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut act_yinf: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut has_neg: Vec<bool> = Vec::with_capacity(even_fb.len());
        for (pos, &(fbi, bx, by, yinf)) in even_fb.iter().enumerate() {
            if base_pos.contains(&pos) {
                continue;
            }
            act_fbi.push(fbi as u32);
            act_x.push(bx);
            act_y.push(by);
            act_yinf.push(yinf);
            has_neg.push(by != 0);
        }
        let m = act_x.len();

        // Build Axis-1 (`BiGrayEven3`) AND Axis-2 (`GrayCodeStepTable`) ONCE for all 8 * n_a_steps planes!
        let axis1 = BiGrayEven3::build(p, xs3, ys3, &act_x, ops);
        let axis2 = GrayCodeStepTable::build(p, &act_x, gray_bits, ops);

        let mut s_pos = vec![0u64; m];
        let mut s_neg = vec![0u64; m];
        for i in 0..m {
            let r3x = r3.eval(act_x[i], p, ops);
            let num_p = fp_sub(p, fp_sub(p, act_y[i], act_yinf[i], ops), r3x, ops);
            let inv_u = axis1.inv_u3[i];
            let sp = fp_mul(p, num_p, inv_u, ops);
            s_pos[i] = sp;
            if has_neg[i] {
                let two_y = fp_add(p, act_y[i], act_y[i], ops);
                s_neg[i] = fp_sub(p, sp, fp_mul(p, two_y, inv_u, ops), ops);
            }
        }

        let mut prev_sign_gray = 0usize;
        let mut sgn3 = [1i64; 3];
        let mut b_pos = vec![0u64; m];
        let mut b_neg = vec![0u64; m];

        // Sweep Axis 1: all 8 sign states `eps in {+-1}^3`!
        for s_step in 0..8usize {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
                break;
            }
            if s_step > 0 {
                let cur_sg = s_step ^ (s_step >> 1);
                let diff_bit = (cur_sg ^ prev_sign_gray).trailing_zeros() as usize;
                let went_0_to_1 = ((cur_sg >> diff_bit) & 1) == 1;
                axis1.apply_sign_flip_pair(
                    &mut r3,
                    &mut s_pos,
                    &mut s_neg,
                    &has_neg,
                    diff_bit,
                    went_0_to_1,
                    ops,
                );
                sgn3[diff_bit] = if went_0_to_1 { -1 } else { 1 };
                prev_sign_gray = cur_sg;
            }

            b_pos.copy_from_slice(&s_pos);
            b_neg.copy_from_slice(&s_neg);
            let mut prev_a = 0usize;

            // Sweep Axis 2: `a = 0` (exact deg-<=6!) followed by `a = 1..n_a_steps` (deg-7)!
            for a_step in 0..n_a_steps {
                if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
                    break;
                }
                let cur_a = if a_step == 0 {
                    0usize
                } else {
                    let g_a = a_step ^ (a_step >> 1);
                    let diff_bit = (g_a ^ prev_a).trailing_zeros() as usize;
                    let went_0_to_1 = ((g_a >> diff_bit) & 1) == 1;
                    let delta = &axis2.deltas[diff_bit];
                    if went_0_to_1 {
                        for i in 0..m {
                            let d = delta[i];
                            b_pos[i] = fp_sub(p, b_pos[i], d, ops);
                            if has_neg[i] {
                                b_neg[i] = fp_sub(p, b_neg[i], d, ops);
                            }
                        }
                    } else {
                        for i in 0..m {
                            let d = delta[i];
                            b_pos[i] = fp_add(p, b_pos[i], d, ops);
                            if has_neg[i] {
                                b_neg[i] = fp_add(p, b_neg[i], d, ops);
                            }
                        }
                    }
                    prev_a = g_a;
                    g_a
                };
                st.planes_swept += 1;
                let a_fp = (cur_a as u64) % p;
                let is_a0 = a_fp == 0;

                for b in active_bs.drain(..) {
                    buckets[b as usize].clear();
                }
                for i in 0..m {
                    let bp = b_pos[i];
                    let bkt_p = &mut buckets[bp as usize];
                    if bkt_p.is_empty() {
                        active_bs.push(bp);
                    }
                    bkt_p.push((act_fbi[i], act_x[i], 1));
                    if has_neg[i] {
                        let bn = b_neg[i];
                        let bkt_n = &mut buckets[bn as usize];
                        if bkt_n.is_empty() {
                            active_bs.push(bn);
                        }
                        bkt_n.push((act_fbi[i], act_x[i], -1));
                    }
                }

                let (min_h, max_h) = if is_a0 {
                    if allow_lp {
                        (4usize, 6usize)
                    } else {
                        (5usize, 6usize)
                    }
                } else if allow_lp {
                    (5usize, 7usize)
                } else {
                    (6usize, 7usize)
                };

                for &b_fp in &active_bs {
                    let hits = &buckets[b_fp as usize];
                    if hits.len() < min_h || hits.len() > max_h {
                        continue;
                    }
                    st.trials += 1;
                    let r_ab = if is_a0 {
                        r3.add(&axis1.u3.scale(b_fp, p, ops), p, ops)
                    } else {
                        let lin = Poly::from_slice(&[b_fp, a_fp], p);
                        r3.add(&lin.mul(&axis1.u3, p, ops), p, ops)
                    };
                    let Some((e1_all, e2_all, d_res, p0_mult)) =
                        em.fast_vieta_top2_general(&axis1.u3, &r_ab, ops)
                    else {
                        continue;
                    };
                    if hits.len() > d_res || d_res - hits.len() > 2 {
                        continue;
                    }
                    let missing = d_res - hits.len();
                    if !allow_lp && missing > 1 {
                        continue;
                    }

                    let mut sum_hits = 0u64;
                    let mut sum_pairs = 0u64;
                    for a_i in 0..hits.len() {
                        let xa = hits[a_i].1;
                        sum_hits = fp_add(p, sum_hits, xa, ops);
                        for b_item in hits.iter().skip(a_i + 1) {
                            sum_pairs = fp_add(p, sum_pairs, fp_mul(p, xa, b_item.1, ops), ops);
                        }
                    }

                    let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
                    for j in 0..3 {
                        pairs.push((fb3[j] as u32, sgn3[j]));
                    }
                    for &(col, _, sgn) in hits {
                        pairs.push((col, sgn));
                    }
                    pairs.push((p0_idx as u32, p0_mult * p0_sgn));

                    let mut lp_ids = [0u32; 2];
                    let n_lp: usize;

                    if missing == 0 {
                        if sum_hits != e1_all || sum_pairs != e2_all {
                            continue;
                        }
                        n_lp = 0;
                    } else if missing == 1 {
                        let bx_lp = fp_sub(p, e1_all, sum_hits, ops);
                        let chk = fp_add(p, sum_pairs, fp_mul(p, sum_hits, bx_lp, ops), ops);
                        if chk != e2_all {
                            continue;
                        }
                        if bx_lp == 0 {
                            if em.y_inf.eval(0, p, ops) != fp_neg(p, r_ab.eval(0, p, ops), ops) {
                                continue;
                            }
                            n_lp = 0;
                        } else {
                            let Some((ox, oy)) =
                                em.recover_odd_point_from_even_root(bx_lp, &r_ab, ops)
                            else {
                                continue;
                            };
                            if fp_sqr(p, oy, ops) != curve.f.eval(ox, p, ops) {
                                continue;
                            }
                            let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                                continue;
                            };
                            let sgn = sign_for_y(oy, yc, p);
                            if idx_pt < n_fb {
                                pairs.push((idx_pt as u32, sgn));
                                n_lp = 0;
                            } else if allow_lp {
                                let lid = (idx_pt - n_fb + 1) as u32;
                                pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                                lp_ids[0] = lid;
                                n_lp = 1;
                            } else {
                                continue;
                            }
                        }
                    } else {
                        let c_s1 = fp_sub(p, e1_all, sum_hits, ops);
                        let c_s2 = fp_sub(
                            p,
                            fp_sub(p, e2_all, sum_pairs, ops),
                            fp_mul(p, sum_hits, c_s1, ops),
                            ops,
                        );
                        let q_cof = Poly::from_slice(&[c_s2, fp_neg(p, c_s1, ops), 1], p);
                        let Some([bx1, bx2]) = quad_roots_det(&q_cof, tab, ops) else {
                            continue;
                        };
                        let mut ok_both = true;
                        let mut lp_cnt = 0usize;
                        for bx_lp in [bx1, bx2] {
                            if bx_lp == 0 {
                                if em.y_inf.eval(0, p, ops) != fp_neg(p, r_ab.eval(0, p, ops), ops)
                                {
                                    ok_both = false;
                                    break;
                                }
                                continue;
                            }
                            let Some((ox, oy)) =
                                em.recover_odd_point_from_even_root(bx_lp, &r_ab, ops)
                            else {
                                ok_both = false;
                                break;
                            };
                            if fp_sqr(p, oy, ops) != curve.f.eval(ox, p, ops) {
                                ok_both = false;
                                break;
                            }
                            let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                                ok_both = false;
                                break;
                            };
                            let sgn = sign_for_y(oy, yc, p);
                            if idx_pt < n_fb {
                                pairs.push((idx_pt as u32, sgn));
                            } else if allow_lp {
                                let lid = (idx_pt - n_fb + 1) as u32;
                                pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                                lp_ids[lp_cnt] = lid;
                                lp_cnt += 1;
                            } else {
                                ok_both = false;
                                break;
                            }
                        }
                        if !ok_both {
                            continue;
                        }
                        n_lp = lp_cnt;
                    }

                    let int_row = IntRelRow::from_signed(&pairs);
                    if int_row.entries.is_empty() || !seen.insert(int_row.entries.clone()) {
                        continue;
                    }
                    rows.push(int_row);
                    st.rels_by_lp[n_lp] += 1;
                    if is_a0 {
                        st.a0_deg6_rels += 1;
                    } else {
                        st.anz_deg7_rels += 1;
                    }
                    if n_lp == 0 {
                        count_0lp += 1;
                    } else if n_lp == 1 {
                        dsu.add_edge(0, lp_ids[0]);
                    } else {
                        dsu.add_edge(lp_ids[0], lp_ids[1]);
                    }
                }
            }
        }
    }

    (rows, st)
}

// ============================================================================
// Lead R4-L4: Zero-Walk Algebraic 2-Level `1LP` Tree Target Descent
// ============================================================================

/// Express a single degree-1 large prime `L_1 = (ox_lp, oy_lp)` over `active_fb_map` using
/// ZERO group operations via an anchored `FusedEvenGray4` split-even norm pencil!
/// Returns `(fb_pairs, lp_sign)` satisfying `lp_sign * [L_1] + sum_{(c, v)} v * [P_c] == 0`!
#[allow(clippy::too_many_arguments)]
fn resolve_single_lp_algebraically(
    curve: &HyperCurve5,
    em: &EvenModel5,
    ox_lp: u64,
    oy_lp: u64,
    active_fb_places: &[(u32, u64, u64)], // (col_id, ox, y_canon)
    active_fb_map: &BTreeMap<u64, (u32, u64)>,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> Option<(Vec<(u32, i64)>, i64)> {
    let p = curve.p;
    if ox_lp == em.x0 {
        let &(col_p0, y_p0_c) = active_fb_map.get(&em.x0)?;
        let sgn = sign_for_y(oy_lp, y_p0_c, p);
        return Some((vec![(col_p0, -sgn)], 1));
    }
    let &(col_p0, y_p0_c) = active_fb_map.get(&em.x0)?;
    let p0_sgn = sign_for_y(em.y0, y_p0_c, p);

    // Map `L_1` to even model `(bx_lp, by_lp, yinf_lp)`.
    let (bx_lp, by_lp) = em.map_odd_point_to_even(ox_lp, oy_lp, ops)?;
    let yinf_lp = em.y_inf.eval(bx_lp, p, ops);

    // Map active FB points (`x != em.x0`) to even model once.
    let mut act_cols = Vec::with_capacity(active_fb_places.len());
    let mut odd_for_batch = Vec::with_capacity(active_fb_places.len());
    for &(col, ox, yc) in active_fb_places {
        if ox != em.x0 && ox != ox_lp {
            act_cols.push(col);
            odd_for_batch.push((ox, yc));
        }
    }
    let even_act = em.batch_map_fb_to_even(&odd_for_batch, ops);
    let non_weier: Vec<usize> = (0..even_act.len())
        .filter(|&i| even_act[i].2 != 0)
        .collect();
    if non_weier.len() < 8 {
        return None;
    }

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_ts: Vec<u64> = Vec::new();

    for _outer in 0..48 {
        // Anchor 4-tuple at `[L_1, P_a, P_b, P_c]`!
        let mut picks = [0usize; 3];
        let mut k = 0;
        while k < 3 {
            let pk = non_weier[rng.gen_range_usize(non_weier.len())];
            if picks[..k].contains(&pk) {
                continue;
            }
            picks[k] = pk;
            k += 1;
        }
        let mut xs4 = [bx_lp, 0, 0, 0];
        let mut ys4 = [by_lp, 0, 0, 0];
        let mut ys4_adj = [fp_sub(p, by_lp, yinf_lp, ops), 0, 0, 0];
        let mut cols3 = [0u32; 3];
        for j in 0..3 {
            let (orig_i, bx, by, yinf) = even_act[picks[j]];
            xs4[j + 1] = bx;
            ys4[j + 1] = by;
            ys4_adj[j + 1] = fp_sub(p, by, yinf, ops);
            cols3[j] = act_cols[orig_i];
        }
        let (_u4_c, mut r4) = build_mumford_from_points(p, &xs4, &ys4_adj, ops);

        let mut fbi_v = Vec::with_capacity(even_act.len());
        let mut x_v = Vec::with_capacity(even_act.len());
        let mut y_v = Vec::with_capacity(even_act.len());
        let mut yi_v = Vec::with_capacity(even_act.len());
        let mut hn_v = Vec::with_capacity(even_act.len());
        for (pos, &(orig_i, bx, by, yinf)) in even_act.iter().enumerate() {
            if picks.contains(&pos) || bx == bx_lp {
                continue;
            }
            fbi_v.push(act_cols[orig_i]);
            x_v.push(bx);
            y_v.push(by);
            yi_v.push(yinf);
            hn_v.push(by != 0);
        }
        let m = x_v.len();
        let gray4 = FusedEvenGray4::build(p, xs4, ys4, &x_v, ops);
        let mut t_pos = vec![0u64; m];
        let mut t_neg = vec![0u64; m];
        for i in 0..m {
            let r4x = r4.eval(x_v[i], p, ops);
            let num_p = fp_sub(p, fp_sub(p, y_v[i], yi_v[i], ops), r4x, ops);
            let inv_u = gray4.inv_u4[i];
            let tp = fp_mul(p, num_p, inv_u, ops);
            t_pos[i] = tp;
            if hn_v[i] {
                let two_y = fp_add(p, y_v[i], y_v[i], ops);
                t_neg[i] = fp_sub(p, tp, fp_mul(p, two_y, inv_u, ops), ops);
            }
        }

        let mut prev_gray = 0usize;
        let mut sgn4 = [1i64; 4];
        for step in 0..16usize {
            if step > 0 {
                let cur_g = step ^ (step >> 1);
                let db = (cur_g ^ prev_gray).trailing_zeros() as usize;
                let w01 = ((cur_g >> db) & 1) == 1;
                gray4.apply_sign_flip_pair(&mut r4, &mut t_pos, &mut t_neg, &hn_v, db, w01, ops);
                sgn4[db] = if w01 { -1 } else { 1 };
                prev_gray = cur_g;
            }
            for t in active_ts.drain(..) {
                buckets[t as usize].clear();
            }
            for i in 0..m {
                let tp = t_pos[i];
                let bp = &mut buckets[tp as usize];
                if bp.is_empty() {
                    active_ts.push(tp);
                }
                bp.push((fbi_v[i], x_v[i], 1));
                if hn_v[i] {
                    let tn = t_neg[i];
                    let bn = &mut buckets[tn as usize];
                    if bn.is_empty() {
                        active_ts.push(tn);
                    }
                    bn.push((fbi_v[i], x_v[i], -1));
                }
            }
            for &t in &active_ts {
                let hits = &buckets[t as usize];
                let is_t0 = t == 0;
                if is_t0 {
                    if hits.len() < 4 || hits.len() > 5 {
                        continue;
                    }
                } else if hits.len() < 5 || hits.len() > 6 {
                    continue;
                }
                let r_t = if is_t0 {
                    r4
                } else {
                    r4.add(&gray4.u4.scale(t, p, ops), p, ops)
                };
                let Some((e1_all, e2_all, d_res, p0_mult)) =
                    em.fast_vieta_top2_general(&gray4.u4, &r_t, ops)
                else {
                    continue;
                };
                if hits.len() > d_res || d_res - hits.len() > 1 {
                    continue;
                }
                let missing = d_res - hits.len();
                let mut sum_hits = 0u64;
                let mut sum_pairs = 0u64;
                for a_i in 0..hits.len() {
                    let xa = hits[a_i].1;
                    sum_hits = fp_add(p, sum_hits, xa, ops);
                    for b_item in hits.iter().skip(a_i + 1) {
                        sum_pairs = fp_add(p, sum_pairs, fp_mul(p, xa, b_item.1, ops), ops);
                    }
                }

                let mut fb_pairs: Vec<(u32, i64)> = Vec::with_capacity(11);
                for j in 0..3 {
                    fb_pairs.push((cols3[j], sgn4[j + 1]));
                }
                for &(col, _, sgn) in hits {
                    fb_pairs.push((col, sgn));
                }
                fb_pairs.push((col_p0, p0_mult * p0_sgn));

                if missing == 0 {
                    if sum_hits != e1_all || sum_pairs != e2_all {
                        continue;
                    }
                    return Some((fb_pairs, sgn4[0]));
                } else {
                    let bx_last = fp_sub(p, e1_all, sum_hits, ops);
                    let chk = fp_add(p, sum_pairs, fp_mul(p, sum_hits, bx_last, ops), ops);
                    if chk != e2_all {
                        continue;
                    }
                    if bx_last == 0 {
                        if em.y_inf.eval(0, p, ops) != fp_neg(p, r_t.eval(0, p, ops), ops) {
                            continue;
                        }
                        return Some((fb_pairs, sgn4[0]));
                    }
                    let Some((ox, oy)) = em.recover_odd_point_from_even_root(bx_last, &r_t, ops)
                    else {
                        continue;
                    };
                    if fp_sqr(p, oy, ops) != curve.f.eval(ox, p, ops) {
                        continue;
                    }
                    if let Some(&(col_l, yc_l)) = active_fb_map.get(&ox) {
                        fb_pairs.push((col_l, sign_for_y(oy, yc_l, p)));
                        return Some((fb_pairs, sgn4[0]));
                    }
                }
            }
        }
    }
    None
}

/// Output of Zero-Walk Algebraic Target Descent for a single target divisor `W_0`:
/// Satisfies `sum_{(col, coeff) in fb_pairs} coeff * [P_col] == [W_0]` in `Jac(C_5)`!
#[derive(Clone, Debug)]
pub struct ZeroWalkDescent {
    pub fb_pairs: Vec<(u32, i64)>,
    pub used_level1_lp: bool,
    pub shifts_tried: u64,
}

/// Lead R4-L4: **Zero-Walk Algebraic 2-Level `1LP` Tree Target Descent**!
///
/// Decomposes ANY coordinate-only target divisor `w0` directly over `active_fb_map` with:
/// - **ZERO random group-walk steps** and **ZERO step tables**,
/// - Deterministic single FB-point Cantor shifts `W = w0 +- P_j` (`deg 5 + deg 1` -> 1 reduction step!),
/// - `EvenModel5` Padé degree-`<= 5` (`k in {0, 1, 2}`) + `R4-L1a` Pellet discriminant prefilter,
/// - Level-1 algebraic `1LP` resolution (anchoring any single LP `L_1` in a zero-group-op even pencil)!
#[allow(clippy::too_many_arguments)]
pub fn descend_target_zero_walk(
    curve: &HyperCurve5,
    em: &EvenModel5,
    w0: &Div5,
    active_fb_places: &[(u32, u64, u64)],
    active_fb_map: &BTreeMap<u64, (u32, u64)>,
    tab: &FieldTables,
    chain: &FrobeniusChain,
    rng: &mut SplitMix64,
    allow_level1_lp: bool,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Option<ZeroWalkDescent> {
    let p = curve.p;
    if w0.is_identity() {
        return Some(ZeroWalkDescent {
            fb_pairs: Vec::new(),
            used_level1_lp: false,
            shifts_tried: 0,
        });
    }
    let p0_entry = active_fb_map.get(&em.x0).copied();
    let n_act = active_fb_places.len();
    if n_act < 6 {
        return None;
    }

    // Helper closure: try decomposing `w` (`w == w0 + shift_fb`) into `fb_pairs` satisfying `sum == w0`!
    let try_decompose = |w: &Div5,
                         shift_pairs: &[(u32, i64)],
                         shifts_tried: u64,
                         ops: &mut OpCounter,
                         rng: &mut SplitMix64|
     -> Option<ZeroWalkDescent> {
        if w.is_identity() {
            let pairs: Vec<(u32, i64)> = shift_pairs.iter().map(|&(c, v)| (c, -v)).collect();
            return Some(ZeroWalkDescent {
                fb_pairs: IntRelRow::from_signed(&pairs).entries,
                used_level1_lp: false,
                shifts_tried,
            });
        }
        let (u, v) = w.to_polys();
        let d_w = w.deg as usize;
        // 1. Direct odd-model complete split via Pellet prefilter (`0LP` or `1LP`!).
        if d_w >= 1 && pellet_is_completely_split(&u, chain, ops) {
            if let Some(roots) = cz_roots(&u, tab, rng, true, ops) {
                if roots.len() == d_w {
                    let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(d_w + 4);
                    let mut lp_opt: Option<(u64, u64)> = None;
                    let mut too_many_lp = false;
                    for &rx in &roots {
                        let yv = v.eval(rx, p, ops);
                        if let Some(&(col, yc)) = active_fb_map.get(&rx) {
                            pairs.push((col, sign_for_y(yv, yc, p)));
                        } else if allow_level1_lp && lp_opt.is_none() {
                            lp_opt = Some((rx, yv));
                        } else {
                            too_many_lp = true;
                            break;
                        }
                    }
                    if !too_many_lp {
                        // `w = sum_fb + [lp_opt]`, so `w0 = w - shift = sum_fb + [lp_opt] - shift`!
                        for &(sc, sv) in shift_pairs {
                            pairs.push((sc, -sv));
                        }
                        if let Some((lx, ly)) = lp_opt {
                            if let Some((lp_fb, lp_sgn)) = resolve_single_lp_algebraically(
                                curve,
                                em,
                                lx,
                                ly,
                                active_fb_places,
                                active_fb_map,
                                rng,
                                ops,
                            ) {
                                // `lp_sgn * L_1 + sum lp_fb == 0` => `L_1 = -lp_sgn * sum lp_fb`!
                                for (c, val) in lp_fb {
                                    pairs.push((c, -lp_sgn * val));
                                }
                                return Some(ZeroWalkDescent {
                                    fb_pairs: IntRelRow::from_signed(&pairs).entries,
                                    used_level1_lp: true,
                                    shifts_tried,
                                });
                            }
                        } else {
                            return Some(ZeroWalkDescent {
                                fb_pairs: IntRelRow::from_signed(&pairs).entries,
                                used_level1_lp: false,
                                shifts_tried,
                            });
                        }
                    }
                }
            }
        }

        // 2. Even-model Padé degree-`<= 5` (`k in {0, 1, 2}`) algebraic residuals + Pellet prefilter!
        if d_w == GENUS {
            if let Some((col_p0, y_p0_canon)) = p0_entry {
                let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);
                if let Some((ue, ve)) = em.map_odd_divisor_to_even(w, ops) {
                    let pades = em.pade_degree5_residuals(&ue, &ve, ops);
                    for pr in &pades {
                        let deg_r = pr.d_res;
                        if !pellet_is_completely_split(&pr.residual, chain, ops) {
                            continue;
                        }
                        let Some(e_roots) = cz_roots(&pr.residual, tab, rng, true, ops) else {
                            continue;
                        };
                        if e_roots.len() != deg_r {
                            continue;
                        }
                        // Padé identity: `w + sum R_j + p0_mult * P_0 == 0`
                        // => `w0 = -shift - sum R_j - p0_mult * P_0`!
                        let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(deg_r + 5);
                        let mut lp_opt: Option<(u64, u64)> = None;
                        let mut ok = true;
                        for &bx in &e_roots {
                            if bx == 0 {
                                continue;
                            }
                            let Some((ex, ey)) = em.eval_pade_root_point(pr, bx, ops) else {
                                ok = false;
                                break;
                            };
                            let Some((ox, oy)) = em.map_even_point_to_odd(ex, ey, ops) else {
                                continue;
                            };
                            if let Some(&(col, yc)) = active_fb_map.get(&ox) {
                                pairs.push((col, -sign_for_y(oy, yc, p)));
                            } else if allow_level1_lp && lp_opt.is_none() {
                                lp_opt = Some((ox, oy));
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if !ok {
                            continue;
                        }
                        let p0_c = -pr.p0_mult * p0_sgn;
                        if p0_c != 0 {
                            pairs.push((col_p0, p0_c));
                        }
                        for &(sc, sv) in shift_pairs {
                            pairs.push((sc, -sv));
                        }
                        if let Some((lx, ly)) = lp_opt {
                            if let Some((lp_fb, lp_sgn)) = resolve_single_lp_algebraically(
                                curve,
                                em,
                                lx,
                                ly,
                                active_fb_places,
                                active_fb_map,
                                rng,
                                ops,
                            ) {
                                // We need `-L_1`: since `lp_sgn * L_1 + sum lp_fb == 0`, `-L_1 = +lp_sgn * sum lp_fb`!
                                for (c, val) in lp_fb {
                                    pairs.push((c, lp_sgn * val));
                                }
                                return Some(ZeroWalkDescent {
                                    fb_pairs: IntRelRow::from_signed(&pairs).entries,
                                    used_level1_lp: true,
                                    shifts_tried,
                                });
                            }
                        } else {
                            return Some(ZeroWalkDescent {
                                fb_pairs: IntRelRow::from_signed(&pairs).entries,
                                used_level1_lp: false,
                                shifts_tried,
                            });
                        }
                    }
                }
            }
        }
        None
    };

    // Depth 0: Try `w0` directly (`0` shifts!).
    let mut shifts_tried = 0u64;
    if let Some(hit) = try_decompose(w0, &[], shifts_tried, ops, rng) {
        return Some(hit);
    }

    // Depth 1: Deterministic single FB-point shifts `w0 +- P_j` (`deg 5 + deg 1` single Cantor reduction!).
    for &(col_j, xj, yj) in active_fb_places {
        for sgn_j in [1i64, -1i64] {
            if sgn_j == -1 && yj == 0 {
                continue;
            }
            let y_pt = if sgn_j == 1 { yj } else { p - yj };
            let pt_div = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(y_pt, p));
            *group_ops += 1;
            let w = curve.add(w0, &pt_div, ops);
            shifts_tried += 1;
            if let Some(hit) = try_decompose(&w, &[(col_j, sgn_j)], shifts_tried, ops, rng) {
                return Some(hit);
            }
        }
    }

    // Depth 2: Deterministic 2-point FB shifts `w0 +- P_i +- P_j` (for small `p` or tight FB).
    for i in 0..n_act.min(96) {
        let (col_i, xi, yi) = active_fb_places[i];
        for sgn_i in [1i64, -1i64] {
            if sgn_i == -1 && yi == 0 {
                continue;
            }
            let yi_pt = if sgn_i == 1 { yi } else { p - yi };
            let pt_i = Div5::from_polys(&Poly::x_minus(xi, p), &Poly::constant(yi_pt, p));
            *group_ops += 1;
            let w_i = curve.add(w0, &pt_i, ops);
            for &(col_j, xj, yj) in active_fb_places.iter().skip(i + 1) {
                for sgn_j in [1i64, -1i64] {
                    if sgn_j == -1 && yj == 0 {
                        continue;
                    }
                    let y_pt = if sgn_j == 1 { yj } else { p - yj };
                    let pt_j = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(y_pt, p));
                    *group_ops += 1;
                    let w = curve.add(&w_i, &pt_j, ops);
                    shifts_tried += 1;
                    if let Some(hit) = try_decompose(
                        &w,
                        &[(col_i, sgn_i), (col_j, sgn_j)],
                        shifts_tried,
                        ops,
                        rng,
                    ) {
                        return Some(hit);
                    }
                }
            }
        }
    }

    // Depth 3: Deterministic 3-point FB shifts `w0 + P_i + P_j +- P_k` (zero random walk!).
    let lim3 = n_act.min(32);
    for i in 0..lim3 {
        let (col_i, xi, yi) = active_fb_places[i];
        let pt_i = Div5::from_polys(&Poly::x_minus(xi, p), &Poly::constant(yi, p));
        *group_ops += 1;
        let w_i = curve.add(w0, &pt_i, ops);
        for j in (i + 1)..lim3 {
            let (col_j, xj, yj) = active_fb_places[j];
            let pt_j = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(yj, p));
            *group_ops += 1;
            let w_ij = curve.add(&w_i, &pt_j, ops);
            for &(col_k, xk, yk) in active_fb_places.iter().skip(j + 1) {
                for sgn_k in [1i64, -1i64] {
                    if sgn_k == -1 && yk == 0 {
                        continue;
                    }
                    let yk_pt = if sgn_k == 1 { yk } else { p - yk };
                    let pt_k = Div5::from_polys(&Poly::x_minus(xk, p), &Poly::constant(yk_pt, p));
                    *group_ops += 1;
                    let w = curve.add(&w_ij, &pt_k, ops);
                    shifts_tried += 1;
                    if let Some(hit) = try_decompose(
                        &w,
                        &[(col_i, 1), (col_j, 1), (col_k, sgn_k)],
                        shifts_tried,
                        ops,
                        rng,
                    ) {
                        return Some(hit);
                    }
                }
            }
        }
    }
    None
}
