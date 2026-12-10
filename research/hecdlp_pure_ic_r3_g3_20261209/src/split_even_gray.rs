//! Lead R3-L2: Fused Split-Even (`Y^2 = F_8(X)`) Gray-Code Padé Norm Sieve!
//!
//! Combines Round 2's Split-Even `Y^2 = F_8(X)` truncated-`Y_inf` cancellation (`deg(F_8 - Y_inf^2) <= 3`)
//! with Round 2's `O(1)` binary-reflected Gray-code sign-flip stepping:
//! - `R3-L2a` (`solve_split_even_gray_sieve`): 2-anchor Split-Even Padé pencil
//!   `g_{s,t}(X, Y) = (X + t)(Y - Y_inf(X)) - r_{s,t}(X)` swept over all 4 Gray-code sign states
//!   `(+,+) -> (+,-) -> (-,-) -> (-,+)` using `0 fmul` rank-1 additions per FB point + Montgomery
//!   `batch_inv`, producing 6-place + `4*[P_base]` relations (one place sparser than odd-model
//!   7-place pencils!) with zero cubic splitting (2-hit buckets -> degree-2 quadratic cofactor).
//! - `R3-L2b` (`solve_split_even_gray_pade_deg3`): 3-anchor Split-Even Padé degree-`<= 3` norm
//!   swept over all 8 binary-reflected Gray-code sign states `(s_0, s_1, s_2) in {+-1}^3` with
//!   `0 fmul` Lagrange updates of `w_s(X) = (V_s - Y_inf) mod U` and exact `deg <= 3` residuals.

use std::collections::HashMap;

use crate::curve::{Genus3Curve, MumfordDiv3, SplitEvenModel};
use crate::field::{add_mod_u128, neg_mod_u128, Fp, OpCount, QuadTable, Rng64};
use crate::linalg::{solve_relation_system, LaVariant, RawRel};
use crate::solvers::{fb_size_g3, SolveReceipt};
use crate::splitting::{solve_quadratic, split_divisor_zero_cz, SplitOutcome, ZeroCzCubicCtx};

const NONE_COL: u32 = u32::MAX;

/// Binary-reflected 2-bit Gray code over all 4 sign states `(s0, s1) in {+-1}^2`
/// (distinct on `Y - Y_inf(X)` because `Y_inf` breaks hyperelliptic `-Y` symmetry).
/// Entry format: `(s0, s1, flipped_slot_from_prev)` (`255` = initial state).
const GRAY4: [(i8, i8, u8); 4] = [(1, 1, 255), (1, -1, 1), (-1, -1, 0), (-1, 1, 1)];

/// Binary-reflected 3-bit Gray code over all 8 sign states `(s0, s1, s2) in {+-1}^3`.
const GRAY8: [(i8, i8, i8, u8); 8] = [
    (1, 1, 1, 255),
    (1, 1, -1, 2),
    (1, -1, -1, 1),
    (1, -1, 1, 2),
    (-1, -1, 1, 0),
    (-1, -1, -1, 2),
    (-1, 1, -1, 1),
    (-1, 1, 1, 2),
];

#[derive(Clone, Copy)]
struct HitNode {
    col: u32,
    neg: bool,
    next: u32,
}

struct SieveTable {
    head: Vec<u32>,
    cnt: Vec<u8>,
    touched: Vec<u32>,
    cands: Vec<u32>,
    nodes: Vec<HitNode>,
}

impl SieveTable {
    fn new(p: u64, cap: usize) -> Self {
        Self {
            head: vec![NONE_COL; p as usize],
            cnt: vec![0; p as usize],
            touched: Vec::with_capacity(cap),
            cands: Vec::with_capacity(64),
            nodes: Vec::with_capacity(cap),
        }
    }

    #[inline]
    fn push_hit(&mut self, t: u64, col: u32, neg: bool, min_hits: u8, ops: &mut OpCount) {
        let ti = t as usize;
        let prev = self.head[ti];
        if prev == NONE_COL {
            self.touched.push(t as u32);
        }
        let nid = self.nodes.len() as u32;
        self.nodes.push(HitNode {
            col,
            neg,
            next: prev,
        });
        self.head[ti] = nid;
        let c = self.cnt[ti].saturating_add(1);
        self.cnt[ti] = c;
        ops.fadd += 1;
        if c == min_hits {
            self.cands.push(t as u32);
        }
    }

    fn clear(&mut self) {
        for &t in &self.touched {
            let ti = t as usize;
            self.head[ti] = NONE_COL;
            self.cnt[ti] = 0;
        }
        self.touched.clear();
        self.cands.clear();
        self.nodes.clear();
    }
}

struct LpTracker {
    map: HashMap<u32, u32>,
    parent: Vec<u32>,
    edges: Vec<u32>,
    verts: Vec<u32>,
    zero_lp: usize,
}

impl LpTracker {
    fn new() -> Self {
        Self {
            map: HashMap::new(),
            parent: vec![0],
            edges: vec![0],
            verts: vec![1],
            zero_lp: 0,
        }
    }

    #[inline]
    fn n_verts(&self) -> usize {
        self.parent.len()
    }

    fn get_or_insert(&mut self, x: u32) -> u32 {
        if let Some(&v) = self.map.get(&x) {
            return v;
        }
        let v = self.parent.len() as u32;
        self.map.insert(x, v);
        self.parent.push(v);
        self.edges.push(0);
        self.verts.push(1);
        v
    }

    #[inline]
    fn existing(&self, x: u32) -> Option<u32> {
        self.map.get(&x).copied()
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let gp = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = gp;
            x = gp;
        }
        x
    }

    fn record(&mut self, rel: &RawRel) {
        if rel.nlp == 0 {
            self.zero_lp += 1;
            return;
        }
        let (u, _, v, _) = rel.lp_endpoints();
        let ru = self.find(u);
        let rv = self.find(v);
        if ru == rv {
            self.edges[ru as usize] += 1;
        } else if rv == 0 {
            self.parent[ru as usize] = 0;
            self.edges[0] += self.edges[ru as usize] + 1;
            self.verts[0] += self.verts[ru as usize];
        } else {
            self.parent[rv as usize] = ru;
            self.edges[ru as usize] += self.edges[rv as usize] + 1;
            self.verts[ru as usize] += self.verts[rv as usize];
        }
    }

    fn cycles_comp0(&mut self) -> usize {
        let r0 = self.find(0) as usize;
        let c = (self.edges[r0] as isize) - (self.verts[r0] as isize) + 1;
        self.zero_lp + (c.max(0) as usize)
    }

    fn total_cycles(&mut self) -> usize {
        let mut total = self.zero_lp;
        for v in 0..(self.parent.len() as u32) {
            if self.parent[v as usize] == v {
                let c = (self.edges[v as usize] as isize) - (self.verts[v as usize] as isize) + 1;
                if c > 0 {
                    total += if v == 0 {
                        c as usize
                    } else {
                        (c as usize).saturating_sub(1)
                    };
                }
            }
        }
        total
    }
}

struct EvenFb {
    odd_xs: Vec<u32>,
    odd_col_of_x: Vec<u32>,
    big_xs: Vec<u64>,
    big_ys: Vec<u64>,
    wp: Vec<u64>,
    wm: Vec<u64>,
    xwp: Vec<u64>,
    xwm: Vec<u64>,
    even_x_to_col: Vec<u32>,
}

impl EvenFb {
    fn build(
        curve: &Genus3Curve,
        even: &SplitEvenModel,
        target: usize,
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> Self {
        let p = curve.p;
        let fp = Fp::new(p);
        let half = (p - 1) / 2;
        let mut odd_xs = Vec::with_capacity(target);
        let mut odd_ys = Vec::with_capacity(target);
        let mut odd_col_of_x = vec![NONE_COL; p as usize];

        for x in 0..p {
            if x == even.x0 {
                continue;
            }
            let fx = curve.eval_f(x, ops);
            if fx == 0 {
                continue;
            }
            if let Some(mut y) = qt.sqrt_opt(fx, ops) {
                if y > half {
                    y = p - y;
                }
                let col = odd_xs.len() as u32;
                odd_xs.push(x as u32);
                odd_ys.push(y as u32);
                odd_col_of_x[x as usize] = col;
                if odd_xs.len() >= target {
                    break;
                }
            }
        }
        let n = odd_xs.len();
        let dxs: Vec<u64> = odd_xs
            .iter()
            .map(|&x| fp.sub(x as u64, even.x0, ops))
            .collect();
        let mut big_xs = vec![0u64; n];
        fp.batch_inv(&dxs, &mut big_xs, ops);

        let mut big_ys = Vec::with_capacity(n);
        let mut wp = Vec::with_capacity(n);
        let mut wm = Vec::with_capacity(n);
        let mut xwp = Vec::with_capacity(n);
        let mut xwm = Vec::with_capacity(n);
        let mut even_x_to_col = vec![NONE_COL; p as usize];

        for ci in 0..n {
            let bx = big_xs[ci];
            let bx2 = fp.sqr(bx, ops);
            let bx4 = fp.sqr(bx2, ops);
            let by = fp.mul(fp.mul(odd_ys[ci] as u64, even.y0_inv, ops), bx4, ops);
            let yi = even.eval_y_inf(bx, ops);
            let w_plus = fp.sub(by, yi, ops);
            let w_minus = fp.sub(fp.neg(by, ops), yi, ops);
            even_x_to_col[bx as usize] = ci as u32;
            big_ys.push(by);
            wp.push(w_plus);
            wm.push(w_minus);
            xwp.push(fp.mul(bx, w_plus, ops));
            xwm.push(fp.mul(bx, w_minus, ops));
        }

        Self {
            odd_xs,
            odd_col_of_x,
            big_xs,
            big_ys,
            wp,
            wm,
            xwp,
            xwm,
            even_x_to_col,
        }
    }
}

/// Shared Split-Even Padé degree-3 target descent helper (finds 4 individual-log rows
/// coupling `d1` and `d2` into `FB U LP U {reg_col}`).
#[allow(clippy::too_many_arguments)]
fn descend_targets_split_even_pade(
    curve: &Genus3Curve,
    even: &SplitEvenModel,
    efb: &EvenFb,
    reg_col: u32,
    qt: &QuadTable,
    zctx: &ZeroCzCubicCtx,
    d1: &MumfordDiv3,
    _d2: &MumfordDiv3,
    r: u128,
    la_variant: LaVariant,
    tracker: &mut LpTracker,
    rels: &mut Vec<RawRel>,
    ind_rows_added: &mut usize,
    gen_a: &mut u128,
    gen_div: &mut MumfordDiv3,
    tgt_b: &mut u128,
    tgt_div: &mut MumfordDiv3,
    rng: &mut Rng64,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let half = (p - 1) / 2;
    while *ind_rows_added < 4 {
        let is_target_row = (*ind_rows_added) % 2 == 1;
        let mut found = false;
        for _ in 0..512 {
            let (cur_div, alpha_c, beta_c) = if !is_target_row {
                if *gen_a == 0 {
                    *gen_a = rng.gen_nonzero_u128(r);
                    *gen_div = curve.scalar_mul(d1, *gen_a, &mut rec.ind_ops);
                    rec.group_steps += 1;
                } else {
                    *gen_a = add_mod_u128(*gen_a, 1, r);
                    if *gen_a == 0 {
                        *gen_a = 1;
                        *gen_div = *d1;
                    } else {
                        *gen_div = curve.cantor_add(gen_div, d1, &mut rec.ind_ops);
                        rec.group_steps += 1;
                    }
                }
                (*gen_div, *gen_a, 0u128)
            } else {
                *tgt_b = add_mod_u128(*tgt_b, 1, r);
                *tgt_div = curve.cantor_add(tgt_div, d1, &mut rec.ind_ops);
                rec.group_steps += 1;
                (*tgt_div, *tgt_b, 1u128)
            };

            let Some((big_u, big_v)) = even.map_odd_div_to_even(&cur_div, &mut rec.ind_ops) else {
                continue;
            };
            let Some(pade) = even.pade_deg3_residual(&big_u, &big_v, &mut rec.ind_ops) else {
                continue;
            };
            let SplitOutcome::LinearRoots { count, roots } =
                split_divisor_zero_cz(p, pade.res_deg, &pade.res_u, qt, zctx, &mut rec.ind_ops)
            else {
                continue;
            };

            let mut fb_terms = vec![(reg_col, pade.p0_mult)];
            let mut lp_arr = [(0u32, 0i8); 2];
            let mut nlp = 0usize;
            let mut ok = true;
            for &rbx in &roots[..count] {
                let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.ind_ops) else {
                    ok = false;
                    break;
                };
                let Some((ox, oy)) = opt_pt else {
                    continue;
                };
                if oy == 0 {
                    ok = false;
                    break;
                }
                let eps: i8 = if oy <= half { 1 } else { -1 };
                let col = efb.odd_col_of_x[ox as usize];
                if col != NONE_COL {
                    fb_terms.push((col, eps));
                } else if nlp < 2 {
                    if let Some(vid) = tracker.existing(ox as u32) {
                        if la_variant != LaVariant::SpanningTreeGttd
                            || tracker.find(vid) == tracker.find(0)
                        {
                            lp_arr[nlp] = (vid, eps);
                            nlp += 1;
                        } else {
                            ok = false;
                            break;
                        }
                    } else {
                        ok = false;
                        break;
                    }
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let mut rel = RawRel {
                fb: fb_terms,
                lp: lp_arr,
                nlp: nlp as u8,
                tcoef: beta_c % r,
                rhs: neg_mod_u128(alpha_c % r, r),
            };
            rel.canonicalize(Some(r));
            rec.rels_by_lp[rel.nlp as usize] += 1;
            tracker.record(&rel);
            rels.push(rel);
            *ind_rows_added += 1;
            found = true;
            break;
        }
        if !found {
            break;
        }
    }
}

/// Lead R3-L2a: Fused Split-Even (`Y^2 = F_8(X)`) 2-Anchor Padé Gray-Code Sliding-Window Sieve.
/// Sweeps `g_{s,t}(X, Y) = (X + t)(Y - Y_inf(X)) - r_{s,t}(X)` across all 4 Gray-code sign states
/// with `0 fmul` rank-1 FB updates, emitting exact 6-place + `4*[P_base]` relations.
#[allow(clippy::too_many_arguments)]
pub fn solve_split_even_gray_sieve(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    la_variant: LaVariant,
) -> SolveReceipt {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0xE7E2_68A4_2026_1209);

    let mut rec = SolveReceipt {
        method: format!(
            "R3-L2a-SplitEvenGraySieve-{}(c={c_base:.1})",
            la_variant.name()
        ),
        p,
        r_supplied: Some(r),
        seed,
        ..Default::default()
    };

    if !curve.is_valid_divisor(d1, &mut rec.verify_ops)
        || !curve.is_valid_divisor(d2, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid_mumford_divisor");
        rec.finalize_totals();
        return rec;
    }
    if d1.is_identity() {
        rec.rejected_reason = Some("identity_generator");
        rec.finalize_totals();
        return rec;
    }

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let Ok(even) = SplitEvenModel::from_odd_curve(curve, &mut rec.setup_ops) else {
        rec.rejected_reason = Some("split_even_model_failed");
        rec.finalize_totals();
        return rec;
    };
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops);
    let efb = EvenFb::build(
        curve,
        &even,
        fb_size_g3(p, c_base).max(12),
        &qt,
        &mut rec.setup_ops,
    );
    let n_fb = efb.odd_xs.len();
    let reg_col = n_fb as u32;
    let total_fb_cols = n_fb + 1;
    rec.fb_size = total_fb_cols;

    let half_df3 = fp.mul(even.delta_f[3], inv2, &mut rec.setup_ops);
    let half_df2 = fp.mul(even.delta_f[2], inv2, &mut rec.setup_ops);

    let mut st = SieveTable::new(p, n_fb * 2);
    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let mut target_cycles = total_fb_cols + 26 + total_fb_cols / 3;
    let max_families = (p * 12).max(1200);
    let mut families_used = 0u64;

    let mut ind_rows_added = 0usize;
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut tgt_b = 0u128;
    let mut tgt_div = *d2;

    // Reusable work buffers across all 4 Gray-code states:
    let mut cols_act = Vec::with_capacity(n_fb);
    let mut u0_step = Vec::with_capacity(n_fb);
    let mut u1_step = Vec::with_capacity(n_fb);
    let mut v0_step = Vec::with_capacity(n_fb);
    let mut v1_step = Vec::with_capacity(n_fb);
    let mut r1_vals = Vec::with_capacity(n_fb);
    let mut r0_vals = Vec::with_capacity(n_fb);
    let mut dens = Vec::with_capacity(2 * n_fb);
    let mut nums = Vec::with_capacity(2 * n_fb);
    let mut meta: Vec<(u32, bool)> = Vec::with_capacity(2 * n_fb);
    let mut inv_dens = Vec::with_capacity(2 * n_fb);

    while families_used < max_families {
        while families_used < max_families {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
            };
            if avail >= target_cycles {
                break;
            }
            let c0 = rng.gen_range_u64(n_fb as u64) as usize;
            let mut c1 = rng.gen_range_u64(n_fb as u64) as usize;
            while c1 == c0 {
                c1 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let (x0, y0) = (efb.big_xs[c0], efb.big_ys[c0]);
            let (x1, y1) = (efb.big_xs[c1], efb.big_ys[c1]);
            let s01 = fp.add(x0, x1, &mut rec.split_ops);
            let p01 = fp.mul(x0, x1, &mut rec.split_ops);
            let inv_d01 = fp.inv(fp.sub(x0, x1, &mut rec.split_ops), &mut rec.split_ops);

            // Step deltas for Gray-code flip of s0 or s1:
            let neg_2y0 = fp.neg(fp.dbl(y0, &mut rec.split_ops), &mut rec.split_ops);
            let neg_2y1 = fp.neg(fp.dbl(y1, &mut rec.split_ops), &mut rec.split_ops);

            // Precompute basis evaluations L_0(X_c), L_1(X_c) & rank-1 Gray steps ONCE for all 4 states!
            cols_act.clear();
            u0_step.clear();
            u1_step.clear();
            v0_step.clear();
            v1_step.clear();
            r1_vals.clear();
            r0_vals.clear();

            let w0_init = efb.wp[c0];
            let w1_init = efb.wp[c1];
            let x0_w0_init = efb.xwp[c0];
            let x1_w1_init = efb.xwp[c1];

            for (ci, &xc) in efb.big_xs.iter().enumerate().take(n_fb) {
                if ci == c0 || ci == c1 {
                    continue;
                }
                let l0 = fp.mul(
                    fp.sub(xc, x1, &mut rec.split_ops),
                    inv_d01,
                    &mut rec.split_ops,
                );
                let l1 = fp.sub(1, l0, &mut rec.split_ops);
                let u0s = fp.mul(neg_2y0, l0, &mut rec.split_ops);
                let u1s = fp.mul(neg_2y1, l1, &mut rec.split_ops);
                let v0s = fp.mul(x0, u0s, &mut rec.split_ops);
                let v1s = fp.mul(x1, u1s, &mut rec.split_ops);
                let r1_init = fp.add(
                    fp.mul(w0_init, l0, &mut rec.split_ops),
                    fp.mul(w1_init, l1, &mut rec.split_ops),
                    &mut rec.split_ops,
                );
                let r0_init = fp.add(
                    fp.mul(x0_w0_init, l0, &mut rec.split_ops),
                    fp.mul(x1_w1_init, l1, &mut rec.split_ops),
                    &mut rec.split_ops,
                );
                cols_act.push(ci as u32);
                u0_step.push(u0s);
                u1_step.push(u1s);
                v0_step.push(v0s);
                v1_step.push(v1s);
                r1_vals.push(r1_init);
                r0_vals.push(r0_init);
            }
            let k_act = cols_act.len();

            for &(s0, s1, flipped) in &GRAY4 {
                if families_used >= max_families {
                    break;
                }
                let avail_now = match la_variant {
                    LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                    LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => {
                        tracker.total_cycles()
                    }
                };
                if avail_now >= target_cycles {
                    break;
                }

                // Rank-1 Gray-code update of r1_vals and r0_vals: 0 fmul per FB point!!
                if flipped == 0 {
                    if s0 == -1 {
                        for j in 0..k_act {
                            r1_vals[j] = fp.add(r1_vals[j], u0_step[j], &mut rec.split_ops);
                            r0_vals[j] = fp.add(r0_vals[j], v0_step[j], &mut rec.split_ops);
                        }
                    } else {
                        for j in 0..k_act {
                            r1_vals[j] = fp.sub(r1_vals[j], u0_step[j], &mut rec.split_ops);
                            r0_vals[j] = fp.sub(r0_vals[j], v0_step[j], &mut rec.split_ops);
                        }
                    }
                } else if flipped == 1 {
                    if s1 == -1 {
                        for j in 0..k_act {
                            r1_vals[j] = fp.add(r1_vals[j], u1_step[j], &mut rec.split_ops);
                            r0_vals[j] = fp.add(r0_vals[j], v1_step[j], &mut rec.split_ops);
                        }
                    } else {
                        for j in 0..k_act {
                            r1_vals[j] = fp.sub(r1_vals[j], u1_step[j], &mut rec.split_ops);
                            r0_vals[j] = fp.sub(r0_vals[j], v1_step[j], &mut rec.split_ops);
                        }
                    }
                }

                let w0 = if s0 == 1 { efb.wp[c0] } else { efb.wm[c0] };
                let w1 = if s1 == 1 { efb.wp[c1] } else { efb.wm[c1] };
                let x0_w0 = if s0 == 1 { efb.xwp[c0] } else { efb.xwm[c0] };
                let x1_w1 = if s1 == 1 { efb.xwp[c1] } else { efb.xwm[c1] };

                let m1 = fp.mul(
                    fp.sub(w0, w1, &mut rec.split_ops),
                    inv_d01,
                    &mut rec.split_ops,
                );
                let b1 = fp.mul(
                    fp.sub(
                        fp.mul(x0, w1, &mut rec.split_ops),
                        fp.mul(x1, w0, &mut rec.split_ops),
                        &mut rec.split_ops,
                    ),
                    inv_d01,
                    &mut rec.split_ops,
                );
                let m0 = fp.mul(
                    fp.sub(x0_w0, x1_w1, &mut rec.split_ops),
                    inv_d01,
                    &mut rec.split_ops,
                );
                let b0 = fp.neg(fp.mul(p01, m1, &mut rec.split_ops), &mut rec.split_ops);

                // Sieve ALL active FB points with 1 Montgomery batch_inv:
                dens.clear();
                nums.clear();
                meta.clear();
                for j in 0..k_act {
                    let col = cols_act[j];
                    let ci = col as usize;
                    let r1v = r1_vals[j];
                    let r0v = r0_vals[j];

                    let dp = fp.sub(efb.wp[ci], r1v, &mut rec.split_ops);
                    if dp != 0 {
                        dens.push(dp);
                        nums.push(fp.sub(r0v, efb.xwp[ci], &mut rec.split_ops));
                        meta.push((col, false));
                    }
                    let dm = fp.sub(efb.wm[ci], r1v, &mut rec.split_ops);
                    if dm != 0 {
                        dens.push(dm);
                        nums.push(fp.sub(r0v, efb.xwm[ci], &mut rec.split_ops));
                        meta.push((col, true));
                    }
                }
                inv_dens.resize(dens.len(), 0);
                fp.batch_inv(&dens, &mut inv_dens, &mut rec.split_ops);
                for j in 0..dens.len() {
                    let t = fp.mul(nums[j], inv_dens[j], &mut rec.split_ops);
                    let (col, neg) = meta[j];
                    st.push_hit(t, col, neg, 2, &mut rec.split_ops);
                }
                families_used += 1;
                rec.candidate_trials += p;

                // Batch-invert `m = m0 + t*m1` across all >=2-hit candidate buckets:
                let cand_ts = st.cands.clone();
                if !cand_ts.is_empty() {
                    let mut good_ts = Vec::with_capacity(cand_ts.len());
                    let mut m_vals = Vec::with_capacity(cand_ts.len());
                    let mut b_vals = Vec::with_capacity(cand_ts.len());
                    for &t_u32 in &cand_ts {
                        let t = t_u32 as u64;
                        let m = fp.add(m0, fp.mul(t, m1, &mut rec.split_ops), &mut rec.split_ops);
                        if m == 0 {
                            continue;
                        }
                        let b = fp.add(b0, fp.mul(t, b1, &mut rec.split_ops), &mut rec.split_ops);
                        // Skip if (X + t) divides r_t(X) (i.e. b == m * t):
                        if b == fp.mul(m, t, &mut rec.split_ops) {
                            continue;
                        }
                        // Skip if X0 + t == 0 or X1 + t == 0:
                        if fp.add(x0, t, &mut rec.split_ops) == 0
                            || fp.add(x1, t, &mut rec.split_ops) == 0
                        {
                            continue;
                        }
                        good_ts.push(t);
                        m_vals.push(m);
                        b_vals.push(b);
                    }
                    let mut m_invs = vec![0u64; m_vals.len()];
                    fp.batch_inv(&m_vals, &mut m_invs, &mut rec.split_ops);

                    for idx in 0..good_ts.len() {
                        let t = good_ts[idx];
                        let m = m_vals[idx];
                        let b = b_vals[idx];
                        let m_inv = m_invs[idx];
                        let nh = st.cnt[t as usize] as usize;
                        if !(2..=4).contains(&nh) {
                            continue;
                        }
                        let nl = 4 - nh;
                        let mut fb_terms = Vec::with_capacity(3 + nh);
                        fb_terms.push((c0 as u32, s0));
                        fb_terms.push((c1 as u32, s1));
                        fb_terms.push((reg_col, 4)); // exact regulator coeff +4 * [P_base - infty_odd]

                        let mut hit_bxs = Vec::with_capacity(nh);
                        let mut cur = st.head[t as usize];
                        let mut dup = false;
                        while cur != NONE_COL {
                            let nd = st.nodes[cur as usize];
                            let bx = efb.big_xs[nd.col as usize];
                            if hit_bxs.contains(&bx) || fp.add(bx, t, &mut rec.split_ops) == 0 {
                                dup = true;
                                break;
                            }
                            hit_bxs.push(bx);
                            fb_terms.push((nd.col, if nd.neg { -1i8 } else { 1i8 }));
                            cur = nd.next;
                        }
                        if dup {
                            continue;
                        }

                        let mut lp_arr = [(0u32, 0i8); 2];
                        let mut nlp = 0usize;
                        let mut valid = true;

                        if nl > 0 {
                            let b_over_m = fp.mul(b, m_inv, &mut rec.split_ops);
                            let c3_plus_t = fp.add(even.y_inf[3], t, &mut rec.split_ops);
                            let m5 = fp.add(
                                c3_plus_t,
                                fp.mul(
                                    fp.sub(b, half_df3, &mut rec.split_ops),
                                    m_inv,
                                    &mut rec.split_ops,
                                ),
                                &mut rec.split_ops,
                            );
                            let e1 =
                                fp.neg(fp.add(m5, s01, &mut rec.split_ops), &mut rec.split_ops);
                            let mut sum_h = 0u64;
                            for &hbx in &hit_bxs {
                                sum_h = fp.add(sum_h, hbx, &mut rec.split_ops);
                            }
                            let s_rem = fp.sub(e1, sum_h, &mut rec.split_ops);
                            let rem_bxs = if nl == 1 {
                                vec![s_rem]
                            } else {
                                let num_d = fp.add(
                                    half_df2,
                                    fp.mul(t, even.delta_f[3], &mut rec.split_ops),
                                    &mut rec.split_ops,
                                );
                                let m4 = fp.sub(
                                    fp.add(
                                        fp.add(
                                            even.y_inf[2],
                                            fp.mul(c3_plus_t, b_over_m, &mut rec.split_ops),
                                            &mut rec.split_ops,
                                        ),
                                        fp.mul(t, even.y_inf[3], &mut rec.split_ops),
                                        &mut rec.split_ops,
                                    ),
                                    fp.mul(num_d, m_inv, &mut rec.split_ops),
                                    &mut rec.split_ops,
                                );
                                let e2 = fp.sub(
                                    fp.sub(m4, p01, &mut rec.split_ops),
                                    fp.mul(s01, e1, &mut rec.split_ops),
                                    &mut rec.split_ops,
                                );
                                let prod_h = fp.mul(hit_bxs[0], hit_bxs[1], &mut rec.split_ops);
                                let p_rem = fp.sub(
                                    fp.sub(e2, prod_h, &mut rec.split_ops),
                                    fp.mul(sum_h, s_rem, &mut rec.split_ops),
                                    &mut rec.split_ops,
                                );
                                let Some((r1, r2)) = solve_quadratic(
                                    fp,
                                    fp.neg(s_rem, &mut rec.split_ops),
                                    p_rem,
                                    inv2,
                                    &qt,
                                    &mut rec.split_ops,
                                ) else {
                                    continue;
                                };
                                vec![r1, r2]
                            };

                            for rbx in rem_bxs {
                                if rbx == x0 || rbx == x1 || hit_bxs.contains(&rbx) {
                                    valid = false;
                                    break;
                                }
                                if rbx == 0 {
                                    continue; // maps to infty_odd
                                }
                                if efb.even_x_to_col[rbx as usize] != NONE_COL {
                                    valid = false;
                                    break;
                                }
                                let bx_den = fp.add(rbx, t, &mut rec.split_ops);
                                if bx_den == 0 {
                                    valid = false;
                                    break;
                                }
                                let r_val = fp.add(
                                    fp.mul(m, rbx, &mut rec.split_ops),
                                    b,
                                    &mut rec.split_ops,
                                );
                                let by = fp.add(
                                    even.eval_y_inf(rbx, &mut rec.split_ops),
                                    fp.mul(
                                        r_val,
                                        fp.inv(bx_den, &mut rec.split_ops),
                                        &mut rec.split_ops,
                                    ),
                                    &mut rec.split_ops,
                                );
                                if let Some((ox, oy)) =
                                    even.even_to_odd_point(rbx, by, &mut rec.split_ops)
                                {
                                    if oy == 0 {
                                        valid = false;
                                        break;
                                    }
                                    let eps: i8 = if oy <= half { 1 } else { -1 };
                                    lp_arr[nlp] = (tracker.get_or_insert(ox as u32), eps);
                                    nlp += 1;
                                }
                            }
                        }

                        if !valid {
                            continue;
                        }
                        rec.raw_splits += 1;
                        let mut rel = RawRel {
                            fb: fb_terms,
                            lp: lp_arr,
                            nlp: nlp as u8,
                            tcoef: 0,
                            rhs: 0,
                        };
                        rel.canonicalize(Some(r));
                        if !rel.fb.is_empty() || rel.nlp > 0 {
                            rec.rels_by_lp[rel.nlp as usize] += 1;
                            tracker.record(&rel);
                            rels.push(rel);
                        }
                    }
                }
                st.clear();
            }
        }

        descend_targets_split_even_pade(
            curve,
            &even,
            &efb,
            reg_col,
            &qt,
            &zctx,
            d1,
            d2,
            r,
            la_variant,
            &mut tracker,
            &mut rels,
            &mut ind_rows_added,
            &mut gen_a,
            &mut gen_div,
            &mut tgt_b,
            &mut tgt_div,
            &mut rng,
            &mut rec,
        );

        rec.la_attempts += 1;
        let (cand_opt, stats) = solve_relation_system(
            la_variant,
            &rels,
            total_fb_cols,
            tracker.n_verts(),
            r,
            &mut rng,
            &mut rec.la_ops,
        );
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
                rec.recovered_d = Some(d_hat);
                rec.verified = true;
                rec.relations_collected = rels.len();
                rec.finalize_totals();
                return rec;
            }
        }
        target_cycles += (total_fb_cols / 3).max(16);
        ind_rows_added = ind_rows_added.saturating_sub(2);
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("split_even_gray_sieve_budget_exhausted");
    rec.finalize_totals();
    rec
}

/// Lead R3-L2b: Fused Split-Even (`Y^2 = F_8(X)`) Pure Degree-`<= 3` Gray-Code Padé Norm.
/// Fixes `(X_0, X_1, X_2)` (`U(X)` invariant!) and sweeps all 8 binary-reflected Gray-code sign
/// states `(s_0, s_1, s_2) in {+-1}^3`, updating `V_s(X)` with `0 fmul` Lagrange basis additions
/// and evaluating exact `deg <= 3` Padé residuals (`4x` higher `(1,1,1)` smoothness than deg-4!).
#[allow(clippy::too_many_arguments)]
pub fn solve_split_even_gray_pade_deg3(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    la_variant: LaVariant,
) -> SolveReceipt {
    let p = curve.p;
    let fp = Fp::new(p);
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0x9AD3_68A8_2026_1209);

    let mut rec = SolveReceipt {
        method: format!(
            "R3-L2b-SplitEvenGrayPadeDeg3-{}(c={c_base:.1})",
            la_variant.name()
        ),
        p,
        r_supplied: Some(r),
        seed,
        ..Default::default()
    };

    if !curve.is_valid_divisor(d1, &mut rec.verify_ops)
        || !curve.is_valid_divisor(d2, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid_mumford_divisor");
        rec.finalize_totals();
        return rec;
    }

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let Ok(even) = SplitEvenModel::from_odd_curve(curve, &mut rec.setup_ops) else {
        rec.rejected_reason = Some("split_even_model_failed");
        rec.finalize_totals();
        return rec;
    };
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops);
    let efb = EvenFb::build(
        curve,
        &even,
        fb_size_g3(p, c_base).max(12),
        &qt,
        &mut rec.setup_ops,
    );
    let n_fb = efb.odd_xs.len();
    let reg_col = n_fb as u32;
    let total_fb_cols = n_fb + 1;
    rec.fb_size = total_fb_cols;

    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let mut target_cycles = total_fb_cols + 26 + total_fb_cols / 3;
    let max_trials = (p * 32).max(4000);
    let mut trials = 0u64;

    let mut ind_rows_added = 0usize;
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut tgt_b = 0u128;
    let mut tgt_div = *d2;

    while trials < max_trials {
        while trials < max_trials {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
            };
            if avail >= target_cycles {
                break;
            }
            let c0 = rng.gen_range_u64(n_fb as u64) as usize;
            let mut c1 = rng.gen_range_u64(n_fb as u64) as usize;
            while c1 == c0 {
                c1 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let mut c2 = rng.gen_range_u64(n_fb as u64) as usize;
            while c2 == c0 || c2 == c1 {
                c2 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let cols = [c0 as u32, c1 as u32, c2 as u32];
            let (x0, x1, x2) = (efb.big_xs[c0], efb.big_xs[c1], efb.big_xs[c2]);
            let (y0, y1, y2) = (efb.big_ys[c0], efb.big_ys[c1], efb.big_ys[c2]);

            // U(X) = (X - X0)(X - X1)(X - X2) and Lagrange basis polynomials L_k(X) precomputed ONCE!
            let s01 = fp.add(x0, x1, &mut rec.split_ops);
            let p01 = fp.mul(x0, x1, &mut rec.split_ops);
            let u2 = fp.neg(fp.add(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u1 = fp.add(p01, fp.mul(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u0 = fp.neg(fp.mul(p01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let big_u = [u0, u1, u2];

            let d01 = fp.sub(x0, x1, &mut rec.split_ops);
            let d02 = fp.sub(x0, x2, &mut rec.split_ops);
            let d12 = fp.sub(x1, x2, &mut rec.split_ops);
            let inv_all = fp.inv(
                fp.mul(
                    fp.mul(d01, d02, &mut rec.split_ops),
                    d12,
                    &mut rec.split_ops,
                ),
                &mut rec.split_ops,
            );
            let s12 = fp.add(x1, x2, &mut rec.split_ops);
            let p12 = fp.mul(x1, x2, &mut rec.split_ops);
            let s02 = fp.add(x0, x2, &mut rec.split_ops);
            let p02 = fp.mul(x0, x2, &mut rec.split_ops);

            // Step polynomials `delta_k(X) = -2 * y_k * L_k(X)` for Gray-code flip of sign k:
            let a0 = fp.mul(
                y0,
                fp.mul(d12, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let a1 = fp.mul(
                y1,
                fp.neg(fp.mul(d02, inv_all, &mut rec.split_ops), &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let a2 = fp.mul(
                y2,
                fp.mul(d01, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );

            let poly_k = [
                [
                    fp.mul(a0, p12, &mut rec.split_ops),
                    fp.neg(fp.mul(a0, s12, &mut rec.split_ops), &mut rec.split_ops),
                    a0,
                ],
                [
                    fp.mul(a1, p02, &mut rec.split_ops),
                    fp.neg(fp.mul(a1, s02, &mut rec.split_ops), &mut rec.split_ops),
                    a1,
                ],
                [
                    fp.mul(a2, p01, &mut rec.split_ops),
                    fp.neg(fp.mul(a2, s01, &mut rec.split_ops), &mut rec.split_ops),
                    a2,
                ],
            ];
            let step_k = [
                [
                    fp.dbl(poly_k[0][0], &mut rec.split_ops),
                    fp.dbl(poly_k[0][1], &mut rec.split_ops),
                    fp.dbl(poly_k[0][2], &mut rec.split_ops),
                ],
                [
                    fp.dbl(poly_k[1][0], &mut rec.split_ops),
                    fp.dbl(poly_k[1][1], &mut rec.split_ops),
                    fp.dbl(poly_k[1][2], &mut rec.split_ops),
                ],
                [
                    fp.dbl(poly_k[2][0], &mut rec.split_ops),
                    fp.dbl(poly_k[2][1], &mut rec.split_ops),
                    fp.dbl(poly_k[2][2], &mut rec.split_ops),
                ],
            ];

            let mut big_v = [
                fp.add(
                    fp.add(poly_k[0][0], poly_k[1][0], &mut rec.split_ops),
                    poly_k[2][0],
                    &mut rec.split_ops,
                ),
                fp.add(
                    fp.add(poly_k[0][1], poly_k[1][1], &mut rec.split_ops),
                    poly_k[2][1],
                    &mut rec.split_ops,
                ),
                fp.add(
                    fp.add(poly_k[0][2], poly_k[1][2], &mut rec.split_ops),
                    poly_k[2][2],
                    &mut rec.split_ops,
                ),
            ];

            for &(s0, s1, s2, flipped) in &GRAY8 {
                if trials >= max_trials {
                    break;
                }
                let avail_now = match la_variant {
                    LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                    LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => {
                        tracker.total_cycles()
                    }
                };
                if avail_now >= target_cycles {
                    break;
                }

                // 0-fmul Gray-code update of V_s(X)!
                if flipped < 3 {
                    let fk = flipped as usize;
                    let new_sign = [s0, s1, s2][fk];
                    if new_sign == -1 {
                        for d in 0..3 {
                            big_v[d] = fp.sub(big_v[d], step_k[fk][d], &mut rec.split_ops);
                        }
                    } else {
                        for d in 0..3 {
                            big_v[d] = fp.add(big_v[d], step_k[fk][d], &mut rec.split_ops);
                        }
                    }
                }

                trials += 1;
                rec.candidate_trials += 1;
                let Some(pade) = even.pade_deg3_residual(&big_u, &big_v, &mut rec.split_ops) else {
                    continue;
                };
                let SplitOutcome::LinearRoots { count, roots } = split_divisor_zero_cz(
                    p,
                    pade.res_deg,
                    &pade.res_u,
                    &qt,
                    &zctx,
                    &mut rec.split_ops,
                ) else {
                    continue;
                };

                let mut fb_terms = vec![
                    (cols[0], s0),
                    (cols[1], s1),
                    (cols[2], s2),
                    (reg_col, pade.p0_mult),
                ];
                let mut lp_arr = [(0u32, 0i8); 2];
                let mut nlp = 0usize;
                let mut ok = true;
                for &rbx in &roots[..count] {
                    let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.split_ops)
                    else {
                        ok = false;
                        break;
                    };
                    let Some((ox, oy)) = opt_pt else {
                        continue;
                    };
                    if oy == 0 {
                        ok = false;
                        break;
                    }
                    let eps: i8 = if oy <= half { 1 } else { -1 };
                    let col = efb.odd_col_of_x[ox as usize];
                    if col != NONE_COL {
                        fb_terms.push((col, eps));
                    } else if nlp < 2 {
                        lp_arr[nlp] = (tracker.get_or_insert(ox as u32), eps);
                        nlp += 1;
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                rec.raw_splits += 1;
                let mut rel = RawRel {
                    fb: fb_terms,
                    lp: lp_arr,
                    nlp: nlp as u8,
                    tcoef: 0,
                    rhs: 0,
                };
                rel.canonicalize(Some(r));
                if !rel.fb.is_empty() || rel.nlp > 0 {
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record(&rel);
                    rels.push(rel);
                }
            }
        }

        descend_targets_split_even_pade(
            curve,
            &even,
            &efb,
            reg_col,
            &qt,
            &zctx,
            d1,
            d2,
            r,
            la_variant,
            &mut tracker,
            &mut rels,
            &mut ind_rows_added,
            &mut gen_a,
            &mut gen_div,
            &mut tgt_b,
            &mut tgt_div,
            &mut rng,
            &mut rec,
        );

        rec.la_attempts += 1;
        let (cand_opt, stats) = solve_relation_system(
            la_variant,
            &rels,
            total_fb_cols,
            tracker.n_verts(),
            r,
            &mut rng,
            &mut rec.la_ops,
        );
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
                rec.recovered_d = Some(d_hat);
                rec.verified = true;
                rec.relations_collected = rels.len();
                rec.finalize_totals();
                return rec;
            }
        }
        target_cycles += (total_fb_cols / 3).max(16);
        ind_rows_added = ind_rows_added.saturating_sub(2);
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("split_even_gray_pade_deg3_budget_exhausted");
    rec.finalize_totals();
    rec
}
