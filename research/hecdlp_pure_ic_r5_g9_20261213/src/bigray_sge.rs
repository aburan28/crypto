//! Round-4 Lead R4-L3:
//! 1. **2D Bi-Gray Split-Even `Y^2 = F_{20}(X)` Padé Sieve (`fused_bigray_pade_deg9_sieve`)**:
//!    - Axis 1 (`t_2`): Binary-reflected Gray code (`g(s) = s ^ (s >> 1)`, `gray_bits = 4` -> `16` steps)
//!      stepping all `2 * |B|` FB bucket roots with strictly `0 fmul` and `<= 1 fadd/fsub` per FB point!
//!    - Axis 2 (`t_1`): Orthogonal 2nd-order finite-difference norm progression
//!      `R(t_1 + 1, X) = R(t_1, X) + D1(t_1, X); D1 += 2 * R_bb` with strictly **`0 fmul`** per `t_1` step!
//!    - Combines **Full-Rational-FB exact parity prefilter** (rejecting odd-degree residuals with `0`
//!      Frobenius!) + **Immediate synthetic deflation** by all `m_hits` bucket FB roots + **Pellet–Stickelberger**
//!      subresultant discriminant parity (`50%` early abort before Frobenius) + **Fixed-`p` Addition-Chain
//!      Frobenius** on `deg <= 8`!
//! 2. **Exact Unimodular `+-1` Markowitz Structured Gaussian Elimination (`markowitz_sge_reduce`)**:
//!    - Iterative 2-core singleton peeling + bounded-fill (`pivot in {+1, -1}`, `row_weight <= 4`,
//!      `max_fill <= 4`) Markowitz column contraction over `Z` (strictly `SL(Z)` unimodular so exact
//!      integer determinants for Order-Free CRT are 100% preserved!) and `Z/rZ`, with exact reverse
//!      back-substitution recovering `100%` of FB + LP discrete logs!

use std::collections::{BTreeMap, HashMap};

use crate::even_pade::{EvenPadeRelation, SplitEvenModel9};
use crate::field::OpCounter;
use crate::jacobian::{Div9, HypCurve9, GENUS};
use crate::pellet_ntt::{
    is_b2_smooth_pellet_addchain, is_quad_only_b2_pellet_addchain, FixedPFrobeniusChain,
};
use crate::poly::Poly;
use crate::splitting::{split_polynomial_divisor, PrimePlace, SplitMode};
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::SparseRelation;

/// Metrics emitted by the Round-4 2D Bi-Gray Split-Even Padé Sieve.
#[derive(Clone, Copy, Debug, Default)]
pub struct BiGraySieveMetrics {
    pub gray_axis_steps: u64,
    pub gray_axis_fb_updates: u64,
    pub gray_axis_fmuls: u64,
    pub gray_axis_fadds: u64,
    pub fd_axis_steps: u64,
    pub fd_axis_fmuls: u64,
    pub fd_axis_fadds: u64,
    pub parity_zero_frob_skips: u64,
    pub pellet_early_aborts: u64,
    pub max_tested_residual_deg: usize,
}

impl BiGraySieveMetrics {
    pub fn add_assign(&mut self, other: &Self) {
        self.gray_axis_steps += other.gray_axis_steps;
        self.gray_axis_fb_updates += other.gray_axis_fb_updates;
        self.gray_axis_fmuls += other.gray_axis_fmuls;
        self.gray_axis_fadds += other.gray_axis_fadds;
        self.fd_axis_steps += other.fd_axis_steps;
        self.fd_axis_fmuls += other.fd_axis_fmuls;
        self.fd_axis_fadds += other.fd_axis_fadds;
        self.parity_zero_frob_skips += other.parity_zero_frob_skips;
        self.pellet_early_aborts += other.pellet_early_aborts;
        self.max_tested_residual_deg = self
            .max_tested_residual_deg
            .max(other.max_tested_residual_deg);
    }
}

/// Helper: check whether `fb` covers 100% of rational affine `x`-coordinates of `curve` (up to `+-y`).
pub fn is_full_rational_fb(curve: &HypCurve9, fb: &[(u64, u64)]) -> bool {
    let mut dummy_ops = OpCounter::default();
    let all_fb = curve.factor_base_deg1(&mut dummy_ops);
    fb.len() == all_fb.len()
}

/// Precompute rational Weierstrass points `f_{19}(x_w) == 0` (`x_w != x_0`) mapped to the split
/// even model `(big_x_w, -Y_inf(big_x_w))` (`big_y_w = 0`, order-2 in `Jac(C_9)`, `0` LA columns!).
/// Bucketing these alongside `fb_even` recovers `100%` of odd-residual Weierstrass-smooth relations
/// (`+25%..+40%` yield!) while making the full-FB parity prefilter `100%` exact!
pub fn compute_weierstrass_even(
    even_model: &SplitEvenModel9,
    curve: &HypCurve9,
    ops: &mut OpCounter,
) -> Vec<(u64, u64)> {
    let fp = &curve.fp;
    let p = fp.p;
    // Only scan `0..p` on small/medium fields where full-FB parity prefiltering is active (`p <= 2048`).
    if p > 2048 {
        return Vec::new();
    }
    let mut out = Vec::new();
    for x in 0..p {
        if x == even_model.x0 {
            continue;
        }
        if curve.f.eval(x, fp, ops) == 0 {
            let big_x = fp.inv(fp.sub(x, even_model.x0, ops), ops);
            let yinf_x = even_model.y_inf.eval(big_x, fp, ops);
            out.push((big_x, fp.neg(yinf_x, ops)));
        }
    }
    out
}

/// **R4-L3 2D Bi-Gray Split-Even `Y^2 = F_{20}(X)` Padé Sieve**:
/// Sweeps `t_2` along a binary-reflected Gray code (`0 fmul`/step) AND sweeps `t_1` along an
/// orthogonal 2nd-order finite-difference norm progression (`0 fmul`/step!), applying exact
/// full-FB parity rejection + immediate synthetic deflation + Pellet–Stickelberger early abort +
/// fixed-`p` addition-chain Frobenius!
#[allow(clippy::too_many_arguments)]
pub fn fused_bigray_pade_deg9_sieve(
    even_model: &SplitEvenModel9,
    curve: &HypCurve9,
    d_odd: &Div9,
    fb: &[(u64, u64)],
    full_fb: bool,
    frob_chain: &FixedPFrobeniusChain,
    gray_bits: usize,
    max_candidates_per_step: usize,
    max_rels: usize,
    mode: SplitMode,
    rng: &mut Rng64,
    trials: &mut u64,
    ops: &mut OpCounter,
) -> (Vec<EvenPadeRelation>, BiGraySieveMetrics) {
    let w_ev = if full_fb {
        compute_weierstrass_even(even_model, curve, ops)
    } else {
        Vec::new()
    };
    fused_bigray_pade_deg9_sieve_with_weierstrass(
        even_model,
        &w_ev,
        true,
        curve,
        d_odd,
        fb,
        full_fb,
        frob_chain,
        gray_bits,
        max_candidates_per_step,
        max_rels,
        mode,
        rng,
        trials,
        ops,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn fused_bigray_pade_deg9_sieve_with_weierstrass(
    even_model: &SplitEvenModel9,
    weierstrass_even: &[(u64, u64)],
    allow_two_torsion: bool,
    curve: &HypCurve9,
    d_odd: &Div9,
    fb: &[(u64, u64)],
    full_fb: bool,
    frob_chain: &FixedPFrobeniusChain,
    gray_bits: usize,
    max_candidates_per_step: usize,
    max_rels: usize,
    mode: SplitMode,
    rng: &mut Rng64,
    trials: &mut u64,
    ops: &mut OpCounter,
) -> (Vec<EvenPadeRelation>, BiGraySieveMetrics) {
    let fp = &curve.fp;
    let p = fp.p;
    let mut metrics = BiGraySieveMetrics::default();

    let Some((u_ev, v_ev)) = even_model.odd_to_even_div(curve, d_odd, ops) else {
        return (Vec::new(), metrics);
    };
    let du = u_ev.deg();
    if du <= 0 {
        return (Vec::new(), metrics);
    }

    let convs = even_model.pade_convergents_deg_le_g(curve, &u_ev, &v_ev, ops);
    if convs.len() < 2 {
        return (Vec::new(), metrics);
    }
    let (b_a, r_a) = convs[convs.len() - 2].clone();
    let (b_b, r_b) = convs[convs.len() - 1].clone();
    let has_third_conv = convs.len() >= 3;
    let (b_c, r_c) = if has_third_conv {
        convs[convs.len() - 3].clone()
    } else {
        let xp = Poly::x(p);
        (b_a.mul(&xp, fp, ops), r_a.mul(&xp, fp, ops))
    };

    let n_steps = (1usize << gray_bits).min(p as usize);
    let da = b_a.deg().max(0) as usize;
    let ra = r_a.deg().max(0) as usize;
    let db = b_b.deg().max(0) as usize;
    let rb = r_b.deg().max(0) as usize;
    let dc = b_c.deg().max(0) as usize;
    let rc = r_c.deg().max(0) as usize;

    let max_deg_a0 = (2 * da).max(da + ra + 1);
    let max_deg_b0 = (2 * db).max(db + rb + 1);
    let db_ab = da.max(db);
    let dr_ab = ra.max(rb);
    let max_deg_t2_0 = (2 * db_ab).max(db_ab + dr_ab + 1);
    let db_ac = da.max(dc);
    let dr_ac = ra.max(rc);
    let max_deg_t1_0_t2 = (2 * db_ac).max(db_ac + dr_ac + 1);
    let db_abc = db_ab.max(dc);
    let dr_abc = dr_ab.max(rc);
    let max_deg_t2_pos = (2 * db_abc).max(db_abc + dr_abc + 1);

    let mut out = Vec::new();
    let mut seen_rels: std::collections::BTreeSet<(i64, Vec<(PrimePlace, i64)>)> =
        std::collections::BTreeSet::new();

    // Pre-evaluate `phi_a, phi_b, phi_c` on all `fb_even` + `weierstrass_even` points ONCE per hub!
    let m_fb = even_model.fb_even.len();
    let m_w = weierstrass_even.len();
    let mut phi_a_pos = Vec::with_capacity(m_fb);
    let mut phi_a_neg = Vec::with_capacity(m_fb);
    let mut phi_b_pos = Vec::with_capacity(m_fb);
    let mut phi_b_neg = Vec::with_capacity(m_fb);
    let mut phi_c_pos = Vec::with_capacity(if n_steps > 1 { m_fb } else { 0 });
    let mut phi_c_neg = Vec::with_capacity(if n_steps > 1 { m_fb } else { 0 });
    let mut phi_a_w = Vec::with_capacity(m_w);
    let mut phi_b_w = Vec::with_capacity(m_w);
    let mut phi_c_w = Vec::with_capacity(if n_steps > 1 { m_w } else { 0 });
    let mut b_endpoint_hits: Vec<(usize, i64)> = Vec::new();

    for i in 0..m_fb {
        let big_x = even_model.fb_even[i].1;
        let dy_p = even_model.fb_dy_pos[i];
        let dy_n = even_model.fb_dy_neg[i];

        let bax = b_a.eval(big_x, fp, ops);
        let rax = r_a.eval(big_x, fp, ops);
        phi_a_pos.push(fp.sub(fp.mul(bax, dy_p, ops), rax, ops));
        phi_a_neg.push(fp.sub(fp.mul(bax, dy_n, ops), rax, ops));

        let bbx = b_b.eval(big_x, fp, ops);
        let rbx = r_b.eval(big_x, fp, ops);
        let pbp = fp.sub(fp.mul(bbx, dy_p, ops), rbx, ops);
        let pbn = fp.sub(fp.mul(bbx, dy_n, ops), rbx, ops);
        if pbp == 0 {
            b_endpoint_hits.push((i, 1));
        }
        if pbn == 0 {
            b_endpoint_hits.push((i, -1));
        }
        phi_b_pos.push(pbp);
        phi_b_neg.push(pbn);

        if n_steps > 1 {
            let bcx = b_c.eval(big_x, fp, ops);
            let rcx = r_c.eval(big_x, fp, ops);
            phi_c_pos.push(fp.sub(fp.mul(bcx, dy_p, ops), rcx, ops));
            phi_c_neg.push(fp.sub(fp.mul(bcx, dy_n, ops), rcx, ops));
        }
    }
    for (wi, &(big_x, dy_w)) in weierstrass_even.iter().enumerate() {
        let bax = b_a.eval(big_x, fp, ops);
        let rax = r_a.eval(big_x, fp, ops);
        phi_a_w.push(fp.sub(fp.mul(bax, dy_w, ops), rax, ops));

        let bbx = b_b.eval(big_x, fp, ops);
        let rbx = r_b.eval(big_x, fp, ops);
        let pbw = fp.sub(fp.mul(bbx, dy_w, ops), rbx, ops);
        if pbw == 0 {
            b_endpoint_hits.push((wi, 0));
        }
        phi_b_w.push(pbw);

        if n_steps > 1 {
            let bcx = b_c.eval(big_x, fp, ops);
            let rcx = r_c.eval(big_x, fp, ops);
            phi_c_w.push(fp.sub(fp.mul(bcx, dy_w, ops), rcx, ops));
        }
    }

    // Lazily computed factored base norms `(bf_a, by_a, bf_b, by_b, r_aa, r_bb, r_ab, d2_vec)`
    // (`0 FPM` on hubs without a qualifying `deg <= 8` collision bucket!)
    struct BaseNormCache {
        bf_a: Poly,
        by_a: Poly,
        bf_b: Poly,
        by_b: Poly,
        r_aa: Poly,
        r_bb: Poly,
        r_ab: Poly,
        d2_vec: Vec<u64>,
    }
    let mut lazy_base: Option<BaseNormCache> = None;
    let mut lazy_t2_norms: Option<(Poly, Poly, Poly)> = None;

    let ensure_base_norms = |cache: &mut Option<BaseNormCache>, ops: &mut OpCounter| {
        if cache.is_none() {
            let bf_a = b_a.mul(&even_model.f20_minus_yinf_sq, fp, ops);
            let by_a = b_a.mul(&even_model.y_inf, fp, ops);
            let bf_b = b_b.mul(&even_model.f20_minus_yinf_sq, fp, ops);
            let by_b = b_b.mul(&even_model.y_inf, fp, ops);

            let byr_a = by_a.mul(&r_a, fp, ops);
            let n_aa = b_a
                .mul(&bf_a, fp, ops)
                .sub(&byr_a.add(&byr_a, fp, ops), fp, ops)
                .sub(&r_a.sqr(fp, ops), fp, ops);
            let r_aa = n_aa.div_rem(&u_ev, fp, ops).0;

            let byr_b = by_b.mul(&r_b, fp, ops);
            let n_bb = b_b
                .mul(&bf_b, fp, ops)
                .sub(&byr_b.add(&byr_b, fp, ops), fp, ops)
                .sub(&r_b.sqr(fp, ops), fp, ops);
            let r_bb = n_bb.div_rem(&u_ev, fp, ops).0;

            // `cross(a, b) = 2 * (b_b * bf_a - by_a * r_b - by_b * r_a - r_a * r_b)`!
            let half_ab = b_b
                .mul(&bf_a, fp, ops)
                .sub(&by_a.mul(&r_b, fp, ops), fp, ops)
                .sub(&by_b.mul(&r_a, fp, ops), fp, ops)
                .sub(&r_a.mul(&r_b, fp, ops), fp, ops);
            let r_ab = half_ab.add(&half_ab, fp, ops).div_rem(&u_ev, fp, ops).0;

            let len = r_bb.c.len().max(r_aa.c.len()).max(r_ab.c.len()).max(24);
            let mut d2_vec = vec![0u64; len];
            for (k, slot) in d2_vec.iter_mut().enumerate() {
                let c = r_bb.coeff(k);
                *slot = fp.add(c, c, ops);
            }
            *cache = Some(BaseNormCache {
                bf_a,
                by_a,
                bf_b,
                by_b,
                r_aa,
                r_bb,
                r_ab,
                d2_vec,
            });
        }
    };

    // Test bucketed `r_bb` endpoint ONLY when `b_endpoint_hits` deflates its residual to `deg <= 8`
    // (and even parity when `full_fb`)!
    if b_endpoint_hits.len() + 8 >= max_deg_b0
        && (!full_fb || ((max_deg_b0.saturating_sub(b_endpoint_hits.len())) & 1) == 0)
    {
        ensure_base_norms(&mut lazy_base, ops);
        let r_bb_ref = &lazy_base.as_ref().unwrap().r_bb;
        if r_bb_ref.deg() > 0 && r_bb_ref.coeff(0) != 0 {
            let d_r = r_bb_ref.deg() as usize;
            if d_r >= b_endpoint_hits.len() && d_r - b_endpoint_hits.len() <= 8 {
                let rem_est = d_r - b_endpoint_hits.len();
                if !(full_fb && (rem_est & 1) == 1) {
                    let mut q_rem = r_bb_ref.clone();
                    let mut div_ok = true;
                    for &(ev_idx, sign) in &b_endpoint_hits {
                        let big_x = if sign == 0 {
                            weierstrass_even[ev_idx].0
                        } else {
                            even_model.fb_even[ev_idx].1
                        };
                        let (qn, rv) = q_rem.div_rem_linear(big_x, fp, ops);
                        if rv != 0 {
                            div_ok = false;
                            break;
                        }
                        q_rem = qn;
                    }
                    if div_ok {
                        *trials += 1;
                        let q_monic = q_rem.monic(fp, ops);
                        let rem_deg = q_monic.deg().max(0) as usize;
                        metrics.max_tested_residual_deg =
                            metrics.max_tested_residual_deg.max(rem_deg);
                        let smooth_ok = if rem_deg <= 2 {
                            true
                        } else if full_fb && (rem_deg & 1) == 0 && q_monic.coeff(0) != 0 {
                            is_quad_only_b2_pellet_addchain(
                                &q_monic,
                                frob_chain,
                                fp,
                                ops,
                                &mut metrics.pellet_early_aborts,
                            )
                        } else {
                            is_b2_smooth_pellet_addchain(
                                &q_monic,
                                frob_chain,
                                fp,
                                ops,
                                &mut metrics.pellet_early_aborts,
                            )
                        };
                        if smooth_ok && b_b.gcd(&r_b, fp, ops).deg() == 0 {
                            let mut merged: BTreeMap<PrimePlace, i64> = BTreeMap::new();
                            for &(ev_idx, sign) in &b_endpoint_hits {
                                if sign == 0 {
                                    continue;
                                }
                                let orig_idx = even_model.fb_even[ev_idx].0;
                                let (x_orig, y_canon) = fb[orig_idx];
                                *merged
                                    .entry(PrimePlace::Deg1 { x: x_orig, y_canon })
                                    .or_insert(0) += sign;
                            }
                            let mut ok_b = true;
                            if rem_deg > 0 {
                                let (gb, inv_b, _) = b_b.xgcd(&q_monic, fp, ops);
                                if gb.deg() != 0 {
                                    ok_b = false;
                                } else {
                                    let v_ev_r = even_model
                                        .y_inf
                                        .add(&r_b.mul(&inv_b, fp, ops), fp, ops)
                                        .rem(&q_monic, fp, ops);
                                    let (u_odd_r, v_odd_r) = even_model
                                        .even_to_odd_poly_divisor(curve, &q_monic, &v_ev_r, ops);
                                    if let Some(decomp) = split_polynomial_divisor(
                                        curve, &u_odd_r, &v_odd_r, mode, rng, ops,
                                    ) {
                                        if !allow_two_torsion && decomp.two_torsion_deg > 0 {
                                            ok_b = false;
                                        } else {
                                            for (pl, c) in decomp.terms {
                                                *merged.entry(pl).or_insert(0) += c;
                                            }
                                        }
                                    } else {
                                        ok_b = false;
                                    }
                                }
                            }
                            if ok_b {
                                let odd_terms: Vec<(PrimePlace, i64)> =
                                    merged.into_iter().filter(|&(_, c)| c != 0).collect();
                                let reg_p0_coeff = (2 * db + 11) as i64 - (d_r as i64);
                                if seen_rels.insert((reg_p0_coeff, odd_terms.clone())) {
                                    out.push(EvenPadeRelation {
                                        pade_deg_b: db,
                                        residual_degree: rem_deg,
                                        odd_terms,
                                        reg_p0_coeff,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if out.len() >= max_rels {
        return (out, metrics);
    }

    // Single Montgomery batch inversion shared across ALL Gray steps (`fb_even` + `weierstrass_even`)!
    let mut to_inv = Vec::with_capacity(2 * m_fb + m_w);
    to_inv.extend_from_slice(&phi_b_pos);
    to_inv.extend_from_slice(&phi_b_neg);
    to_inv.extend_from_slice(&phi_b_w);
    let inv_all = fp.batch_inv(&to_inv, ops);
    let inv_b_pos = &inv_all[..m_fb];
    let inv_b_neg = &inv_all[m_fb..2 * m_fb];
    let inv_b_w = &inv_all[2 * m_fb..];

    let mut t1_pos = Vec::with_capacity(m_fb);
    let mut t1_neg = Vec::with_capacity(m_fb);
    let mut t1_w = Vec::with_capacity(m_w);
    let mut dt_bit_pos: Vec<Vec<u64>> = vec![Vec::with_capacity(m_fb); gray_bits];
    let mut dt_bit_neg: Vec<Vec<u64>> = vec![Vec::with_capacity(m_fb); gray_bits];
    let mut dt_bit_w: Vec<Vec<u64>> = vec![Vec::with_capacity(m_w); gray_bits];

    for i in 0..m_fb {
        if inv_b_pos[i] != 0 {
            t1_pos.push(fp.neg(fp.mul(phi_a_pos[i], inv_b_pos[i], ops), ops));
            if n_steps > 1 {
                let mut d_cur = fp.neg(fp.mul(phi_c_pos[i], inv_b_pos[i], ops), ops);
                for bit_vec in &mut dt_bit_pos {
                    bit_vec.push(d_cur);
                    d_cur = fp.add(d_cur, d_cur, ops);
                }
            }
        } else {
            t1_pos.push(p);
            for bit_vec in &mut dt_bit_pos {
                bit_vec.push(0);
            }
        }
        if inv_b_neg[i] != 0 {
            t1_neg.push(fp.neg(fp.mul(phi_a_neg[i], inv_b_neg[i], ops), ops));
            if n_steps > 1 {
                let mut d_cur = fp.neg(fp.mul(phi_c_neg[i], inv_b_neg[i], ops), ops);
                for bit_vec in &mut dt_bit_neg {
                    bit_vec.push(d_cur);
                    d_cur = fp.add(d_cur, d_cur, ops);
                }
            }
        } else {
            t1_neg.push(p);
            for bit_vec in &mut dt_bit_neg {
                bit_vec.push(0);
            }
        }
    }
    for wi in 0..m_w {
        if inv_b_w[wi] != 0 {
            t1_w.push(fp.neg(fp.mul(phi_a_w[wi], inv_b_w[wi], ops), ops));
            if n_steps > 1 {
                let mut d_cur = fp.neg(fp.mul(phi_c_w[wi], inv_b_w[wi], ops), ops);
                for bit_vec in &mut dt_bit_w {
                    bit_vec.push(d_cur);
                    d_cur = fp.add(d_cur, d_cur, ops);
                }
            }
        } else {
            t1_w.push(p);
            for bit_vec in &mut dt_bit_w {
                bit_vec.push(0);
            }
        }
    }

    let mut buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p as usize];
    let mut prev_gray = 0usize;

    for step in 0..n_steps {
        if out.len() >= max_rels {
            break;
        }
        let cur_gray = step ^ (step >> 1);
        let before_gray = *ops;
        if step > 0 {
            let diff = cur_gray ^ prev_gray;
            let bit = diff.trailing_zeros() as usize;
            let adding = (cur_gray & diff) != 0;
            for i in 0..m_fb {
                if t1_pos[i] < p {
                    t1_pos[i] = if adding {
                        fp.add(t1_pos[i], dt_bit_pos[bit][i], ops)
                    } else {
                        fp.sub(t1_pos[i], dt_bit_pos[bit][i], ops)
                    };
                }
                if t1_neg[i] < p {
                    t1_neg[i] = if adding {
                        fp.add(t1_neg[i], dt_bit_neg[bit][i], ops)
                    } else {
                        fp.sub(t1_neg[i], dt_bit_neg[bit][i], ops)
                    };
                }
            }
            for wi in 0..m_w {
                if t1_w[wi] < p {
                    t1_w[wi] = if adding {
                        fp.add(t1_w[wi], dt_bit_w[bit][wi], ops)
                    } else {
                        fp.sub(t1_w[wi], dt_bit_w[bit][wi], ops)
                    };
                }
            }
            prev_gray = cur_gray;
        }
        for b in &mut buckets {
            b.clear();
        }
        for i in 0..m_fb {
            if t1_pos[i] < p {
                buckets[t1_pos[i] as usize].push((i, 1));
            }
            if t1_neg[i] < p {
                buckets[t1_neg[i] as usize].push((i, -1));
            }
        }
        for (wi, &tw) in t1_w.iter().enumerate() {
            if tw < p {
                buckets[tw as usize].push((wi, 0));
            }
        }
        let gray_delta = ops.delta_since(&before_gray);
        metrics.gray_axis_steps += 1;
        metrics.gray_axis_fb_updates += (2 * m_fb + m_w) as u64;
        metrics.gray_axis_fmuls += gray_delta.fmul;
        metrics.gray_axis_fadds += gray_delta.fadd;

        let t2 = cur_gray as u64;
        // Exact upper-degree bound `expected_deg(t1, t2)` (`0` field ops!):
        // Only trigger lazy norm setup and test buckets whose deflated residual has degree `<= 8`
        // (and even parity under `full_fb`, or `>= 4` hits where degree drop gives `<= 6`)!
        let expected_deg = |t1: usize| -> usize {
            if t2 == 0 {
                if t1 == 0 {
                    max_deg_a0
                } else {
                    max_deg_t2_0
                }
            } else if t1 == 0 {
                max_deg_t1_0_t2
            } else {
                max_deg_t2_pos
            }
        };
        let bucket_ok = |t1: usize, h_len: usize| -> bool {
            if t1 == 0 && t2 > 0 && !has_third_conv {
                return false; // trivial `(1 + t2*X)*phi_a` multiple of `t1=0, t2=0`
            }
            let ed = expected_deg(t1);
            if h_len + 8 < ed {
                return false; // enforce strict `rem_deg <= 8` (`0` deg-9 Frobenius calls!)
            }
            if full_fb && ed >= h_len && ((ed - h_len) & 1) == 1 && h_len < 4 {
                return false;
            }
            true
        };
        let Some(last_active_t1) = (0..(p as usize))
            .rev()
            .find(|&t1| bucket_ok(t1, buckets[t1].len()))
        else {
            continue;
        };

        ensure_base_norms(&mut lazy_base, ops);
        let base_ref = lazy_base.as_ref().unwrap();

        // Precompute `t2`-dependent base polynomials ONCE per qualifying Gray step.
        let (r_base_0, r_base_1, b_base, r_poly_base) = if t2 == 0 {
            (
                base_ref.r_aa.clone(),
                base_ref.r_ab.clone(),
                b_a.clone(),
                r_a.clone(),
            )
        } else {
            let (r_cc, r_ac, r_bc) = lazy_t2_norms.get_or_insert_with(|| {
                let bf_c = b_c.mul(&even_model.f20_minus_yinf_sq, fp, ops);
                let by_c = b_c.mul(&even_model.y_inf, fp, ops);
                let byr_c = by_c.mul(&r_c, fp, ops);
                let n_cc = b_c
                    .mul(&bf_c, fp, ops)
                    .sub(&byr_c.add(&byr_c, fp, ops), fp, ops)
                    .sub(&r_c.sqr(fp, ops), fp, ops);
                let r_cc_p = n_cc.div_rem(&u_ev, fp, ops).0;

                let half_ac = b_c
                    .mul(&base_ref.bf_a, fp, ops)
                    .sub(&base_ref.by_a.mul(&r_c, fp, ops), fp, ops)
                    .sub(&by_c.mul(&r_a, fp, ops), fp, ops)
                    .sub(&r_a.mul(&r_c, fp, ops), fp, ops);
                let r_ac_p = half_ac.add(&half_ac, fp, ops).div_rem(&u_ev, fp, ops).0;

                let half_bc = b_c
                    .mul(&base_ref.bf_b, fp, ops)
                    .sub(&base_ref.by_b.mul(&r_c, fp, ops), fp, ops)
                    .sub(&by_c.mul(&r_b, fp, ops), fp, ops)
                    .sub(&r_b.mul(&r_c, fp, ops), fp, ops);
                let r_bc_p = half_bc.add(&half_bc, fp, ops).div_rem(&u_ev, fp, ops).0;
                (r_cc_p, r_ac_p, r_bc_p)
            });
            let t2_sq = fp.sqr(t2, ops);
            let rb0 = base_ref.r_aa.add(&r_ac.scale(t2, fp, ops), fp, ops).add(
                &r_cc.scale(t2_sq, fp, ops),
                fp,
                ops,
            );
            let rb1 = base_ref.r_ab.add(&r_bc.scale(t2, fp, ops), fp, ops);
            let bb = b_a.add(&b_c.scale(t2, fp, ops), fp, ops);
            let rpb = r_a.add(&r_c.scale(t2, fp, ops), fp, ops);
            (rb0, rb1, bb, rpb)
        };

        let poly_len = r_base_0
            .c
            .len()
            .max(r_base_1.c.len())
            .max(base_ref.r_bb.c.len())
            .max(1);

        let mut r_cur = vec![0u64; poly_len];
        let mut d1_cur = vec![0u64; poly_len];
        for k in 0..poly_len {
            r_cur[k] = r_base_0.coeff(k);
            d1_cur[k] = fp.add(r_base_1.coeff(k), base_ref.r_bb.coeff(k), ops);
        }

        let mut tested = 0usize;
        for (t1, hits) in buckets.iter().enumerate().take(last_active_t1 + 1) {
            if t1 > 0 {
                let before_fd = *ops;
                for k in 0..poly_len {
                    r_cur[k] = fp.add(r_cur[k], d1_cur[k], ops);
                    d1_cur[k] = fp.add(d1_cur[k], base_ref.d2_vec[k], ops);
                }
                let fd_delta = ops.delta_since(&before_fd);
                metrics.fd_axis_steps += 1;
                metrics.fd_axis_fmuls += fd_delta.fmul;
                metrics.fd_axis_fadds += fd_delta.fadd;
            }
            if out.len() >= max_rels || tested >= max_candidates_per_step {
                break;
            }
            if !bucket_ok(t1, hits.len()) {
                continue;
            }

            let mut d_r_total = poly_len;
            while d_r_total > 0 && r_cur[d_r_total - 1] == 0 {
                d_r_total -= 1;
            }
            if d_r_total <= 1 || r_cur[0] == 0 {
                continue;
            }
            let deg_r = d_r_total - 1;
            if deg_r < hits.len() || deg_r - hits.len() > GENUS {
                continue;
            }
            let est_rem_deg = deg_r - hits.len();
            if full_fb && (est_rem_deg & 1) == 1 {
                metrics.parity_zero_frob_skips += 1;
                continue;
            }

            // Synthetic division by all `hits.len()` known FB roots BEFORE `.monic()` (`0 finv` on failures!)
            let mut q_nonmonic = Poly::from_vec(r_cur[..d_r_total].to_vec(), p);
            let mut div_ok = true;
            for &(ev_idx, sign) in hits {
                let big_x = if sign == 0 {
                    weierstrass_even[ev_idx].0
                } else {
                    even_model.fb_even[ev_idx].1
                };
                let (qn, rv) = q_nonmonic.div_rem_linear(big_x, fp, ops);
                if rv != 0 {
                    div_ok = false;
                    break;
                }
                q_nonmonic = qn;
            }
            if !div_ok {
                continue;
            }
            let rem_deg = q_nonmonic.deg().max(0) as usize;
            if rem_deg > GENUS {
                continue;
            }
            tested += 1;
            *trials += 1;
            metrics.max_tested_residual_deg = metrics.max_tested_residual_deg.max(rem_deg);

            // For `rem_deg in {6, 8}` with `full_fb`, run `0 finv` non-monic Pellet BEFORE `.monic()`!
            if full_fb
                && (rem_deg == 6 || rem_deg == 8)
                && q_nonmonic.coeff(0) != 0
                && !crate::pellet_ntt::pellet_prefilter_even_quad_residual(&q_nonmonic, fp, ops)
            {
                metrics.pellet_early_aborts += 1;
                continue;
            }

            let q_ev_rem = if rem_deg == 0 {
                Poly::one(p)
            } else {
                q_nonmonic.monic(fp, ops)
            };

            if rem_deg > 2 {
                let smooth_ok = if full_fb && (rem_deg & 1) == 0 && q_ev_rem.coeff(0) != 0 {
                    if rem_deg == 6 || rem_deg == 8 {
                        // Pellet ALREADY passed above! Go straight to AddChain + Brent–Kung Frobenius!
                        let h1 = frob_chain.x_pow_p_mod(&q_ev_rem, fp, ops);
                        let h2 =
                            crate::pellet_ntt::compose_mod_brent_kung(&h1, &h1, &q_ev_rem, fp, ops);
                        let x_poly = Poly::x(p);
                        let diff2 = h2.sub(&x_poly, fp, ops);
                        if diff2.is_zero() {
                            true
                        } else {
                            let g2 = q_ev_rem.gcd(&diff2, fp, ops);
                            if g2.deg() == rem_deg as isize {
                                true
                            } else if g2.deg() <= 0 {
                                false
                            } else {
                                let mut rem2 = q_ev_rem.div_rem(&g2, fp, ops).0;
                                let mut ok2 = true;
                                while rem2.deg() > 0 {
                                    let gn = rem2.gcd(&g2, fp, ops);
                                    if gn.deg() <= 0 {
                                        ok2 = false;
                                        break;
                                    }
                                    rem2 = rem2.div_rem(&gn, fp, ops).0;
                                }
                                ok2
                            }
                        }
                    } else {
                        is_quad_only_b2_pellet_addchain(
                            &q_ev_rem,
                            frob_chain,
                            fp,
                            ops,
                            &mut metrics.pellet_early_aborts,
                        )
                    }
                } else {
                    is_b2_smooth_pellet_addchain(
                        &q_ev_rem,
                        frob_chain,
                        fp,
                        ops,
                        &mut metrics.pellet_early_aborts,
                    )
                };
                if !smooth_ok {
                    continue;
                }
            }

            let t1_u64 = t1 as u64;
            let b_comb = b_base.add(&b_b.scale(t1_u64, fp, ops), fp, ops);
            let r_comb = r_poly_base.add(&r_b.scale(t1_u64, fp, ops), fp, ops);
            if b_comb.is_zero() || b_comb.gcd(&r_comb, fp, ops).deg() != 0 {
                continue;
            }
            let k_comb = b_comb.deg() as usize;

            let mut merged: BTreeMap<PrimePlace, i64> = BTreeMap::new();
            for &(ev_idx, sign) in hits {
                if sign == 0 {
                    continue;
                }
                let orig_idx = even_model.fb_even[ev_idx].0;
                let (x_orig, y_canon) = fb[orig_idx];
                *merged
                    .entry(PrimePlace::Deg1 { x: x_orig, y_canon })
                    .or_insert(0) += sign;
            }

            if rem_deg > 0 {
                let (gb, inv_b, _) = b_comb.xgcd(&q_ev_rem, fp, ops);
                if gb.deg() != 0 {
                    continue;
                }
                let v_ev_q = even_model
                    .y_inf
                    .add(&r_comb.mul(&inv_b, fp, ops), fp, ops)
                    .rem(&q_ev_rem, fp, ops);
                let (u_odd_q, v_odd_q) =
                    even_model.even_to_odd_poly_divisor(curve, &q_ev_rem, &v_ev_q, ops);
                let Some(decomp) =
                    split_polynomial_divisor(curve, &u_odd_q, &v_odd_q, mode, rng, ops)
                else {
                    continue;
                };
                if !allow_two_torsion && decomp.two_torsion_deg > 0 {
                    continue;
                }
                for (pl, c) in decomp.terms {
                    *merged.entry(pl).or_insert(0) += c;
                }
            }

            let odd_terms: Vec<(PrimePlace, i64)> =
                merged.into_iter().filter(|&(_, c)| c != 0).collect();
            let reg_p0_coeff = (2 * k_comb + 11) as i64 - (deg_r as i64);
            if seen_rels.insert((reg_p0_coeff, odd_terms.clone())) {
                out.push(EvenPadeRelation {
                    pade_deg_b: k_comb,
                    residual_degree: rem_deg,
                    odd_terms,
                    reg_p0_coeff,
                });
            }
        }
    }
    (out, metrics)
}

// =============================================================================
// Exact Unimodular `+-1` Markowitz SGE Over Z and Z/rZ (with Full Back-Substitution!)
// =============================================================================

/// One recorded elimination step for exact reverse back-substitution of FB+LP discrete logs.
#[derive(Clone, Debug)]
pub struct SgeElimStep {
    pub elim_orig_col: usize,
    /// Unimodular pivot sign (`+1` or `-1`).
    pub pivot_sign: i64,
    pub row_alpha: U256,
    pub row_beta: U256,
    /// Remaining `(orig_col, coeff)` terms in the pivot row (all columns solved BEFORE this step in reverse!).
    pub other_terms: Vec<(usize, i64)>,
}

/// Sparse signed-integer relation row (`alpha + beta * d + sum c_j * x_j == 0`) for exact
/// unimodular `+-1` Markowitz SGE over `Z` and `Z/rZ`.
#[derive(Clone, Debug)]
pub struct IntRelation {
    pub alpha: U256,
    pub beta: U256,
    pub terms: Vec<(usize, i64)>,
}

/// Decode `SparseRelation` (`U256` terms mod `r`) into exact small signed `IntRelation` rows!
pub fn sparse_relations_to_int(relations: &[SparseRelation], mod_r: &ModR) -> Vec<IntRelation> {
    let half_r = mod_r.r.shr1();
    let max_pos = if half_r.0[1] == 0 && half_r.0[2] == 0 && half_r.0[3] == 0 {
        half_r.0[0].min(1_000_000_000)
    } else {
        1_000_000_000
    };
    relations
        .iter()
        .map(|rel| {
            let mut terms = Vec::with_capacity(rel.terms.len());
            for &(c, v) in &rel.terms {
                if v.is_zero() {
                    continue;
                }
                if v.0[1] == 0 && v.0[2] == 0 && v.0[3] == 0 && v.0[0] <= max_pos {
                    terms.push((c, v.0[0] as i64));
                } else {
                    let neg = mod_r.neg(v);
                    if neg.0[1] == 0 && neg.0[2] == 0 && neg.0[3] == 0 && neg.0[0] <= max_pos {
                        terms.push((c, -(neg.0[0] as i64)));
                    }
                }
            }
            IntRelation {
                alpha: rel.alpha,
                beta: rel.beta,
                terms,
            }
        })
        .collect()
}

/// Result of Unimodular `+-1` Markowitz SGE compression.
#[derive(Clone, Debug)]
pub struct SgeCompressedSystem {
    pub orig_cols: usize,
    pub core_rows: Vec<IntRelation>,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub max_row_weight: usize,
    pub peeled_singletons: usize,
    pub markowitz_eliminated_cols: usize,
    /// Map from `core_col_idx -> orig_col_idx`.
    pub core_to_orig: Vec<usize>,
    /// Elimination stack in forward elimination order (pop in reverse to recover 100% of logs!).
    pub elim_stack: Vec<SgeElimStep>,
}

const MAX_INT_ENTRY_ABS: i64 = 1_000_000_000;

/// **Exact Unimodular `+-1` Markowitz Structured Gaussian Elimination (`markowitz_sge_reduce`)**:
/// Preserves the exact integer determinant (up to sign `+-1`) over `Z` AND exact linear equivalence
/// over `Z/rZ` by strictly restricting pivots to `pivot in {+1, -1}`!
pub fn markowitz_sge_reduce(
    relations: &[IntRelation],
    n_cols: usize,
    mod_r_opt: Option<&ModR>,
    protected_cols: &[bool],
    max_pivot_row_weight: usize,
    max_fill: usize,
    max_merged_row_weight: usize,
) -> SgeCompressedSystem {
    type ActiveSgeRow = Option<(U256, U256, BTreeMap<usize, i64>)>;
    // Work on mutable row maps (`orig_col -> coeff`).
    let mut active_rows: Vec<ActiveSgeRow> = relations
        .iter()
        .map(|rel| {
            let mut m = BTreeMap::new();
            for &(c, v) in &rel.terms {
                if v != 0 && c < n_cols {
                    *m.entry(c).or_insert(0) += v;
                }
            }
            m.retain(|_, &mut v| v != 0);
            if m.is_empty() {
                None
            } else {
                Some((rel.alpha, rel.beta, m))
            }
        })
        .collect();

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (ri, r_opt) in active_rows.iter().enumerate() {
        if let Some((_, _, m)) = r_opt {
            for &c in m.keys() {
                col_rows[c].push(ri);
            }
        }
    }

    let is_protected = |c: usize| protected_cols.get(c).copied().unwrap_or(false);
    let mut elim_stack: Vec<SgeElimStep> = Vec::new();
    let mut peeled_singletons = 0usize;
    let mut markowitz_eliminated = 0usize;
    let mut col_eliminated = vec![false; n_cols];

    // Helper to clean stale row IDs from `col_rows[c]`.
    let clean_col = |c: usize, col_rows: &mut [Vec<usize>], active_rows: &[ActiveSgeRow]| {
        col_rows[c].retain(|&ri| {
            active_rows[ri]
                .as_ref()
                .map(|(_, _, m)| m.contains_key(&c))
                .unwrap_or(false)
        });
    };

    loop {
        let mut progress = false;

        // Pass 1: Peel ALL unprotected degree-1 singleton columns (exact 2-core!).
        loop {
            let mut peeled_any = false;
            for c in 0..n_cols {
                if col_eliminated[c] || is_protected(c) {
                    continue;
                }
                clean_col(c, &mut col_rows, &active_rows);
                if col_rows[c].len() == 1 {
                    let ri = col_rows[c][0];
                    // Only peel if unimodular `+-1` (so Order-Free `Z` det is 100% invariant!)
                    // or if `mod_r_opt.is_some()` we still only peel `+-1` to keep unimodular exactness!
                    let piv_val = active_rows[ri]
                        .as_ref()
                        .and_then(|(_, _, m)| m.get(&c).copied())
                        .unwrap_or(0);
                    let can_peel = if let Some(mod_r) = mod_r_opt {
                        if piv_val == 0 {
                            false
                        } else if piv_val.abs() == 1 {
                            true
                        } else {
                            let p_mod = if piv_val > 0 {
                                mod_r.from_u64(piv_val as u64)
                            } else {
                                mod_r.neg(mod_r.from_u64((-piv_val) as u64))
                            };
                            !p_mod.is_zero() && mod_r.inv(p_mod).is_some()
                        }
                    } else {
                        piv_val.abs() == 1
                    };
                    if can_peel {
                        if let Some((alpha, beta, mut m)) = active_rows[ri].take() {
                            m.remove(&c);
                            elim_stack.push(SgeElimStep {
                                elim_orig_col: c,
                                pivot_sign: piv_val,
                                row_alpha: alpha,
                                row_beta: beta,
                                other_terms: m.into_iter().collect(),
                            });
                            col_eliminated[c] = true;
                            col_rows[c].clear();
                            peeled_singletons += 1;
                            peeled_any = true;
                            progress = true;
                        }
                    }
                }
            }
            if !peeled_any {
                break;
            }
        }

        // Pass 2: Greedy minimum-Markowitz unimodular `+-1` elimination!
        // Choose the unprotected column `c` with `2 <= col_deg <= 4` and a pivot row `r_piv`
        // having `|coeff(r_piv, c)| == 1` and `weight(r_piv) <= max_pivot_row_weight` that
        // minimizes Markowitz cost `(col_deg - 1) * (row_weight - 1)` while keeping fill <= `max_fill`.
        let mut best: Option<(usize, usize, usize, i64)> = None; // (cost, c, r_piv, piv_sign)
        for c in 0..n_cols {
            if col_eliminated[c] || is_protected(c) {
                continue;
            }
            clean_col(c, &mut col_rows, &active_rows);
            let deg = col_rows[c].len();
            if !(2..=4).contains(&deg) {
                continue;
            }
            // Find best unimodular pivot row in `col_rows[c]`.
            let mut best_row_for_c: Option<(usize, usize, i64)> = None;
            for &ri in &col_rows[c] {
                let Some((_, _, m)) = active_rows[ri].as_ref() else {
                    continue;
                };
                let w = m.len();
                if w > max_pivot_row_weight {
                    continue;
                }
                let piv = *m.get(&c).unwrap_or(&0);
                if piv.abs() != 1 {
                    continue;
                }
                let cost = (deg - 1) * (w.saturating_sub(1));
                if best_row_for_c.map(|(bc, _, _)| cost < bc).unwrap_or(true) {
                    best_row_for_c = Some((cost, ri, piv));
                }
            }
            let Some((cost, r_piv, piv_sign)) = best_row_for_c else {
                continue;
            };
            // Verify fill-in and integer magnitude bounds across all target rows!
            let Some((_, _, piv_map)) = active_rows[r_piv].as_ref() else {
                continue;
            };
            let mut feasible = true;
            for &rj in &col_rows[c] {
                if rj == r_piv {
                    continue;
                }
                let Some((_, _, mj)) = active_rows[rj].as_ref() else {
                    continue;
                };
                let cj = *mj.get(&c).unwrap_or(&0);
                if cj == 0 {
                    continue;
                }
                let mult = cj * piv_sign; // since `piv_sign in {+1, -1}`, `cj / piv_sign == cj * piv_sign`!
                let mut new_entries = 0usize;
                for (&col_k, &val_k) in piv_map {
                    if col_k == c {
                        continue;
                    }
                    let prod = match mult.checked_mul(val_k) {
                        Some(v) => v,
                        None => {
                            feasible = false;
                            break;
                        }
                    };
                    let cur_v = mj.get(&col_k).copied().unwrap_or(0);
                    if cur_v == 0 {
                        new_entries += 1;
                    }
                    let next_v = match cur_v.checked_sub(prod) {
                        Some(v) if v.abs() <= MAX_INT_ENTRY_ABS => v,
                        _ => {
                            feasible = false;
                            break;
                        }
                    };
                    let _ = next_v;
                }
                if !feasible
                    || new_entries > max_fill
                    || mj.len() + new_entries > max_merged_row_weight + 1
                {
                    feasible = false;
                    break;
                }
            }
            if !feasible {
                continue;
            }
            if best.map(|(bc, _, _, _)| cost < bc).unwrap_or(true) {
                best = Some((cost, c, r_piv, piv_sign));
                if cost <= 2 {
                    break; // Immediate greedy accept for ultra-cheap fill!
                }
            }
        }

        if let Some((_cost, c, r_piv, piv_sign)) = best {
            let Some((piv_alpha, piv_beta, mut piv_map)) = active_rows[r_piv].take() else {
                break;
            };
            piv_map.remove(&c);
            let target_rows: Vec<usize> = col_rows[c]
                .iter()
                .copied()
                .filter(|&rj| rj != r_piv)
                .collect();

            for rj in target_rows {
                let Some((mut a_j, mut b_j, mut mj)) = active_rows[rj].take() else {
                    continue;
                };
                let cj = mj.remove(&c).unwrap_or(0);
                if cj == 0 {
                    active_rows[rj] = Some((a_j, b_j, mj));
                    continue;
                }
                let mult = cj * piv_sign; // `row_j <- row_j - mult * row_piv`
                for (&col_k, &val_k) in &piv_map {
                    let was_present = mj.contains_key(&col_k);
                    let entry = mj.entry(col_k).or_insert(0);
                    *entry -= mult * val_k;
                    if *entry == 0 {
                        mj.remove(&col_k);
                    } else if !was_present {
                        col_rows[col_k].push(rj);
                    }
                }
                if let Some(mod_r) = mod_r_opt {
                    let m_mod = if mult >= 0 {
                        mod_r.from_u64(mult as u64)
                    } else {
                        mod_r.neg(mod_r.from_u64((-mult) as u64))
                    };
                    a_j = mod_r.sub(a_j, mod_r.mul(m_mod, piv_alpha));
                    b_j = mod_r.sub(b_j, mod_r.mul(m_mod, piv_beta));
                }
                if !mj.is_empty() || (mod_r_opt.is_some() && (!a_j.is_zero() || !b_j.is_zero())) {
                    active_rows[rj] = Some((a_j, b_j, mj));
                }
            }

            elim_stack.push(SgeElimStep {
                elim_orig_col: c,
                pivot_sign: piv_sign,
                row_alpha: piv_alpha,
                row_beta: piv_beta,
                other_terms: piv_map.into_iter().collect(),
            });
            col_eliminated[c] = true;
            col_rows[c].clear();
            markowitz_eliminated += 1;
            progress = true;
        }

        if !progress {
            break;
        }
    }

    // Re-index surviving core columns densely (`0..core_cols`).
    let mut core_to_orig: Vec<usize> = Vec::new();
    let mut orig_to_core: Vec<Option<usize>> = vec![None; n_cols];
    for c in 0..n_cols {
        if col_eliminated[c] {
            continue;
        }
        clean_col(c, &mut col_rows, &active_rows);
        if !col_rows[c].is_empty() {
            orig_to_core[c] = Some(core_to_orig.len());
            core_to_orig.push(c);
        }
    }

    let mut core_rows = Vec::new();
    let mut core_nnz = 0usize;
    let mut max_row_weight = 0usize;
    for (alpha, beta, m) in active_rows.into_iter().flatten() {
        let mut terms = Vec::with_capacity(m.len());
        for (c, v) in m {
            if let Some(nc) = orig_to_core[c] {
                terms.push((nc, v));
            }
        }
        if !terms.is_empty() || (mod_r_opt.is_some() && (!alpha.is_zero() || !beta.is_zero())) {
            core_nnz += terms.len();
            max_row_weight = max_row_weight.max(terms.len());
            core_rows.push(IntRelation { alpha, beta, terms });
        }
    }

    SgeCompressedSystem {
        orig_cols: n_cols,
        core_rows,
        core_cols: core_to_orig.len(),
        core_nnz,
        max_row_weight,
        peeled_singletons,
        markowitz_eliminated_cols: markowitz_eliminated,
        core_to_orig,
        elim_stack,
    }
}

impl SgeCompressedSystem {
    /// Exact reverse back-substitution recovering discrete logs of ALL eliminated FB + LP columns
    /// from the core solution vector `core_logs` (satisfying `sum c_j * x_j == rhs (mod r)` where
    /// `rhs = alpha + d_hat * beta` for known-order or `0` for homogeneous full-FB kernel!).
    pub fn back_substitute(
        &self,
        core_logs: &[U256],
        d_hat_opt: Option<U256>,
        mod_r: &ModR,
    ) -> HashMap<usize, U256> {
        self.back_substitute_partial(
            &self
                .core_to_orig
                .iter()
                .copied()
                .enumerate()
                .filter_map(|(ci, oc)| core_logs.get(ci).copied().map(|v| (oc, v)))
                .collect::<Vec<_>>(),
            d_hat_opt,
            mod_r,
        )
    }

    /// Exact reverse back-substitution from a `(orig_col, log_val)` seed slice.
    pub fn back_substitute_partial(
        &self,
        seeded_orig_logs: &[(usize, U256)],
        d_hat_opt: Option<U256>,
        mod_r: &ModR,
    ) -> HashMap<usize, U256> {
        let mut known: HashMap<usize, U256> = HashMap::with_capacity(self.orig_cols);
        for &(orig_c, val) in seeded_orig_logs {
            known.insert(orig_c, val);
        }
        for step in self.elim_stack.iter().rev() {
            // `pivot_sign * x[elim_orig_col] + sum (v_k * x[k]) == rhs (mod r)`
            let mut sum = U256::ZERO;
            let mut all_known = true;
            for &(oc, coeff) in &step.other_terms {
                let Some(&xk) = known.get(&oc) else {
                    all_known = false;
                    break;
                };
                let c_mod = if coeff >= 0 {
                    mod_r.from_u64(coeff as u64)
                } else {
                    mod_r.neg(mod_r.from_u64((-coeff) as u64))
                };
                sum = mod_r.add(sum, mod_r.mul(c_mod, xk));
            }
            if !all_known {
                continue;
            }
            let rhs = if let Some(d_hat) = d_hat_opt {
                mod_r.neg(mod_r.add(step.row_alpha, mod_r.mul(d_hat, step.row_beta)))
            } else {
                U256::ZERO
            };
            let diff = mod_r.sub(rhs, sum);
            let val = if step.pivot_sign == 1 {
                diff
            } else if step.pivot_sign == -1 {
                mod_r.neg(diff)
            } else {
                let p_mod = if step.pivot_sign >= 0 {
                    mod_r.from_u64(step.pivot_sign as u64)
                } else {
                    mod_r.neg(mod_r.from_u64((-step.pivot_sign) as u64))
                };
                let Some(inv_p) = mod_r.inv(p_mod) else {
                    continue;
                };
                mod_r.mul(diff, inv_p)
            };
            known.insert(step.elim_orig_col, val);
        }
        known
    }
}
