//! R5-L2b: 8-Node Adjoint Cubic Pencil (`deg 7 -> deg 5 -> deg 3`) with 2-Hit Slope Bucketing
//! and Division-Free Pellet–Stickelberger `deg 3` Prefilter on `Phi_7` 8-Nodal Plane Septics.

use crate::field::{fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_pow, fp_sub, OpCounter};
use crate::khuri_makdisi::rref_mod_p;
use crate::pellet::pellet_allows_even_parity_split;
use crate::plane_septic::{septic_monomials, PlaneSeptic7, SEPTIC_NODES};
use crate::poly::Poly;

const CUBIC_MONS: usize = 10;

fn eval_cubic_mons(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> [u64; CUBIC_MONS] {
    let x2 = fp_mul(p, x, x, ops);
    let x3 = fp_mul(p, x2, x, ops);
    let y2 = fp_mul(p, y, y, ops);
    let y3 = fp_mul(p, y2, y, ops);
    let xy = fp_mul(p, x, y, ops);
    [
        1,
        x,
        y,
        x2,
        xy,
        y2,
        x3,
        fp_mul(p, x2, y, ops),
        fp_mul(p, x, y2, ops),
        y3,
    ]
}

fn eval_cubic(coeffs: &[u64; CUBIC_MONS], x: u64, y: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mons = eval_cubic_mons(x, y, p, ops);
    let mut acc = 0u64;
    for i in 0..CUBIC_MONS {
        if coeffs[i] != 0 && mons[i] != 0 {
            acc = fp_add(p, acc, fp_mul(p, coeffs[i], mons[i], ops), ops);
        }
    }
    acc
}

fn cubic_slice_in_y(coeffs: &[u64; CUBIC_MONS], x0: u64, p: u64, ops: &mut OpCounter) -> Poly {
    let x2 = fp_mul(p, x0, x0, ops);
    let x3 = fp_mul(p, x2, x0, ops);
    let mut out = Poly::ZERO;
    out.c[0] = fp_add(
        p,
        fp_add(p, coeffs[0], fp_mul(p, coeffs[1], x0, ops), ops),
        fp_add(
            p,
            fp_mul(p, coeffs[3], x2, ops),
            fp_mul(p, coeffs[6], x3, ops),
            ops,
        ),
        ops,
    );
    out.c[1] = fp_add(
        p,
        fp_add(p, coeffs[2], fp_mul(p, coeffs[4], x0, ops), ops),
        fp_mul(p, coeffs[7], x2, ops),
        ops,
    );
    out.c[2] = fp_add(p, coeffs[5], fp_mul(p, coeffs[8], x0, ops), ops);
    out.c[3] = coeffs[9];
    out.len = 4;
    out.normalize();
    out
}

fn septic_slice_in_y(septic: &PlaneSeptic7, x0: u64, ops: &mut OpCounter) -> Poly {
    let p = septic.p;
    let mons = septic_monomials();
    let mut xp = [1u64; 8];
    for i in 1..=7 {
        xp[i] = fp_mul(p, xp[i - 1], x0, ops);
    }
    let mut out = Poly::ZERO;
    for (idx, &(i, j)) in mons.iter().enumerate() {
        let c = septic.coeffs[idx];
        if c != 0 {
            let term = fp_mul(p, c, xp[i], ops);
            out.c[j] = fp_add(p, out.c[j], term, ops);
        }
    }
    out.len = 8;
    out.normalize();
    out
}

fn poly_resultant_scalar(mut a: Poly, mut b: Poly, p: u64, ops: &mut OpCounter) -> u64 {
    if a.is_zero() || b.is_zero() {
        return 0;
    }
    let mut res = 1u64;
    while b.deg() > 0 {
        let da = a.deg() as usize;
        let db = b.deg() as usize;
        let (_, r) = a.div_rem(&b, p, ops);
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg() as usize;
        if (da * db) % 2 == 1 {
            res = fp_neg(p, res, ops);
        }
        let lb_pow = fp_pow(p, b.lead(), (da - dr) as u64, ops);
        res = fp_mul(p, res, lb_pow, ops);
        a = b;
        b = r;
    }
    let da = a.deg().max(0) as u64;
    fp_mul(p, res, fp_pow(p, b.c[0], da, ops), ops)
}

fn interp_deg3(xs: &[u64; 4], ys: &[u64; 4], p: u64, ops: &mut OpCounter) -> Poly {
    let mut out = Poly::ZERO;
    for i in 0..4 {
        let mut basis = Poly::constant(1, p);
        let mut denom = 1u64;
        for j in 0..4 {
            if i == j {
                continue;
            }
            basis = basis.mul_linear(xs[j], p, ops);
            denom = fp_mul(p, denom, fp_sub(p, xs[i], xs[j], ops), ops);
        }
        let scale = fp_mul(p, ys[i], fp_inv(p, denom, ops), ops);
        out = out.add(&basis.scale(scale, p, ops), p, ops);
    }
    out
}

/// 1-parameter Adjoint Cubic Pencil `K_t = K_0 + t K_1 = 0` through all 8 nodes `N_1..N_8` of `D'_7`.
#[derive(Clone, Debug)]
pub struct AdjointCubicPencil7 {
    pub p: u64,
    pub k0: [u64; CUBIC_MONS],
    pub k1: [u64; CUBIC_MONS],
    pub setup_fpm: u64,
}

#[derive(Clone, Debug)]
pub struct AdjointCubicSieveReport {
    pub p: u64,
    pub smooth_fb_size: usize,
    pub cubics_sieved: u64,
    pub deg5_full_hits: usize,
    pub deg5_4hit_vieta: usize,
    pub two_hit_buckets: usize,
    pub deg3_residuals_certified: usize,
    pub deg3_pellet_rejected: usize,
    pub deg3_split_hits: usize,
    pub pic0_relations: usize,
    pub setup_fpm: u64,
    pub relation_fpm: u64,
    pub fpm_per_relation: f64,
}

impl AdjointCubicPencil7 {
    pub fn build(septic: &PlaneSeptic7) -> Option<Self> {
        let p = septic.p;
        let mut ops = OpCounter::new();
        let mut mat = vec![vec![0u64; CUBIC_MONS]; SEPTIC_NODES];
        for (k, &(nx, ny)) in septic.nodes.iter().enumerate() {
            let mons = eval_cubic_mons(nx, ny, p, &mut ops);
            mat[k].copy_from_slice(&mons);
        }
        let piv_cols = rref_mod_p(&mut mat, p, &mut ops);
        if piv_cols.len() != SEPTIC_NODES {
            return None;
        }
        let mut is_piv = [false; CUBIC_MONS];
        for &c in &piv_cols {
            is_piv[c] = true;
        }
        let free_cols: Vec<usize> = (0..CUBIC_MONS).filter(|&c| !is_piv[c]).collect();
        if free_cols.len() != 2 {
            return None;
        }
        let mut basis = [[0u64; CUBIC_MONS]; 2];
        for (bi, &fc) in free_cols.iter().enumerate() {
            basis[bi][fc] = 1;
            for (r_idx, &pc) in piv_cols.iter().enumerate() {
                if mat[r_idx][fc] != 0 {
                    basis[bi][pc] = fp_neg(p, mat[r_idx][fc], &mut ops);
                }
            }
        }
        Some(Self {
            p,
            k0: basis[0],
            k1: basis[1],
            setup_fpm: ops.fpm(),
        })
    }

    pub fn run_sieve(&self, septic: &PlaneSeptic7) -> (AdjointCubicSieveReport, Vec<Vec<usize>>) {
        let p = self.p;
        let mut ops = OpCounter::new();
        let fb_len = septic.smooth_points.len();
        let mut k0_vals = vec![0u64; fb_len];
        let mut k1_vals = vec![0u64; fb_len];
        let mut inv_buf = Vec::with_capacity(fb_len);

        for (j, &(xj, yj)) in septic.smooth_points.iter().enumerate() {
            k0_vals[j] = eval_cubic(&self.k0, xj, yj, p, &mut ops);
            k1_vals[j] = eval_cubic(&self.k1, xj, yj, p, &mut ops);
        }
        fp_batch_inv(p, &mut k1_vals, &mut inv_buf, &mut ops);

        let mut b_head = vec![u32::MAX; p as usize];
        let mut b_cnt = vec![0u16; p as usize];
        let mut touched = Vec::with_capacity(p as usize);
        let mut node_fb: Vec<(usize, u32)> = Vec::with_capacity(fb_len);

        for j in 0..fb_len {
            let inv_k1 = k1_vals[j];
            if inv_k1 == 0 {
                continue;
            }
            let t = fp_mul(p, fp_neg(p, k0_vals[j], &mut ops), inv_k1, &mut ops) as usize;
            if b_cnt[t] == 0 {
                touched.push(t as u32);
            }
            let prev = b_head[t];
            b_head[t] = node_fb.len() as u32;
            b_cnt[t] += 1;
            node_fb.push((j, prev));
        }

        let mut probe_xs = Vec::with_capacity(12);
        for x_cand in 0..p {
            if septic.nodes.iter().all(|&(nx, _)| nx != x_cand) {
                let f_sl = septic_slice_in_y(septic, x_cand, &mut ops);
                if f_sl.deg() == 7 {
                    let mut n_sq = 1u64;
                    for &(nx, _) in &septic.nodes {
                        let d = fp_sub(p, x_cand, nx, &mut ops);
                        n_sq = fp_mul(p, n_sq, fp_mul(p, d, d, &mut ops), &mut ops);
                    }
                    probe_xs.push((x_cand, f_sl, n_sq));
                    if probe_xs.len() == 10 {
                        break;
                    }
                }
            }
        }

        let mut deg5_full_hits = 0usize;
        let mut deg5_4hit_vieta = 0usize;
        let mut two_hit_buckets = 0usize;
        let mut deg3_residuals_certified = 0usize;
        let mut deg3_pellet_rejected = 0usize;
        let mut deg3_split_hits = 0usize;
        let mut sections: Vec<Vec<usize>> = Vec::new();

        for &t_u32 in &touched {
            let cnt = b_cnt[t_u32 as usize];
            if cnt < 2 {
                continue;
            }
            two_hit_buckets += 1;
            let mut pts = Vec::with_capacity(cnt as usize);
            let mut cur = b_head[t_u32 as usize];
            while cur != u32::MAX {
                let (j, nxt) = node_fb[cur as usize];
                pts.push(j);
                cur = nxt;
            }
            pts.sort_unstable();

            if cnt == 5 {
                deg5_full_hits += 1;
                sections.push(pts);
                continue;
            }
            if cnt == 4 {
                deg5_4hit_vieta += 1;
            }

            let (xa, _) = septic.smooth_points[pts[0]];
            let (xb, _) = septic.smooth_points[pts[1]];
            if xa == xb {
                continue;
            }
            let t = t_u32 as u64;
            let mut kt = [0u64; CUBIC_MONS];
            for m in 0..CUBIC_MONS {
                kt[m] = fp_add(p, self.k0[m], fp_mul(p, t, self.k1[m], &mut ops), &mut ops);
            }
            if kt[9] == 0 {
                continue;
            }
            let mut sel = Vec::with_capacity(5);
            for (px, f_sl, n_sq) in &probe_xs {
                if *px != xa && *px != xb {
                    let k_sl = cubic_slice_in_y(&kt, *px, p, &mut ops);
                    if k_sl.deg() == 3 {
                        let r_val = poly_resultant_scalar(*f_sl, k_sl, p, &mut ops);
                        let fac_ab = fp_mul(
                            p,
                            fp_sub(p, *px, xa, &mut ops),
                            fp_sub(p, *px, xb, &mut ops),
                            &mut ops,
                        );
                        let denom = fp_mul(p, *n_sq, fac_ab, &mut ops);
                        let q_val = fp_mul(p, r_val, fp_inv(p, denom, &mut ops), &mut ops);
                        sel.push((*px, q_val));
                        if sel.len() == 5 {
                            break;
                        }
                    }
                }
            }
            if sel.len() < 5 {
                continue;
            }
            let xs4 = [sel[0].0, sel[1].0, sel[2].0, sel[3].0];
            let ys4 = [sel[0].1, sel[1].1, sel[2].1, sel[3].1];
            let r3 = interp_deg3(&xs4, &ys4, p, &mut ops);
            if r3.deg() != 3 || r3.eval(sel[4].0, p, &mut ops) != sel[4].1 {
                continue;
            }
            let r3_mon = r3.make_monic(p, &mut ops);
            deg3_residuals_certified += 1;

            if !pellet_allows_even_parity_split(&r3_mon, p, &mut ops) {
                deg3_pellet_rejected += 1;
                continue;
            }
            if r3_mon.is_squarefree(p, &mut ops)
                && r3_mon.x_pow_p_mod(p, &mut ops) == Poly::x_poly()
            {
                deg3_split_hits += 1;
            }
        }

        let pic0_relations = deg5_full_hits.saturating_sub(1);
        let rel_fpm = ops.fpm();
        let fpm_per_relation = if deg5_full_hits > 0 {
            rel_fpm as f64 / deg5_full_hits as f64
        } else {
            0.0
        };
        let rep = AdjointCubicSieveReport {
            p,
            smooth_fb_size: fb_len,
            cubics_sieved: p,
            deg5_full_hits,
            deg5_4hit_vieta,
            two_hit_buckets,
            deg3_residuals_certified,
            deg3_pellet_rejected,
            deg3_split_hits,
            pic0_relations,
            setup_fpm: self.setup_fpm,
            relation_fpm: rel_fpm,
            fpm_per_relation,
        };
        (rep, sections)
    }
}
