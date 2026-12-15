//! R4-L2: 8-Node Adjoint Cubic Pencil (`deg 7 -> deg 5 -> deg 4`) on `Phi_7` 8-Nodal Plane Septics.
//!
//! A plane cubic `K(x, y) = 0` has `C(5, 2) = 10` monomials (`9` projective DoF).
//! Vanishing at all 8 ordinary nodes `N_1..N_8` of `D'_7` imposes `8` linear conditions,
//! yielding a 2-dimensional nullspace `span(K_0, K_1)` -> 1-parameter **Adjoint Cubic Pencil**
//! `K_t = K_0 + t K_1 = 0`.
//!
//! Because `D'_7` has multiplicity `>= 2` at each node `N_k`, Bezout's theorem gives
//! `3 * 7 - 8 * 2 = 5` residual smooth intersection points for every `t in P^1`, and pointing
//! `t = -K_0(P_a) / K_1(P_a)` at an FB anchor `P_a` drops residual degree to **`4`** (`1/24` split rate —
//! `5x` higher than R3's `deg 5` node lines and `210x` higher than general lines!).
//! Moreover, `div(K_{t_1} / K_{t_2}) = sum_{i=1}^5 [P_i] - sum_{j=1}^5 [Q_j] == 0` in `Pic^0(D'_7)`
//! with ZERO node-class remainder!

use crate::field::{fp_add, fp_batch_inv, fp_mul, fp_neg, OpCounter};
use crate::khuri_makdisi::rref_mod_p;
use crate::plane_septic::{PlaneSeptic7, SEPTIC_NODES};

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
    pub pic0_relations: usize,
    pub setup_fpm: u64,
    pub relation_fpm: u64,
    pub fpm_per_relation: f64,
}

impl AdjointCubicPencil7 {
    /// Solves the `8 x 10` linear system `K(N_k) = 0` (`k = 0..8`) for the 2D nullspace `span(K_0, K_1)`.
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

    /// Sieves the entire 1-parameter Adjoint Cubic Pencil `K_0 + t K_1 = 0` (`t in F_p`) in ONE
    /// `fp_batch_inv` over all smooth FB points: `t_j = -K_0(P_j) / K_1(P_j)`.
    /// Every bucket `t` with `cnt == 5` yields a pure `Pic^0(D'_7)` divisor `sum_{i=1}^5 [P_i]`.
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

        let mut deg5_full_hits = 0usize;
        let mut deg5_4hit_vieta = 0usize;
        let mut sections: Vec<Vec<usize>> = Vec::new();
        for &t_u32 in &touched {
            let cnt = b_cnt[t_u32 as usize];
            if cnt == 5 {
                let mut pts = Vec::with_capacity(5);
                let mut cur = b_head[t_u32 as usize];
                while cur != u32::MAX {
                    let (j, nxt) = node_fb[cur as usize];
                    pts.push(j);
                    cur = nxt;
                }
                pts.sort_unstable();
                deg5_full_hits += 1;
                sections.push(pts);
            } else if cnt == 4 {
                deg5_4hit_vieta += 1;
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
            pic0_relations,
            setup_fpm: self.setup_fpm,
            relation_fpm: rel_fpm,
            fpm_per_relation,
        };
        (rep, sections)
    }
}
