//! Lead G8-L4 Linear Algebra & Automorphism Folding:
//! - `Zeta17Folder`: `zeta_{17}` automorphism-equivariant 17x folding of both
//!   degree-1 factor-base places and irreducible degree-2 large-prime orbits on
//!   `C_8: y^2 = x^{17} + a` (`p = 1 mod 34`).
//! - Iterative 2-core gain-graph peeler (`peel_2core`) keeping `[A_FB | B_LP]`
//!   completely unmaterialized (zero spanning-tree path fill-in).
//! - Unmaterialized implicit 2-core sparse Wiedemann solver modulo prime `r`
//!   (`U256`) with Kaltofen-Saunders diagonal preconditioning + Berlekamp-Massey,
//!   plus dense Gaussian elimination for the Enge-Gaudry `B=2` dense baseline.

use std::collections::HashMap;

use crate::bigint::{Prng, U256};
use crate::curve::{Curve8, Div8};
use crate::field::OpCounter;
use crate::sieve::Relation;
use crate::splitting::{FactorBase1, QuadPlace};

/// A sparse row `sum_{(col, coeff)} coeff * x[col] == rhs (mod r)`.
#[derive(Clone, Debug)]
pub struct SparseRow {
    pub entries: Vec<(usize, U256)>,
    pub rhs: U256,
}

impl SparseRow {
    pub fn canonicalize(&mut self, r: U256) {
        self.entries.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(usize, U256)> = Vec::with_capacity(self.entries.len());
        for &(col, val) in &self.entries {
            let v = if val >= r { val.div_rem(r).1 } else { val };
            if v.is_zero() {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == col {
                    last.1 = last.1.add_mod(v, r);
                    continue;
                }
            }
            merged.push((col, v));
        }
        merged.retain(|&(_, v)| !v.is_zero());
        self.entries = merged;
    }
}

/// Statistics from linear-algebra phase.
#[derive(Clone, Copy, Debug, Default)]
pub struct LaStats {
    pub num_rows: usize,
    pub num_cols: usize,
    pub num_fb_cols: usize,
    pub num_lp_cols: usize,
    pub nnz: usize,
    pub max_row_weight: usize,
    pub mod_r_muls: u64,
    pub mod_r_adds: u64,
    pub mod_r_invs: u64,
    pub weighted_ops: OpCounter,
}

#[inline]
fn limb_mul_weight(r: U256) -> u64 {
    let limbs = r.bits().div_ceil(64).max(1) as u64;
    limbs * limbs
}

#[inline]
fn limb_add_weight(r: U256) -> u64 {
    r.bits().div_ceil(64).max(1) as u64
}

/// Canonical folded key for a degree-2 irreducible quadratic place orbit under `<phi_omega>`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QuadOrbitKey {
    pub q0: u64,
    pub q1: u64,
}

/// `Zeta_{17}` automorphism-equivariant folder on `C_8: y^2 = x^{17} + a` (`p = 1 mod 34`).
#[derive(Clone, Debug)]
pub struct Zeta17Folder {
    pub p: u64,
    pub r: U256,
    pub omega_pows: [u64; 17],
    /// Eigenvalue `lambda in (Z/rZ)^*` such that `phi_omega(D) = [lambda] D` on `<D_1>`.
    pub lambda: U256,
    /// Powers `lambda^0 .. lambda^{16} mod r`.
    pub lambda_pows: [U256; 17],
    /// Number of folded degree-1 orbit columns (`|FB| / 17`).
    pub num_deg1_orbits: usize,
    /// Map from unfolded `FactorBase1` index -> `Option<(orbit_col, gain mod r)>` (`None` if `x == 0`, 17-torsion).
    pub deg1_map: Vec<Option<(usize, U256)>>,
}

impl Zeta17Folder {
    /// Discover the exact eigenvalue `lambda mod r` of `phi_omega` strictly from coordinates of `d1`
    /// (zero secret `d` access!) and construct the 17x folded factor-base map.
    pub fn build(curve: &Curve8, fb: &FactorBase1, d1: Div8, r: U256) -> Result<Self, String> {
        let omega_pows = curve
            .zeta17_pows
            .ok_or_else(|| "Zeta17Folder requires cyclic x^{17}+a curve".to_string())?;
        let p = curve.p();
        if r.rem_u64(17) != 1 {
            return Err(format!("subgroup order r={r} is not congruent to 1 mod 17"));
        }

        // Find a primitive 17th root of unity `mu` in (Z/rZ)^*
        let (exp17, rem) = r.sub(U256::ONE).div_rem_u64(17);
        assert_eq!(rem, 0);
        let mut mu = U256::ONE;
        let mut base = 2u64;
        while mu.is_one() {
            mu = U256::from_u64(base).pow_mod(exp17, r);
            base += 1;
        }

        // Compute `phi_omega(d1)` and test the 16 non-trivial powers `mu^k` (`k = 1..=16`)
        let target_phi = curve.apply_zeta17(d1, 1);
        let mut cur_lam = mu;
        let mut found_lambda = None;
        for _ in 1..=16 {
            if curve.mul_u256(d1, cur_lam) == target_phi {
                found_lambda = Some(cur_lam);
                break;
            }
            cur_lam = cur_lam.mul_mod(mu, r);
        }
        let lambda =
            found_lambda.ok_or_else(|| "phi_omega does not act as a scalar on <d1>".to_string())?;

        let mut lambda_pows = [U256::ONE; 17];
        for i in 1..17 {
            lambda_pows[i] = lambda_pows[i - 1].mul_mod(lambda, r);
        }

        // Group degree-1 factor-base points into `<phi_omega>` orbits (`x -> omega^k * x`)
        let mut orbit_by_rep_x: HashMap<u64, usize> = HashMap::new();
        let mut deg1_map = Vec::with_capacity(fb.places.len());
        for pl in &fb.places {
            if pl.x == 0 {
                // `17 * [(0, y) - inf] = div(y - y_0) = 0`, so log == 0 mod r (`r != 17`)
                deg1_map.push(None);
                continue;
            }
            // Find `j_inv in 0..17` minimizing `x * omega^{j_inv} mod p`
            let mut best_x = u64::MAX;
            let mut best_j_inv = 0usize;
            for (j_inv, &om) in omega_pows.iter().enumerate() {
                let cand = ((u128::from(pl.x) * u128::from(om)) % u128::from(p)) as u64;
                if cand < best_x {
                    best_x = cand;
                    best_j_inv = j_inv;
                }
            }
            // Then `pl.x == best_x * omega^{k}` with `k = (17 - best_j_inv) % 17`
            let k_shift = (17 - best_j_inv) % 17;
            let next_id = orbit_by_rep_x.len();
            let oid = *orbit_by_rep_x.entry(best_x).or_insert(next_id);
            deg1_map.push(Some((oid, lambda_pows[k_shift])));
        }

        Ok(Self {
            p,
            r,
            omega_pows,
            lambda,
            lambda_pows,
            num_deg1_orbits: orbit_by_rep_x.len(),
            deg1_map,
        })
    }

    /// Map an irreducible quadratic place `qp` to `(QuadOrbitKey, gain mod r)` such that
    /// `log(qp) == gain * log(rep_orbit) mod r`.
    pub fn fold_quad(&self, qp: &QuadPlace) -> (QuadOrbitKey, U256) {
        let p = self.p;
        // Applying `phi_{omega^{j_inv}}` maps `[x^2 + q1*x + q0, v1*x + v0]` to
        // `[x^2 + (omega^{j_inv} q1) x + (omega^{2*j_inv} q0), (omega^{-j_inv} v1) x + v0]`.
        let mut best_key = (u64::MAX, u64::MAX);
        let mut best_j_inv = 0usize;
        for j_inv in 0..17 {
            let om1 = self.omega_pows[j_inv];
            let om2 = self.omega_pows[(2 * j_inv) % 17];
            let q0_new = ((u128::from(qp.q0) * u128::from(om2)) % u128::from(p)) as u64;
            let q1_new = ((u128::from(qp.q1) * u128::from(om1)) % u128::from(p)) as u64;
            let cand = (q0_new, q1_new);
            if cand < best_key {
                best_key = cand;
                best_j_inv = j_inv;
            }
        }
        // Check orientation of `V_rep = (omega^{-best_j_inv} v1) x + v0` against canonical half
        let om_neg = self.omega_pows[(17 - best_j_inv) % 17];
        let v1_rep = ((u128::from(qp.v1_canon) * u128::from(om_neg)) % u128::from(p)) as u64;
        let v0_rep = qp.v0_canon;
        let half = (p - 1) / 2;
        let flipped = if v1_rep != 0 {
            v1_rep > half
        } else {
            v0_rep > half
        };
        // `phi_{omega^{best_j_inv}}(qp) = +- rep`  ==>  `qp = +- phi_{omega^{k}}(rep)`
        let k_shift = (17 - best_j_inv) % 17;
        let gain = if flipped {
            self.lambda_pows[k_shift].neg_mod(self.r)
        } else {
            self.lambda_pows[k_shift]
        };
        (
            QuadOrbitKey {
                q0: best_key.0,
                q1: best_key.1,
            },
            gain,
        )
    }

    #[inline]
    pub fn signed_coeff(&self, count: i32, gain: U256) -> U256 {
        if count == 0 {
            return U256::ZERO;
        }
        let mag = U256::from_u64(count.unsigned_abs() as u64).mul_mod(gain, self.r);
        if count > 0 {
            mag
        } else {
            mag.neg_mod(self.r)
        }
    }
}

/// Convert a signed `i32` multiplicity into `U256 mod r`.
#[inline]
pub fn signed_i32_mod_r(c: i32, r: U256) -> U256 {
    if c == 0 {
        U256::ZERO
    } else if c > 0 {
        U256::from_u64(c as u64).div_rem(r).1
    } else {
        U256::from_u64(c.unsigned_abs() as u64)
            .div_rem(r)
            .1
            .neg_mod(r)
    }
}

/// Result of iterative 2-core pruning on `[A_FB | B_LP]`.
#[derive(Clone, Debug)]
pub struct TwoCoreSystem<K> {
    /// Active homogeneous rows over compacted columns `0..total_cols`.
    pub rows: Vec<SparseRow>,
    /// Map from original FB/orbit index -> compact column index `0..num_fb_cols`.
    pub fb_to_col: HashMap<usize, usize>,
    /// Map from surviving 2-core LP key -> compact column index `num_fb_cols..total_cols`.
    pub lp_to_col: HashMap<K, usize>,
    pub num_fb_cols: usize,
    pub total_cols: usize,
}

/// Compact raw relation row separating degree-1 factor-base terms and LP terms.
pub type RawRelRow<K> = (Vec<(usize, U256)>, Vec<(K, U256)>);

/// Build and iteratively 2-core-peel an unmaterialized sparse system `[A_FB | B_LP]`
/// from raw `(fb_terms, lp_terms)` homogeneous rows modulo `r`.
/// Deduplicates projectively identical rows (equal up to nonzero scalar multiple mod `r`)
/// BEFORE computing LP degrees so repeated relations can never create fake 2-cycles!
pub fn build_2core_system<K>(raw_rows: &[RawRelRow<K>], r: U256) -> TwoCoreSystem<K>
where
    K: Copy + Eq + Ord + std::hash::Hash,
{
    // Deduplicate projectively identical rows up to nonzero scalar multiple mod r
    let mut seen_rows: std::collections::HashSet<RawRelRow<K>> =
        std::collections::HashSet::with_capacity(raw_rows.len());
    let mut unique_rows: Vec<RawRelRow<K>> = Vec::with_capacity(raw_rows.len());
    for (fbs, lps) in raw_rows {
        let mut f_clean: Vec<(usize, U256)> = fbs
            .iter()
            .filter_map(|&(i, v)| {
                let vr = if v >= r { v.div_rem(r).1 } else { v };
                if vr.is_zero() {
                    None
                } else {
                    Some((i, vr))
                }
            })
            .collect();
        f_clean.sort_unstable_by_key(|&(i, _)| i);
        let mut l_clean: Vec<(K, U256)> = lps
            .iter()
            .filter_map(|&(k, v)| {
                let vr = if v >= r { v.div_rem(r).1 } else { v };
                if vr.is_zero() {
                    None
                } else {
                    Some((k, vr))
                }
            })
            .collect();
        l_clean.sort_unstable_by_key(|&(k, _)| k);
        if f_clean.is_empty() && l_clean.is_empty() {
            continue;
        }
        // Normalize by inverse of first non-zero coefficient for projective deduplication
        let first_coeff = f_clean
            .first()
            .map(|&(_, v)| v)
            .unwrap_or_else(|| l_clean[0].1);
        let inv_first = first_coeff.inv_mod(r).unwrap_or(U256::ONE);
        let f_norm: Vec<(usize, U256)> = f_clean
            .iter()
            .map(|&(i, v)| (i, v.mul_mod(inv_first, r)))
            .collect();
        let l_norm: Vec<(K, U256)> = l_clean
            .iter()
            .map(|&(k, v)| (k, v.mul_mod(inv_first, r)))
            .collect();
        if seen_rows.insert((f_norm, l_norm)) {
            unique_rows.push((f_clean, l_clean));
        }
    }

    let raw_rows = &unique_rows;
    let n_raw = raw_rows.len();
    let mut alive = vec![true; n_raw];

    // Index all unique LP keys
    let mut lp_id_map: HashMap<K, usize> = HashMap::new();
    let mut lp_keys: Vec<K> = Vec::new();
    let mut row_lps: Vec<Vec<(usize, U256)>> = Vec::with_capacity(n_raw);

    for (_, lps) in raw_rows {
        let mut r_list = Vec::with_capacity(lps.len());
        for &(k, v) in lps {
            if v.is_zero() {
                continue;
            }
            let id = match lp_id_map.get(&k) {
                Some(&id) => id,
                None => {
                    let id = lp_keys.len();
                    lp_keys.push(k);
                    lp_id_map.insert(k, id);
                    id
                }
            };
            r_list.push((id, v));
        }
        row_lps.push(r_list);
    }

    // Build incidence lists and iteratively prune LP vertices with degree <= 1
    let n_lp = lp_keys.len();
    let mut lp_deg = vec![0usize; n_lp];
    let mut lp_adj: Vec<Vec<usize>> = vec![Vec::new(); n_lp];
    for (row_idx, lps) in row_lps.iter().enumerate() {
        for &(lp_id, _) in lps {
            lp_deg[lp_id] += 1;
            lp_adj[lp_id].push(row_idx);
        }
    }

    let mut queue: Vec<usize> = (0..n_lp).filter(|&id| lp_deg[id] == 1).collect();
    while let Some(lp_id) = queue.pop() {
        if lp_deg[lp_id] != 1 {
            continue;
        }
        for &row_idx in &lp_adj[lp_id] {
            if !alive[row_idx] {
                continue;
            }
            alive[row_idx] = false;
            for &(other_lp, _) in &row_lps[row_idx] {
                if lp_deg[other_lp] > 0 {
                    lp_deg[other_lp] -= 1;
                    if lp_deg[other_lp] == 1 {
                        queue.push(other_lp);
                    }
                }
            }
        }
    }

    // Compact surviving FB columns and surviving 2-core LP columns
    let mut fb_to_col: HashMap<usize, usize> = HashMap::new();
    let mut lp_to_col: HashMap<K, usize> = HashMap::new();
    let mut surviving_indices = Vec::new();
    for (row_idx, &is_alive) in alive.iter().enumerate() {
        if !is_alive {
            continue;
        }
        surviving_indices.push(row_idx);
        for &(fb_idx, v) in &raw_rows[row_idx].0 {
            if !v.is_zero() {
                let next = fb_to_col.len();
                fb_to_col.entry(fb_idx).or_insert(next);
            }
        }
    }
    let num_fb_cols = fb_to_col.len();
    for &row_idx in &surviving_indices {
        for &(lp_id, v) in &row_lps[row_idx] {
            if !v.is_zero() {
                let key = lp_keys[lp_id];
                let next = num_fb_cols + lp_to_col.len();
                lp_to_col.entry(key).or_insert(next);
            }
        }
    }
    let total_cols = num_fb_cols + lp_to_col.len();

    let mut rows = Vec::with_capacity(surviving_indices.len());
    for row_idx in surviving_indices {
        let mut entries = Vec::with_capacity(raw_rows[row_idx].0.len() + row_lps[row_idx].len());
        for &(fb_idx, v) in &raw_rows[row_idx].0 {
            if let Some(&col) = fb_to_col.get(&fb_idx) {
                entries.push((col, v));
            }
        }
        for &(lp_id, v) in &row_lps[row_idx] {
            if let Some(&col) = lp_to_col.get(&lp_keys[lp_id]) {
                entries.push((col, v));
            }
        }
        let mut row = SparseRow {
            entries,
            rhs: U256::ZERO,
        };
        row.canonicalize(r);
        if !row.entries.is_empty() {
            rows.push(row);
        }
    }

    TwoCoreSystem {
        rows,
        fb_to_col,
        lp_to_col,
        num_fb_cols,
        total_cols,
    }
}

/// Helper to convert raw unfolded `Relation`s into `(fb_terms, lp_terms)` modulo `r`.
pub fn relations_to_unfolded_rows(rels: &[Relation], r: U256) -> Vec<RawRelRow<QuadPlace>> {
    let mut out = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut fb_t = Vec::with_capacity(rel.deg1_terms.len());
        for &(idx, c) in &rel.deg1_terms {
            let v = signed_i32_mod_r(c, r);
            if !v.is_zero() {
                fb_t.push((idx, v));
            }
        }
        let mut lp_t = Vec::with_capacity(rel.quad_terms.len());
        for &(qp, c) in &rel.quad_terms {
            let v = signed_i32_mod_r(c, r);
            if !v.is_zero() {
                lp_t.push((qp, v));
            }
        }
        out.push((fb_t, lp_t));
    }
    out
}

/// Helper to convert `Relation`s into 17x `Zeta17`-folded `(orbit_terms, quad_orbit_terms)` mod `r`.
pub fn relations_to_folded_rows(
    rels: &[Relation],
    folder: &Zeta17Folder,
) -> Vec<RawRelRow<QuadOrbitKey>> {
    let r = folder.r;
    let mut out = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut fb_acc: HashMap<usize, U256> = HashMap::new();
        for &(idx, c) in &rel.deg1_terms {
            if let Some((oid, gain)) = folder.deg1_map[idx] {
                let term = folder.signed_coeff(c, gain);
                let slot = fb_acc.entry(oid).or_insert(U256::ZERO);
                *slot = slot.add_mod(term, r);
            }
        }
        let fb_t: Vec<(usize, U256)> = fb_acc.into_iter().filter(|&(_, v)| !v.is_zero()).collect();

        let mut lp_acc: HashMap<QuadOrbitKey, U256> = HashMap::new();
        for &(qp, c) in &rel.quad_terms {
            let (okey, gain) = folder.fold_quad(&qp);
            let term = folder.signed_coeff(c, gain);
            let slot = lp_acc.entry(okey).or_insert(U256::ZERO);
            *slot = slot.add_mod(term, r);
        }
        let lp_t: Vec<(QuadOrbitKey, U256)> =
            lp_acc.into_iter().filter(|&(_, v)| !v.is_zero()).collect();

        if !fb_t.is_empty() || !lp_t.is_empty() {
            out.push((fb_t, lp_t));
        }
    }
    out
}

/// Berlekamp-Massey over `F_r` (`U256`) returning connection polynomial `c` (`c[0] = 1`)
/// such that `sum_{j=0}^L c[j] * s[i - j] == 0 (mod r)` for all `i >= L`.
fn berlekamp_massey_u256(
    seq: &[U256],
    r: U256,
    muls: &mut u64,
    adds: &mut u64,
    invs: &mut u64,
) -> Vec<U256> {
    let mut c = vec![U256::ONE];
    let mut b = vec![U256::ONE];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = U256::ONE;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            if !c[i].is_zero() && !seq[n - i].is_zero() {
                d = d.add_mod(c[i].mul_mod(seq[n - i], r), r);
                *muls += 1;
                *adds += 1;
            }
        }
        if d.is_zero() {
            m_shift += 1;
        } else {
            let t = c.clone();
            let inv_b = b_disc.inv_mod(r).expect("b_disc non-zero mod prime r");
            *invs += 1;
            let coef = d.mul_mod(inv_b, r);
            *muls += 1;
            if c.len() < b.len() + m_shift {
                c.resize(b.len() + m_shift, U256::ZERO);
            }
            for (i, &bi) in b.iter().enumerate() {
                if !bi.is_zero() {
                    let sub_v = coef.mul_mod(bi, r);
                    c[i + m_shift] = c[i + m_shift].sub_mod(sub_v, r);
                    *muls += 1;
                    *adds += 1;
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m_shift = 1;
            } else {
                m_shift += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Unmaterialized implicit 2-core sparse Wiedemann solver for a consistent
/// sparse linear system `A x == b (mod r)` (`rows.len() >= num_cols`).
/// Uses Kaltofen-Saunders diagonal preconditioning `K(v) = D * A^T * R * A * v`,
/// never materializing `A^T A`!
pub fn solve_sparse_wiedemann_u256(
    rows: &[SparseRow],
    num_cols: usize,
    num_fb_cols: usize,
    r: U256,
    seed: u64,
) -> Option<(Vec<U256>, LaStats)> {
    let m = rows.len();
    let n = num_cols;
    if n == 0 || m < n {
        return None;
    }

    let nnz: usize = rows.iter().map(|row| row.entries.len()).sum();
    let max_row_weight = rows.iter().map(|row| row.entries.len()).max().unwrap_or(0);
    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;
    let mut rng = Prng::new(seed ^ 0x57_1E_DE_AA);

    // Up to 4 randomized diagonal preconditioners `(R, D)` (Kaltofen-Saunders)
    for _attempt in 0..4 {
        let diag_r: Vec<U256> = (0..m).map(|_| rng.next_nonzero_u256_below(r)).collect();
        let diag_d: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r)).collect();
        let proj_u: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r)).collect();

        // Compute `b_tilde = D * A^T * R * b`
        let mut b_tilde = vec![U256::ZERO; n];
        for (i, row) in rows.iter().enumerate() {
            if row.rhs.is_zero() {
                continue;
            }
            let rb = diag_r[i].mul_mod(row.rhs, r);
            muls += 1;
            for &(col, val) in &row.entries {
                b_tilde[col] = b_tilde[col].add_mod(val.mul_mod(rb, r), r);
                muls += 1;
                adds += 1;
            }
        }
        for (col, bt) in b_tilde.iter_mut().enumerate() {
            if !bt.is_zero() {
                *bt = bt.mul_mod(diag_d[col], r);
                muls += 1;
            }
        }

        // Helper closure: apply `K(v) = D * A^T * R * (A * v)` in `O(nnz)`
        let apply_k = |v: &[U256], muls: &mut u64, adds: &mut u64| -> Vec<U256> {
            let mut out = vec![U256::ZERO; n];
            for (i, row) in rows.iter().enumerate() {
                let mut dot = U256::ZERO;
                for &(col, val) in &row.entries {
                    if !v[col].is_zero() {
                        dot = dot.add_mod(val.mul_mod(v[col], r), r);
                        *muls += 1;
                        *adds += 1;
                    }
                }
                if dot.is_zero() {
                    continue;
                }
                let scaled = diag_r[i].mul_mod(dot, r);
                *muls += 1;
                for &(col, val) in &row.entries {
                    out[col] = out[col].add_mod(val.mul_mod(scaled, r), r);
                    *muls += 1;
                    *adds += 1;
                }
            }
            for (col, slot) in out.iter_mut().enumerate() {
                if !slot.is_zero() {
                    *slot = slot.mul_mod(diag_d[col], r);
                    *muls += 1;
                }
            }
            out
        };

        // Generate Krylov sequence `s_t = <proj_u, K^t b_tilde>` for `t = 0 .. 2*n`
        let seq_len = 2 * n + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_tilde.clone();
        for t in 0..seq_len {
            let mut dot = U256::ZERO;
            for col in 0..n {
                if !cur[col].is_zero() {
                    dot = dot.add_mod(proj_u[col].mul_mod(cur[col], r), r);
                    muls += 1;
                    adds += 1;
                }
            }
            seq.push(dot);
            if t + 1 < seq_len {
                cur = apply_k(&cur, &mut muls, &mut adds);
            }
        }

        // Berlekamp-Massey returns `c` with `c[0] = 1` and `sum_{j=0}^d c[j] s[t - j] == 0`,
        // i.e. minimal polynomial `f(X) = sum_{j=0}^d c[d - j] X^j` so `f(0) = c[d]`,
        // `f(K) b_tilde = 0`:
        // `c[d] b_tilde + K * (c[d-1] b_tilde + c[d-2] K b_tilde + ... + c[0] K^{d-1} b_tilde) = 0`!
        let c_poly = berlekamp_massey_u256(&seq, r, &mut muls, &mut adds, &mut invs);
        let mut deg = c_poly.len().saturating_sub(1);
        while deg > 0 && c_poly[deg].is_zero() {
            deg -= 1;
        }
        if deg == 0 {
            continue;
        }
        let Some(inv_c0) = c_poly[deg].inv_mod(r) else {
            continue;
        };
        invs += 1;
        let neg_inv_c0 = inv_c0.neg_mod(r);

        // Reconstruct `x = -c[deg]^{-1} * sum_{j=0}^{deg-1} c[deg - 1 - j] * K^j b_tilde`
        // via Horner: `acc = c[0] b_tilde; for j in 1..deg { acc = K(acc) + c[j] b_tilde; }`!
        let mut acc = vec![U256::ZERO; n];
        for col in 0..n {
            acc[col] = b_tilde[col].mul_mod(c_poly[0], r);
            muls += 1;
        }
        for &cj in c_poly.iter().take(deg).skip(1) {
            acc = apply_k(&acc, &mut muls, &mut adds);
            if !cj.is_zero() {
                for col in 0..n {
                    if !b_tilde[col].is_zero() {
                        acc[col] = acc[col].add_mod(b_tilde[col].mul_mod(cj, r), r);
                        muls += 1;
                        adds += 1;
                    }
                }
            }
        }
        for slot in &mut acc {
            if !slot.is_zero() {
                *slot = slot.mul_mod(neg_inv_c0, r);
                muls += 1;
            }
        }

        // Exact verification `A * acc == b (mod r)` on every row!
        let mut ok = true;
        for row in rows {
            let mut dot = U256::ZERO;
            for &(col, val) in &row.entries {
                if !acc[col].is_zero() {
                    dot = dot.add_mod(val.mul_mod(acc[col], r), r);
                    muls += 1;
                    adds += 1;
                }
            }
            if dot != row.rhs {
                ok = false;
                break;
            }
        }

        if ok {
            let mw = limb_mul_weight(r);
            let aw = limb_add_weight(r);
            let stats = LaStats {
                num_rows: m,
                num_cols: n,
                num_fb_cols,
                num_lp_cols: n.saturating_sub(num_fb_cols),
                nnz,
                max_row_weight,
                mod_r_muls: muls,
                mod_r_adds: adds,
                mod_r_invs: invs,
                weighted_ops: OpCounter {
                    fmul: muls * mw,
                    fsqr: 0,
                    fadd: adds * aw,
                    finv: invs * mw,
                },
            };
            return Some((acc, stats));
        }
    }
    None
}

/// Exact dense Gaussian elimination modulo prime `r` (`U256`) for `Baseline-IC-B2-Dense`
/// (Enge-Gaudry dense `B=2` baseline) and small-`r` fallback.
pub fn solve_dense_gauss_u256(
    rows: &[SparseRow],
    num_cols: usize,
    num_fb_cols: usize,
    r: U256,
) -> Option<(Vec<U256>, LaStats)> {
    let m = rows.len();
    let n = num_cols;
    if n == 0 || m < n {
        return None;
    }
    let nnz: usize = rows.iter().map(|row| row.entries.len()).sum();
    let max_row_weight = rows.iter().map(|row| row.entries.len()).max().unwrap_or(0);

    let mut mat = vec![vec![U256::ZERO; n + 1]; m];
    for (i, row) in rows.iter().enumerate() {
        for &(col, val) in &row.entries {
            mat[i][col] = mat[i][col].add_mod(val, r);
        }
        mat[i][n] = row.rhs;
    }

    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;

    let mut piv_row = 0usize;
    let mut piv_cols = vec![None; n];
    for col in 0..n {
        let found = (piv_row..m).find(|&row_i| !mat[row_i][col].is_zero())?;
        if found != piv_row {
            mat.swap(piv_row, found);
        }
        let inv_pv = mat[piv_row][col].inv_mod(r)?;
        invs += 1;
        for slot in mat[piv_row].iter_mut().take(n + 1).skip(col) {
            if !slot.is_zero() {
                *slot = slot.mul_mod(inv_pv, r);
                muls += 1;
            }
        }
        for row_i in 0..m {
            if row_i == piv_row || mat[row_i][col].is_zero() {
                continue;
            }
            let factor = mat[row_i][col];
            mat[row_i][col] = U256::ZERO;
            for j in (col + 1)..=n {
                let pv_val = mat[piv_row][j];
                if !pv_val.is_zero() {
                    let sub_v = factor.mul_mod(pv_val, r);
                    mat[row_i][j] = mat[row_i][j].sub_mod(sub_v, r);
                    muls += 1;
                    adds += 1;
                }
            }
        }
        piv_cols[col] = Some(piv_row);
        piv_row += 1;
    }

    // Check consistency on remaining rows `piv_row..m`
    for row in mat.iter().take(m).skip(piv_row) {
        if !row[n].is_zero() {
            return None;
        }
    }

    let mut sol = vec![U256::ZERO; n];
    for col in 0..n {
        if let Some(ri) = piv_cols[col] {
            sol[col] = mat[ri][n];
        }
    }

    let mw = limb_mul_weight(r);
    let aw = limb_add_weight(r);
    let stats = LaStats {
        num_rows: m,
        num_cols: n,
        num_fb_cols,
        num_lp_cols: n.saturating_sub(num_fb_cols),
        nnz,
        max_row_weight,
        mod_r_muls: muls,
        mod_r_adds: adds,
        mod_r_invs: invs,
        weighted_ops: OpCounter {
            fmul: muls * mw,
            fsqr: 0,
            fadd: adds * aw,
            finv: invs * mw,
        },
    };
    Some((sol, stats))
}
