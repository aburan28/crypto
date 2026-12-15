//! R2-L4: Bounded-Degree `D_cap` (`D_cap in {0, 2, 3, 4}`) 2-Core Graph Contraction,
//! Sparse Wiedemann over `Z/rZ` (`u128`), and Order-Free Multi-Prime CRT Sparse Wiedemann.

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::field::{
    add_mod_u128, gcd_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCounter,
    Rng64,
};

#[derive(Clone, Debug)]
pub struct LpRelation {
    pub fb_terms: Vec<(usize, u128)>,
    pub lp_terms: Vec<(u64, u128)>,
    pub rhs: u128,
}

impl LpRelation {
    pub fn canonicalize(
        mut fb_terms: Vec<(usize, u128)>,
        mut lp_terms: Vec<(u64, u128)>,
        rhs: u128,
        r: u128,
    ) -> Option<Self> {
        fb_terms.sort_unstable_by_key(|&(j, _)| j);
        let mut m_fb: Vec<(usize, u128)> = Vec::with_capacity(fb_terms.len());
        for (j, c) in fb_terms {
            let cr = c % r;
            if cr == 0 {
                continue;
            }
            if let Some(last) = m_fb.last_mut() {
                if last.0 == j {
                    last.1 = add_mod_u128(last.1, cr, r);
                    if last.1 == 0 {
                        m_fb.pop();
                    }
                    continue;
                }
            }
            m_fb.push((j, cr));
        }
        lp_terms.sort_unstable_by_key(|&(k, _)| k);
        let mut m_lp: Vec<(u64, u128)> = Vec::with_capacity(lp_terms.len());
        for (k, w) in lp_terms {
            let wr = w % r;
            if wr == 0 {
                continue;
            }
            if let Some(last) = m_lp.last_mut() {
                if last.0 == k {
                    last.1 = add_mod_u128(last.1, wr, r);
                    if last.1 == 0 {
                        m_lp.pop();
                    }
                    continue;
                }
            }
            m_lp.push((k, wr));
        }
        if m_fb.is_empty() && m_lp.is_empty() {
            return None;
        }
        Some(Self {
            fb_terms: m_fb,
            lp_terms: m_lp,
            rhs: rhs % r,
        })
    }

    pub fn dedup_signature(&self, r: u128) -> u64 {
        let lead = if !self.fb_terms.is_empty() {
            self.fb_terms[0].1
        } else {
            self.lp_terms[0].1
        };
        let inv = inv_mod_u128(lead, r).unwrap_or(1);
        let mut h = 0xCBF2_9CE4_8422_2325u64;
        let mix = |h: &mut u64, v: u64| {
            *h ^= v;
            *h = h.wrapping_mul(0x0100_0000_01B3);
        };
        mix(&mut h, self.fb_terms.len() as u64);
        for &(j, c) in &self.fb_terms {
            let cn = mul_mod_u128(c, inv, r);
            mix(&mut h, j as u64);
            mix(&mut h, cn as u64);
        }
        mix(&mut h, 0xFFFF_FFFF);
        for &(k, w) in &self.lp_terms {
            let wn = mul_mod_u128(w, inv, r);
            mix(&mut h, k);
            mix(&mut h, wn as u64);
        }
        let rn = mul_mod_u128(self.rhs, inv, r);
        mix(&mut h, rn as u64);
        h
    }
}

#[derive(Clone, Debug)]
pub struct LinAlgSolution {
    pub fb_logs: Vec<Option<u128>>,
    pub lp_logs: HashMap<u64, u128>,
    pub rows_2core: usize,
    pub cols_active_fb: usize,
    pub cols_2core_lp_before: usize,
    pub cols_2core_lp_after: usize,
    pub raw_2core_nnz: usize,
    pub operator_nnz: usize,
    pub wiedemann_succeeded: bool,
}

pub fn prune_2core(relations: &[LpRelation]) -> (Vec<LpRelation>, Vec<u64>) {
    let n = relations.len();
    let mut alive = vec![true; n];
    let mut lp_inc: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    let mut lp_deg: BTreeMap<u64, usize> = BTreeMap::new();
    for (idx, rel) in relations.iter().enumerate() {
        for &(k, _) in &rel.lp_terms {
            lp_inc.entry(k).or_default().push(idx);
            *lp_deg.entry(k).or_insert(0) += 1;
        }
    }
    let mut queue: VecDeque<u64> = lp_deg
        .iter()
        .filter_map(|(&k, &d)| if d == 1 { Some(k) } else { None })
        .collect();
    while let Some(k) = queue.pop_front() {
        if lp_deg.get(&k).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(inc) = lp_inc.get(&k) {
            for &r_idx in inc {
                if alive[r_idx] {
                    alive[r_idx] = false;
                    for &(ok, _) in &relations[r_idx].lp_terms {
                        if let Some(d) = lp_deg.get_mut(&ok) {
                            *d -= 1;
                            if *d == 1 {
                                queue.push_back(ok);
                            }
                        }
                    }
                }
            }
        }
    }
    let mut surviving_lps: Vec<u64> = lp_deg
        .into_iter()
        .filter_map(|(k, d)| if d >= 2 { Some(k) } else { None })
        .collect();
    surviving_lps.sort_unstable();
    let kept = relations
        .iter()
        .enumerate()
        .filter_map(|(i, rel)| if alive[i] { Some(rel.clone()) } else { None })
        .collect();
    (kept, surviving_lps)
}

type WorkRow = (Vec<(usize, u128)>, Vec<(u64, u128)>, u128);
type LpPivot = (u64, Vec<(usize, u128)>, Vec<(u64, u128)>, u128);

/// R2-L4: Bounded-Degree `D_cap` 2-Core Graph Contraction + Sparse Wiedemann over `Z/rZ`.
///
/// - `d_cap == 0`: pure Implicit 2-Core (zero contraction, zero fill-in).
/// - `d_cap in {2, 3, 4}`: iteratively contracts every LP vertex of degree `<= d_cap`,
///   compressing active Wiedemann dimension toward `|B|` while keeping row weight strictly bounded.
/// - `d_cap == usize::MAX`: full spanning-tree LP elimination down to `FB_1` only.
pub fn solve_bounded_dcap_wiedemann(
    relations: &[LpRelation],
    num_fb_cols: usize,
    known_zero_fb: &[bool],
    d_cap: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<LinAlgSolution> {
    let (kept_rows, surviving_lps) = prune_2core(relations);
    if kept_rows.is_empty() {
        return None;
    }

    let mut fb_touched = vec![false; num_fb_cols];
    for row in &kept_rows {
        for &(j, _) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                fb_touched[j] = true;
            }
        }
    }
    let mut fb_to_compact = vec![usize::MAX; num_fb_cols];
    let mut compact_to_fb = Vec::new();
    for j in 0..num_fb_cols {
        if fb_touched[j] {
            fb_to_compact[j] = compact_to_fb.len();
            compact_to_fb.push(j);
        }
    }
    let cols_active_fb = compact_to_fb.len();
    if cols_active_fb == 0 {
        return None;
    }
    let cols_2core_lp_before = surviving_lps.len();
    if kept_rows.len() < cols_active_fb + cols_2core_lp_before {
        return None;
    }

    let mut raw_nnz = 0usize;
    let mut work_rows: Vec<WorkRow> = Vec::with_capacity(kept_rows.len());
    for row in &kept_rows {
        let mut fbs = Vec::with_capacity(row.fb_terms.len());
        for &(j, c) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                fbs.push((fb_to_compact[j], c));
            }
        }
        raw_nnz += fbs.len() + row.lp_terms.len();
        work_rows.push((fbs, row.lp_terms.clone(), row.rhs));
    }

    let mut active_row = vec![true; work_rows.len()];
    let mut lp_pivots: Vec<LpPivot> = Vec::new();

    if d_cap > 0 {
        loop {
            // Count current degree of every active LP vertex.
            let mut deg_map: BTreeMap<u64, (usize, usize, usize)> = BTreeMap::new(); // key -> (deg, best_row, best_wt)
            for (r_idx, (fbs, lps, _)) in work_rows.iter().enumerate() {
                if !active_row[r_idx] {
                    continue;
                }
                let wt = fbs.len() + lps.len();
                for &(k, _) in lps {
                    let e = deg_map.entry(k).or_insert((0, r_idx, wt));
                    e.0 += 1;
                    if wt < e.2 {
                        e.1 = r_idx;
                        e.2 = wt;
                    }
                }
            }
            // Pick lowest-degree LP vertex with `1 <= deg <= d_cap`.
            let mut best: Option<(usize, usize, u64, usize)> = None; // (deg, wt, key, piv_row)
            for (k, (deg, piv_r, wt)) in deg_map {
                if deg >= 1 && deg <= d_cap && best.is_none_or(|b| (deg, wt) < (b.0, b.1)) {
                    best = Some((deg, wt, k, piv_r));
                }
            }
            let Some((_, _, piv_k, piv_row_idx)) = best else {
                break;
            };
            active_row[piv_row_idx] = false;
            let pos = work_rows[piv_row_idx]
                .1
                .iter()
                .position(|&(k, _)| k == piv_k)?;
            let piv_c = work_rows[piv_row_idx].1[pos].1;
            let inv_piv = inv_mod_u128(piv_c, r)?;
            ops.finv += 1;

            let (piv_fb_raw, piv_lp_raw, piv_rhs_raw) = work_rows[piv_row_idx].clone();
            let piv_fb: Vec<(usize, u128)> = piv_fb_raw
                .into_iter()
                .map(|(j, c)| {
                    ops.fmul += 1;
                    (j, mul_mod_u128(c, inv_piv, r))
                })
                .collect();
            let piv_lp: Vec<(u64, u128)> = piv_lp_raw
                .into_iter()
                .filter(|&(k, _)| k != piv_k)
                .map(|(k, w)| {
                    ops.fmul += 1;
                    (k, mul_mod_u128(w, inv_piv, r))
                })
                .collect();
            ops.fmul += 1;
            let piv_rhs = mul_mod_u128(piv_rhs_raw, inv_piv, r);

            for (r_idx, row_ref) in work_rows.iter_mut().enumerate() {
                if !active_row[r_idx] {
                    continue;
                }
                let Some(p_idx) = row_ref.1.iter().position(|&(k, _)| k == piv_k) else {
                    continue;
                };
                let factor = row_ref.1[p_idx].1;
                row_ref.1.remove(p_idx);
                let neg_f = neg_mod_u128(factor, r);
                row_ref.0 = linear_comb_sparse_usize(&row_ref.0, &piv_fb, neg_f, r, ops);
                row_ref.1 = linear_comb_sparse_u64(&row_ref.1, &piv_lp, neg_f, r, ops);
                ops.fmul += 1;
                ops.fadd += 1;
                row_ref.2 = sub_mod_u128(row_ref.2, mul_mod_u128(factor, piv_rhs, r), r);
            }
            lp_pivots.push((piv_k, piv_fb, piv_lp, piv_rhs));
        }
    }

    // Collect remaining uncontracted LP keys and build compact sparse operator.
    let mut rem_lps: Vec<u64> = Vec::new();
    let mut rem_lp_map: BTreeMap<u64, usize> = BTreeMap::new();
    for (r_idx, (_, lps, _)) in work_rows.iter().enumerate() {
        if !active_row[r_idx] {
            continue;
        }
        for &(k, _) in lps {
            if let std::collections::btree_map::Entry::Vacant(e) = rem_lp_map.entry(k) {
                let col = cols_active_fb + rem_lps.len();
                e.insert(col);
                rem_lps.push(k);
            }
        }
    }
    let cols_2core_lp_after = rem_lps.len();
    let total_cols = cols_active_fb + cols_2core_lp_after;

    let mut sparse_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::new();
    let mut operator_nnz = 0usize;
    for (r_idx, (fbs, lps, rhs)) in work_rows.into_iter().enumerate() {
        if !active_row[r_idx] {
            continue;
        }
        let mut entries = fbs;
        for (k, w) in lps {
            entries.push((rem_lp_map[&k], w));
        }
        if !entries.is_empty() {
            operator_nnz += entries.len();
            sparse_rows.push((entries, rhs));
        }
    }
    if sparse_rows.len() < total_cols {
        return None;
    }

    let mut sol_opt = None;
    let mut used_wied = false;
    for _ in 0..2 {
        if let Some(v) = sparse_wiedemann_solve(&sparse_rows, total_cols, r, rng, ops) {
            sol_opt = Some(v.into_iter().map(Some).collect::<Vec<_>>());
            used_wied = true;
            break;
        }
    }
    let sol_vec = sol_opt.or_else(|| sparse_gaussian_extract(&sparse_rows, total_cols, r, ops))?;

    let mut fb_logs = vec![None; num_fb_cols];
    for (j, &is_z) in known_zero_fb.iter().enumerate() {
        if is_z {
            fb_logs[j] = Some(0);
        }
    }
    let mut det_fb = 0usize;
    for (c_idx, &orig_j) in compact_to_fb.iter().enumerate() {
        if let Some(v) = sol_vec[c_idx] {
            fb_logs[orig_j] = Some(v);
            det_fb += 1;
        }
    }
    if det_fb * 2 < cols_active_fb {
        return None;
    }

    let mut lp_logs: HashMap<u64, u128> = HashMap::new();
    for (idx, &k) in rem_lps.iter().enumerate() {
        if let Some(v) = sol_vec[cols_active_fb + idx] {
            lp_logs.insert(k, v);
        }
    }
    // Back-substitute contracted LP pivots.
    for (piv_k, piv_fb, piv_lp, piv_rhs) in lp_pivots.into_iter().rev() {
        let mut val = piv_rhs;
        let mut ok = true;
        for (c_idx, coeff) in piv_fb {
            let Some(x_fb) = sol_vec[c_idx] else {
                ok = false;
                break;
            };
            ops.fmul += 1;
            ops.fadd += 1;
            val = sub_mod_u128(val, mul_mod_u128(coeff, x_fb, r), r);
        }
        if !ok {
            continue;
        }
        for (ok_key, coeff) in piv_lp {
            let Some(&x_lp) = lp_logs.get(&ok_key) else {
                ok = false;
                break;
            };
            ops.fmul += 1;
            ops.fadd += 1;
            val = sub_mod_u128(val, mul_mod_u128(coeff, x_lp, r), r);
        }
        if ok {
            lp_logs.insert(piv_k, val);
        }
    }

    Some(LinAlgSolution {
        fb_logs,
        lp_logs,
        rows_2core: kept_rows.len(),
        cols_active_fb,
        cols_2core_lp_before,
        cols_2core_lp_after,
        raw_2core_nnz: raw_nnz,
        operator_nnz,
        wiedemann_succeeded: used_wied,
    })
}

// ── Order-Free Multi-Prime CRT Sparse Wiedemann (`R2-L4`) ────────────────

pub type IntRelationRow = (Vec<(usize, i64)>, i128, i128);

fn is_prime_61bit(n: u128) -> bool {
    if n < 2 || n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    for &a in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == a {
            return true;
        }
        let mut x = 1u128;
        let mut base = a % n;
        let mut e = d;
        while e > 0 {
            if (e & 1) == 1 {
                x = mul_mod_u128(x, base, n);
            }
            e >>= 1;
            if e > 0 {
                base = mul_mod_u128(base, base, n);
            }
        }
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_u128(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

fn two_61bit_crt_primes() -> (u128, u128) {
    let q0 = (1u128 << 61) - 1; // Mersenne prime M_61
    let mut cand = q0 - 2;
    while !is_prime_61bit(cand) {
        cand -= 2;
    }
    (q0, cand)
}

/// Selects `ncols` linearly independent rows (modulo `M_61 = 2^61 - 1`) from `rows`, returning
/// `(basis_rows, unused_extra_rows)` so `order_free_crt_left_kernel` never receives a singular slice!
pub fn select_independent_int_basis(
    rows: &[IntRelationRow],
    ncols: usize,
) -> Option<(Vec<IntRelationRow>, Vec<IntRelationRow>)> {
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    const Q: u128 = (1u128 << 61) - 1;
    let mut ech: Vec<Option<Vec<(usize, u128)>>> = vec![None; ncols];
    let mut basis = Vec::with_capacity(ncols);
    let mut extras = Vec::new();

    for row in rows {
        if basis.len() == ncols {
            extras.push(row.clone());
            continue;
        }
        let mut cur: Vec<(usize, u128)> = row
            .0
            .iter()
            .filter_map(|&(c, v)| {
                if c >= ncols || v == 0 {
                    None
                } else {
                    let vm = if v >= 0 {
                        (v as u128) % Q
                    } else {
                        Q - (((-v) as u128) % Q)
                    };
                    Some((c, vm))
                }
            })
            .collect();
        let mut pos = 0usize;
        while pos < cur.len() {
            let (col, val) = cur[pos];
            if let Some(ref pv) = ech[col] {
                let neg_v = neg_mod_u128(val, Q);
                let mut ops_dummy = OpCounter::new();
                cur = linear_comb_sparse_usize(&cur, pv, neg_v, Q, &mut ops_dummy);
                pos = 0;
            } else {
                pos += 1;
            }
        }
        if let Some(&(p_col, p_val)) = cur.first() {
            if let Some(inv_p) = inv_mod_u128(p_val, Q) {
                for (_, v) in &mut cur {
                    *v = mul_mod_u128(*v, inv_p, Q);
                }
                ech[p_col] = Some(cur);
                basis.push(row.clone());
            } else {
                extras.push(row.clone());
            }
        } else {
            extras.push(row.clone());
        }
    }
    if basis.len() == ncols {
        Some((basis, extras))
    } else {
        None
    }
}

/// Recovers an exact integer multiple of `ord(D_1)` or exact integer linear relation
/// `U * D_1 + V * D_2 == 0` over `Z` from integer FB relations `(a_i, alpha_i, beta_i)`
/// using 2-prime (`122`-bit) CRT Sparse Wiedemann (`bound ~ 1.63 * 10^{18}`, ZERO `#J` required!).
pub fn order_free_crt_left_kernel(
    int_rows: &[IntRelationRow],
    ncols: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(i128, i128)> {
    if int_rows.len() <= ncols || ncols == 0 {
        return None;
    }
    let basis = &int_rows[..ncols];
    let extra = &int_rows[ncols];

    let (q0, q1) = two_61bit_crt_primes();
    let solve_mod_q = |q: u128, rng_l: &mut Rng64, ops_l: &mut OpCounter| -> Option<Vec<u128>> {
        let mut cols_t: Vec<Vec<(usize, u128)>> = vec![Vec::new(); ncols];
        for (r_idx, (entries, _, _)) in basis.iter().enumerate() {
            for &(col, coeff) in entries {
                if col < ncols && coeff != 0 {
                    let c_mod = if coeff >= 0 {
                        (coeff as u128) % q
                    } else {
                        q - ((-coeff) as u128 % q)
                    };
                    cols_t[col].push((r_idx, c_mod));
                }
            }
        }
        let mut rhs_t = vec![0u128; ncols];
        for &(col, coeff) in &extra.0 {
            if col < ncols && coeff != 0 {
                let neg_c = if coeff >= 0 {
                    q - ((coeff as u128) % q)
                } else {
                    ((-coeff) as u128) % q
                };
                rhs_t[col] = neg_c;
            }
        }
        let rows_t: Vec<(Vec<(usize, u128)>, u128)> = cols_t.into_iter().zip(rhs_t).collect();
        for _ in 0..3 {
            if let Some(sol) = sparse_wiedemann_solve(&rows_t, ncols, q, rng_l, ops_l) {
                return Some(sol);
            }
        }
        None
    };

    let w0 = solve_mod_q(q0, rng, ops)?;
    let w1 = solve_mod_q(q1, rng, ops)?;
    let inv_q0_mod_q1 = inv_mod_u128(q0 % q1, q1)?;
    let m_prod = q0 * q1; // `< 2^122 < i128::MAX`!

    let mut nums = Vec::with_capacity(ncols);
    let mut dens = Vec::with_capacity(ncols);
    let mut lcm_den = 1i128;
    for i in 0..ncols {
        let c0 = w0[i] % q0;
        let c1 = mul_mod_u128(sub_mod_u128(w1[i] % q1, c0 % q1, q1), inv_q0_mod_q1, q1);
        let wi_crt = c0 + c1 * q0;
        let (num, den) = rational_reconstruct_u128(wi_crt, m_prod)?;
        nums.push(num);
        dens.push(den);
        let g = gcd_u128(lcm_den.unsigned_abs(), den.unsigned_abs()) as i128;
        lcm_den = lcm_den.checked_mul(den / g)?;
    }

    let mut u_sum: i128 = lcm_den.checked_mul(extra.1)?;
    let mut v_sum: i128 = lcm_den.checked_mul(extra.2)?;
    for i in 0..ncols {
        let wi_int = (lcm_den / dens[i]).checked_mul(nums[i])?;
        u_sum = u_sum.checked_add(wi_int.checked_mul(basis[i].1)?)?;
        v_sum = v_sum.checked_add(wi_int.checked_mul(basis[i].2)?)?;
    }
    Some((u_sum, v_sum))
}

/// Rational reconstruction: finds `(num, den)` with `den > 0`, `|num|, den < sqrt(m / 2)`,
/// and `num == a * den (mod m)`.
pub fn rational_reconstruct_u128(a: u128, m: u128) -> Option<(i128, i128)> {
    let ar = a % m;
    if ar == 0 {
        return Some((0, 1));
    }
    let bound = ((m as f64) / 2.0).sqrt() as i128;
    let mut r0 = m as i128;
    let mut r1 = ar as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 >= bound {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    if t1 < 0 {
        r1 = -r1;
        t1 = -t1;
    }
    if t1 > 0 && t1 < bound && r1.abs() < bound {
        Some((r1, t1))
    } else {
        None
    }
}

fn linear_comb_sparse_usize(
    a: &[(usize, u128)],
    b: &[(usize, u128)],
    scale_b: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut ia, mut ib) = (0usize, 0usize);
    while ia < a.len() && ib < b.len() {
        let (ja, ca) = a[ia];
        let (jb, cb) = b[ib];
        if ja < jb {
            out.push((ja, ca));
            ia += 1;
        } else if jb < ja {
            ops.fmul += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            if prod != 0 {
                out.push((jb, prod));
            }
            ib += 1;
        } else {
            ops.fmul += 1;
            ops.fadd += 1;
            let sum = add_mod_u128(ca, mul_mod_u128(cb, scale_b, r), r);
            if sum != 0 {
                out.push((ja, sum));
            }
            ia += 1;
            ib += 1;
        }
    }
    while ia < a.len() {
        out.push(a[ia]);
        ia += 1;
    }
    while ib < b.len() {
        ops.fmul += 1;
        let prod = mul_mod_u128(b[ib].1, scale_b, r);
        if prod != 0 {
            out.push((b[ib].0, prod));
        }
        ib += 1;
    }
    out
}

fn linear_comb_sparse_u64(
    a: &[(u64, u128)],
    b: &[(u64, u128)],
    scale_b: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(u64, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut ia, mut ib) = (0usize, 0usize);
    while ia < a.len() && ib < b.len() {
        let (ka, ca) = a[ia];
        let (kb, cb) = b[ib];
        if ka < kb {
            out.push((ka, ca));
            ia += 1;
        } else if kb < ka {
            ops.fmul += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            if prod != 0 {
                out.push((kb, prod));
            }
            ib += 1;
        } else {
            ops.fmul += 1;
            ops.fadd += 1;
            let sum = add_mod_u128(ca, mul_mod_u128(cb, scale_b, r), r);
            if sum != 0 {
                out.push((ka, sum));
            }
            ia += 1;
            ib += 1;
        }
    }
    while ia < a.len() {
        out.push(a[ia]);
        ia += 1;
    }
    while ib < b.len() {
        ops.fmul += 1;
        let prod = mul_mod_u128(b[ib].1, scale_b, r);
        if prod != 0 {
            out.push((b[ib].0, prod));
        }
        ib += 1;
    }
    out
}

pub fn sparse_wiedemann_solve(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    let nrows = rows.len();
    if ncols == 0 || nrows < ncols {
        return None;
    }
    let diag: Vec<u128> = (0..nrows).map(|_| 1 + rng.gen_range_u128(r - 1)).collect();
    let mut b_prime = vec![0u128; ncols];
    for ((entries, rhs), &di) in rows.iter().zip(diag.iter()) {
        if *rhs == 0 {
            continue;
        }
        ops.fmul += 1;
        let d_rhs = mul_mod_u128(*rhs, di, r);
        for &(col, val) in entries {
            ops.fmul += 1;
            ops.fadd += 1;
            b_prime[col] = add_mod_u128(b_prime[col], mul_mod_u128(val, d_rhs, r), r);
        }
    }
    if b_prime.iter().all(|&v| v == 0) {
        return None;
    }
    let mut proj: Vec<(usize, u128)> = Vec::new();
    if ncols <= 24 {
        for i in 0..ncols {
            proj.push((i, 1 + rng.gen_range_u128(r - 1)));
        }
    } else {
        for _ in 0..24 {
            proj.push((rng.gen_range_usize(ncols), 1 + rng.gen_range_u128(r - 1)));
        }
    }
    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut cur_v = b_prime.clone();
    let mut next_v = vec![0u128; ncols];
    let mut row_buf = vec![0u128; nrows];
    for _ in 0..seq_len {
        let mut dot = 0u128;
        for &(idx, u_val) in &proj {
            if cur_v[idx] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = add_mod_u128(dot, mul_mod_u128(u_val, cur_v[idx], r), r);
            }
        }
        seq.push(dot);
        apply_mt_d_m(rows, &diag, &cur_v, &mut row_buf, &mut next_v, r, ops);
        std::mem::swap(&mut cur_v, &mut next_v);
    }
    let lam = berlekamp_massey_mod_r(&seq, r, ops);
    let l_deg = lam.len() - 1;
    if l_deg == 0 || lam[l_deg] == 0 {
        return None;
    }
    let inv_neg_last = inv_mod_u128(neg_mod_u128(lam[l_deg], r), r)?;
    ops.finv += 1;
    let mut acc_x = vec![0u128; ncols];
    cur_v.copy_from_slice(&b_prime);
    for j in 0..l_deg {
        let weight = lam[l_deg - 1 - j];
        if weight != 0 {
            for col in 0..ncols {
                if cur_v[col] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    acc_x[col] = add_mod_u128(acc_x[col], mul_mod_u128(weight, cur_v[col], r), r);
                }
            }
        }
        if j + 1 < l_deg {
            apply_mt_d_m(rows, &diag, &cur_v, &mut row_buf, &mut next_v, r, ops);
            std::mem::swap(&mut cur_v, &mut next_v);
        }
    }
    for val in &mut acc_x {
        if *val != 0 {
            ops.fmul += 1;
            *val = mul_mod_u128(*val, inv_neg_last, r);
        }
    }
    for (entries, rhs) in rows {
        let mut lhs = 0u128;
        for &(col, coeff) in entries {
            if acc_x[col] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                lhs = add_mod_u128(lhs, mul_mod_u128(coeff, acc_x[col], r), r);
            }
        }
        if lhs != *rhs {
            return None;
        }
    }
    Some(acc_x)
}

fn apply_mt_d_m(
    rows: &[(Vec<(usize, u128)>, u128)],
    diag: &[u128],
    v: &[u128],
    row_buf: &mut [u128],
    out: &mut [u128],
    r: u128,
    ops: &mut OpCounter,
) {
    out.fill(0);
    for (r_idx, ((entries, _), &di)) in rows.iter().zip(diag.iter()).enumerate() {
        let mut dot = 0u128;
        for &(col, coeff) in entries {
            let vc = v[col];
            if vc != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = add_mod_u128(dot, mul_mod_u128(coeff, vc, r), r);
            }
        }
        row_buf[r_idx] = if dot != 0 {
            ops.fmul += 1;
            mul_mod_u128(dot, di, r)
        } else {
            0
        };
    }
    for ((entries, _), &yr) in rows.iter().zip(row_buf.iter()) {
        if yr == 0 {
            continue;
        }
        for &(col, coeff) in entries {
            ops.fmul += 1;
            ops.fadd += 1;
            out[col] = add_mod_u128(out[col], mul_mod_u128(coeff, yr, r), r);
        }
    }
}

pub fn berlekamp_massey_mod_r(seq: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let n = seq.len();
    let mut c = vec![0u128; n + 1];
    let mut b = vec![0u128; n + 1];
    c[0] = 1;
    b[0] = 1;
    let (mut l, mut m, mut bb) = (0usize, 1usize, 1u128);
    for idx in 0..n {
        let mut d = seq[idx];
        for i in 1..=l {
            if c[i] != 0 && seq[idx - i] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                d = add_mod_u128(d, mul_mod_u128(c[i], seq[idx - i], r), r);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let inv_bb = inv_mod_u128(bb, r).expect("BM invertible mod prime");
            ops.finv += 1;
            ops.fmul += 1;
            let coef = mul_mod_u128(d, inv_bb, r);
            if 2 * l <= idx {
                let t = c.clone();
                for j in 0..=(n - m) {
                    if b[j] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        c[j + m] = sub_mod_u128(c[j + m], mul_mod_u128(coef, b[j], r), r);
                    }
                }
                l = idx + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                for j in 0..=(n - m) {
                    if b[j] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        c[j + m] = sub_mod_u128(c[j + m], mul_mod_u128(coef, b[j], r), r);
                    }
                }
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

pub fn sparse_gaussian_extract(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Option<Vec<Option<u128>>> {
    let mut work: Vec<(Vec<(usize, u128)>, u128)> = rows.to_vec();
    let mut pivot_of_col: Vec<Option<usize>> = vec![None; ncols];
    for r_idx in 0..work.len() {
        let mut cur_entries = std::mem::take(&mut work[r_idx].0);
        let mut cur_rhs = work[r_idx].1;
        let mut pos = 0usize;
        while pos < cur_entries.len() {
            let (col, coeff) = cur_entries[pos];
            if let Some(piv_r) = pivot_of_col[col] {
                let neg_c = neg_mod_u128(coeff, r);
                cur_entries = linear_comb_sparse_usize(&cur_entries, &work[piv_r].0, neg_c, r, ops);
                ops.fmul += 1;
                ops.fadd += 1;
                cur_rhs = sub_mod_u128(cur_rhs, mul_mod_u128(coeff, work[piv_r].1, r), r);
                pos = 0;
            } else {
                pos += 1;
            }
        }
        if cur_entries.is_empty() {
            if cur_rhs != 0 {
                return None;
            }
            continue;
        }
        let (piv_col, piv_val) = cur_entries[0];
        let inv_p = inv_mod_u128(piv_val, r)?;
        ops.finv += 1;
        for (_, c) in &mut cur_entries {
            ops.fmul += 1;
            *c = mul_mod_u128(*c, inv_p, r);
        }
        cur_entries[0].1 = 1;
        ops.fmul += 1;
        cur_rhs = mul_mod_u128(cur_rhs, inv_p, r);
        for &other_piv_opt in &pivot_of_col {
            if let Some(prev_r) = other_piv_opt {
                if let Some(found_pos) = work[prev_r].0.iter().position(|&(c, _)| c == piv_col) {
                    let factor = work[prev_r].0[found_pos].1;
                    work[prev_r].0 = linear_comb_sparse_usize(
                        &work[prev_r].0,
                        &cur_entries,
                        neg_mod_u128(factor, r),
                        r,
                        ops,
                    );
                    ops.fmul += 1;
                    ops.fadd += 1;
                    work[prev_r].1 =
                        sub_mod_u128(work[prev_r].1, mul_mod_u128(factor, cur_rhs, r), r);
                }
            }
        }
        work[r_idx] = (cur_entries, cur_rhs);
        pivot_of_col[piv_col] = Some(r_idx);
    }
    let mut out = vec![None; ncols];
    for (col, piv_opt) in pivot_of_col.into_iter().enumerate() {
        if let Some(r_idx) = piv_opt {
            if work[r_idx].0.len() == 1 && work[r_idx].0[0].0 == col {
                out[col] = Some(work[r_idx].1);
            }
        }
    }
    Some(out)
}

fn verify_sparse_solution(rows: &[(Vec<(usize, u128)>, u128)], x: &[u128], r: u128) -> bool {
    for (entries, rhs) in rows {
        let mut acc = 0u128;
        for &(col, c) in entries {
            acc = add_mod_u128(acc, mul_mod_u128(c, x[col], r), r);
        }
        if acc != *rhs {
            return false;
        }
    }
    true
}

fn scale_lp_relation(rel: &LpRelation, s: u128, r: u128, ops: &mut OpCounter) -> LpRelation {
    let fb_terms = rel
        .fb_terms
        .iter()
        .map(|&(j, c)| {
            ops.fmul += 1;
            (j, mul_mod_u128(c, s, r))
        })
        .collect();
    let lp_terms = rel
        .lp_terms
        .iter()
        .map(|&(k, w)| {
            ops.fmul += 1;
            (k, mul_mod_u128(w, s, r))
        })
        .collect();
    ops.fmul += 1;
    LpRelation {
        fb_terms,
        lp_terms,
        rhs: mul_mod_u128(rel.rhs, s, r),
    }
}

fn combine_lp_relations(
    a: &LpRelation,
    b: &LpRelation,
    scale_b: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Option<LpRelation> {
    let fb_terms = linear_comb_sparse_usize(&a.fb_terms, &b.fb_terms, scale_b, r, ops);
    let lp_terms = linear_comb_sparse_u64(&a.lp_terms, &b.lp_terms, scale_b, r, ops);
    ops.fmul += 1;
    ops.fadd += 1;
    let rhs = add_mod_u128(a.rhs, mul_mod_u128(b.rhs, scale_b, r), r);
    if fb_terms.is_empty() && lp_terms.is_empty() {
        return None;
    }
    Some(LpRelation {
        fb_terms,
        lp_terms,
        rhs,
    })
}

/// R3-L4: Pure-Rust Block Wiedemann (`b = 4` Multi-Sequence Krylov + Block-Hankel Matrix Minimal Polynomial)
/// over `F_r^{4x4}[x]`. Cuts sequential `SpMV` passes by `~4x` vs scalar Wiedemann!
/// Returns `(solution_vec, sequential_spmv_passes)`.
pub fn block_wiedemann_b4_solve(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, usize)> {
    const B: usize = 4;
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    let m = rows.len();
    let d_deg = ncols.div_ceil(B);
    let seq_len = 2 * d_deg + 2;

    for _attempt in 0..4 {
        let diag: Vec<u128> = (0..m).map(|_| 1 + rng.gen_range_u128(r - 1)).collect();
        let mut b_vec = vec![0u128; ncols];
        for ((entries, rhs), &di) in rows.iter().zip(diag.iter()) {
            if *rhs == 0 {
                continue;
            }
            ops.fmul += 1;
            let dr = mul_mod_u128(di, *rhs, r);
            for &(col, coeff) in entries {
                ops.fmul += 1;
                ops.fadd += 1;
                b_vec[col] = add_mod_u128(b_vec[col], mul_mod_u128(coeff, dr, r), r);
            }
        }
        if b_vec.iter().all(|&v| v == 0) {
            let zero = vec![0u128; ncols];
            if verify_sparse_solution(rows, &zero, r) {
                return Some((zero, 0));
            }
            continue;
        }

        // `U` (`B x ncols`) and `V` (`B x ncols`, with `V[0] = b_vec`).
        let mut u_proj = vec![vec![0u128; ncols]; B];
        let mut v_init = vec![vec![0u128; ncols]; B];
        v_init[0] = b_vec.clone();
        for bi in 0..B {
            for j in 0..ncols {
                u_proj[bi][j] = rng.gen_range_u128(r);
                if bi > 0 {
                    v_init[bi][j] = rng.gen_range_u128(r);
                }
            }
        }

        // Generate `seq_len` block Krylov matrices `S_k = U * M^k * V in F_r^{4x4}`!
        // Each step is ONE block-4 SpMV pass (4 parallelizable lanes).
        let mut cur_y = v_init.clone();
        let mut next_y = vec![vec![0u128; ncols]; B];
        let mut row_buf = vec![0u128; m];
        let mut seq_s = vec![[[0u128; B]; B]; seq_len];
        let mut spmv_passes = 0usize;

        for s_k in seq_s.iter_mut().take(seq_len) {
            for ui in 0..B {
                for vi in 0..B {
                    let mut dot = 0u128;
                    for j in 0..ncols {
                        if u_proj[ui][j] != 0 && cur_y[vi][j] != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            dot =
                                add_mod_u128(dot, mul_mod_u128(u_proj[ui][j], cur_y[vi][j], r), r);
                        }
                    }
                    s_k[ui][vi] = dot;
                }
            }
            for bi in 0..B {
                apply_mt_d_m(
                    rows,
                    &diag,
                    &cur_y[bi],
                    &mut row_buf,
                    &mut next_y[bi],
                    r,
                    ops,
                );
            }
            std::mem::swap(&mut cur_y, &mut next_y);
            spmv_passes += 1;
        }

        // Solve the `ncols x ncols` block-Hankel system for `c_1, ..., c_{d_deg}` (truncated to `ncols`
        // unknowns so the system is square and full-rank `ncols`!):
        // `sum_{j=1}^{d_deg} S_{t + j} c_j == -S_t[:, 0]` for `t = 0..d_deg`, keeping the first `ncols` equations.
        let h_dim = ncols;
        let mut h_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::with_capacity(h_dim);
        'build_h: for t in 0..=d_deg {
            for ui in 0..B {
                if h_rows.len() == h_dim {
                    break 'build_h;
                }
                let mut entries = Vec::with_capacity(h_dim);
                for col_idx in 0..h_dim {
                    let j = 1 + (col_idx / B);
                    let vi = col_idx % B;
                    let val = seq_s[t + j][ui][vi];
                    if val != 0 {
                        entries.push((col_idx, val));
                    }
                }
                let rhs_val = neg_mod_u128(seq_s[t][ui][0], r);
                h_rows.push((entries, rhs_val));
            }
        }
        let Some(c_sol_opt) = sparse_gaussian_extract(&h_rows, h_dim, r, ops) else {
            continue;
        };
        let mut c_vecs = vec![[0u128; B]; d_deg + 1];
        c_vecs[0] = [1, 0, 0, 0];
        let mut all_c = true;
        for (col_idx, opt_val) in c_sol_opt.iter().enumerate().take(h_dim) {
            if let Some(val) = *opt_val {
                let j = 1 + (col_idx / B);
                let vi = col_idx % B;
                c_vecs[j][vi] = val;
            } else {
                all_c = false;
                break;
            }
        }
        if !all_c {
            continue;
        }

        // Reconstruct `x = -sum_{j=1}^{d_deg} M^{j-1} (V * c_j)` via Horner's rule in `d_deg - 1` SpMV passes!
        let mut acc = vec![0u128; ncols];
        let mut tmp = vec![0u128; ncols];
        for j in (1..=d_deg).rev() {
            if j < d_deg {
                apply_mt_d_m(rows, &diag, &acc, &mut row_buf, &mut tmp, r, ops);
                std::mem::swap(&mut acc, &mut tmp);
                spmv_passes += 1;
            }
            for vi in 0..B {
                let cj = c_vecs[j][vi];
                if cj == 0 {
                    continue;
                }
                for col in 0..ncols {
                    if v_init[vi][col] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        acc[col] = add_mod_u128(acc[col], mul_mod_u128(cj, v_init[vi][col], r), r);
                    }
                }
            }
        }
        for v in &mut acc {
            *v = neg_mod_u128(*v, r);
        }
        if verify_sparse_solution(rows, &acc, r) {
            return Some((acc, spmv_passes));
        }
    }
    None
}

/// R3-L4: Bounded-degree `D_cap` 2-core contraction followed by Block Wiedemann (`b = 4`).
pub fn solve_bounded_dcap_block_wiedemann_b4(
    relations: &[LpRelation],
    num_fb: usize,
    known_zero: &[bool],
    d_cap: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(LinAlgSolution, usize)> {
    let (mut kept, lps_before) = prune_2core(relations);
    if kept.is_empty() {
        return None;
    }
    let raw_2core_nnz: usize = kept
        .iter()
        .map(|row| row.fb_terms.len() + row.lp_terms.len())
        .sum();
    let cols_2core_lp_before = lps_before.len();

    let mut elim_stack: Vec<(u64, LpRelation)> = Vec::new();
    if d_cap >= 2 {
        loop {
            let mut deg_map: BTreeMap<u64, (usize, usize, usize)> = BTreeMap::new();
            for (ri, row) in kept.iter().enumerate() {
                let wt = row.fb_terms.len() + row.lp_terms.len();
                for &(k, _) in &row.lp_terms {
                    let e = deg_map.entry(k).or_insert((0, ri, wt));
                    e.0 += 1;
                    if wt < e.2 {
                        e.1 = ri;
                        e.2 = wt;
                    }
                }
            }
            let mut chosen: Option<(u64, usize, usize)> = None;
            for (&k, &(deg, piv_r, piv_wt)) in &deg_map {
                if deg >= 2 && deg <= d_cap {
                    let better = match chosen {
                        None => true,
                        Some((_, best_deg, _)) => deg < best_deg,
                    };
                    if better {
                        chosen = Some((k, deg, piv_r));
                        if deg == 2 && piv_wt <= 16 {
                            break;
                        }
                    }
                }
            }
            let Some((lp_k, _, piv_r)) = chosen else {
                break;
            };
            let piv_row = kept.swap_remove(piv_r);
            let piv_coeff = piv_row
                .lp_terms
                .iter()
                .find(|&&(k, _)| k == lp_k)
                .map(|&(_, w)| w)?;
            let inv_piv = inv_mod_u128(piv_coeff, r)?;
            ops.finv += 1;
            let norm_piv = scale_lp_relation(&piv_row, inv_piv, r, ops);

            let mut new_kept = Vec::with_capacity(kept.len());
            for row in kept {
                if let Some(&(_, w)) = row.lp_terms.iter().find(|&&(k, _)| k == lp_k) {
                    let neg_w = neg_mod_u128(w, r);
                    if let Some(combined) = combine_lp_relations(&row, &norm_piv, neg_w, r, ops) {
                        new_kept.push(combined);
                    }
                } else {
                    new_kept.push(row);
                }
            }
            kept = new_kept;
            elim_stack.push((lp_k, norm_piv));
        }
    }

    let mut fb_to_col = vec![usize::MAX; num_fb];
    let mut active_fb = Vec::new();
    for row in &kept {
        for &(j, _) in &row.fb_terms {
            if !known_zero[j] && fb_to_col[j] == usize::MAX {
                fb_to_col[j] = active_fb.len();
                active_fb.push(j);
            }
        }
    }
    let mut rem_lp_map: BTreeMap<u64, usize> = BTreeMap::new();
    let mut rem_lps = Vec::new();
    for row in &kept {
        for &(k, _) in &row.lp_terms {
            if let std::collections::btree_map::Entry::Vacant(e) = rem_lp_map.entry(k) {
                e.insert(active_fb.len() + rem_lps.len());
                rem_lps.push(k);
            }
        }
    }
    let ncols = active_fb.len() + rem_lps.len();
    if ncols == 0 || kept.len() < ncols {
        return None;
    }

    let mut dense_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::with_capacity(kept.len());
    let mut operator_nnz = 0usize;
    for row in &kept {
        let mut entries = Vec::with_capacity(row.fb_terms.len() + row.lp_terms.len());
        for &(j, c) in &row.fb_terms {
            if !known_zero[j] && fb_to_col[j] != usize::MAX {
                entries.push((fb_to_col[j], c));
            }
        }
        for &(k, w) in &row.lp_terms {
            if let Some(&col) = rem_lp_map.get(&k) {
                entries.push((col, w));
            }
        }
        entries.sort_unstable_by_key(|&(col, _)| col);
        operator_nnz += entries.len();
        if !entries.is_empty() {
            dense_rows.push((entries, row.rhs));
        }
    }

    let (sol_vec, spmv_passes) = block_wiedemann_b4_solve(&dense_rows, ncols, r, rng, ops)?;

    let mut fb_logs = vec![None; num_fb];
    for (j, &kz) in known_zero.iter().enumerate() {
        if kz {
            fb_logs[j] = Some(0);
        }
    }
    for (col, &j) in active_fb.iter().enumerate() {
        fb_logs[j] = Some(sol_vec[col]);
    }
    let mut lp_logs: HashMap<u64, u128> = HashMap::new();
    for (i, &k) in rem_lps.iter().enumerate() {
        lp_logs.insert(k, sol_vec[active_fb.len() + i]);
    }
    for (lp_k, piv_row) in elim_stack.into_iter().rev() {
        let mut val = piv_row.rhs;
        let mut ok = true;
        for &(j, c) in &piv_row.fb_terms {
            if let Some(lv) = fb_logs[j] {
                ops.fmul += 1;
                ops.fadd += 1;
                val = sub_mod_u128(val, mul_mod_u128(c, lv, r), r);
            } else {
                ok = false;
                break;
            }
        }
        for &(k, w) in &piv_row.lp_terms {
            if k == lp_k {
                continue;
            }
            if let Some(&lv) = lp_logs.get(&k) {
                ops.fmul += 1;
                ops.fadd += 1;
                val = sub_mod_u128(val, mul_mod_u128(w, lv, r), r);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            lp_logs.insert(lp_k, val);
        }
    }

    Some((
        LinAlgSolution {
            fb_logs,
            lp_logs,
            rows_2core: kept.len(),
            cols_active_fb: active_fb.len(),
            cols_2core_lp_before,
            cols_2core_lp_after: rem_lps.len(),
            raw_2core_nnz,
            operator_nnz,
            wiedemann_succeeded: true,
        },
        spmv_passes,
    ))
}

/// R4-L3 & R4-L4: Exact Markowitz SGE (`weight <= 3`, `max_fill <= 4`) + CSR Delayed-Reduction
/// Adaptive `b = 8` / `b = 4` Block Wiedemann statistics.
#[derive(Clone, Debug)]
pub struct MarkowitzSgeStats {
    pub cols_before: usize,
    pub cols_core: usize,
    pub cols_eliminated: usize,
    pub block_size_used: usize,
    pub spmv_passes: usize,
}

/// Split-incidence CSR row separating unit `+-1` relation incidences (pure `fadd`, `0 fmul`)
/// from general `|coeff| >= 2` fill-in terms, paired with row-wise delayed `% r` reduction.
struct DelayedCsrRow {
    pos_cols: Vec<usize>,
    neg_cols: Vec<usize>,
    gen_terms: Vec<(usize, u128)>,
}

impl DelayedCsrRow {
    fn from_sparse(entries: &[(usize, u128)], r: u128) -> Self {
        let mut pos_cols = Vec::new();
        let mut neg_cols = Vec::new();
        let mut gen_terms = Vec::new();
        for &(col, coeff) in entries {
            if coeff == 1 {
                pos_cols.push(col);
            } else if r > 2 && coeff == r - 1 {
                neg_cols.push(col);
            } else if coeff != 0 {
                gen_terms.push((col, coeff));
            }
        }
        Self {
            pos_cols,
            neg_cols,
            gen_terms,
        }
    }
}

/// CSR row-wise delayed modular reduction for `M * v = A^T D A v`:
/// executes unit `+-1` incidences via multiplier-free `u128` addition/subtraction (`0 fmul`),
/// accumulates general `|coeff| >= 2` products in `u128`, and reduces modulo `r` ONCE per row
/// whenever `r < (1u128 << 56)`.
fn apply_mt_d_m_delayed(
    csr_rows: &[DelayedCsrRow],
    diag: &[u128],
    v: &[u128],
    row_buf: &mut [u128],
    out: &mut [u128],
    r: u128,
    ops: &mut OpCounter,
) {
    let use_delayed = r < (1u128 << 56);
    out.fill(0);
    for (r_idx, (row, &di)) in csr_rows.iter().zip(diag.iter()).enumerate() {
        let mut dot = 0u128;
        if use_delayed {
            for &col in &row.pos_cols {
                let vc = v[col];
                if vc != 0 {
                    ops.fadd += 1;
                    dot += vc;
                }
            }
            for &col in &row.neg_cols {
                let vc = v[col];
                if vc != 0 {
                    ops.fadd += 1;
                    dot += r - vc;
                }
            }
            for &(col, coeff) in &row.gen_terms {
                let vc = v[col];
                if vc != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dot += coeff * vc;
                }
            }
            dot %= r;
        } else {
            for &col in &row.pos_cols {
                let vc = v[col];
                if vc != 0 {
                    ops.fadd += 1;
                    dot = add_mod_u128(dot, vc, r);
                }
            }
            for &col in &row.neg_cols {
                let vc = v[col];
                if vc != 0 {
                    ops.fadd += 1;
                    dot = sub_mod_u128(dot, vc, r);
                }
            }
            for &(col, coeff) in &row.gen_terms {
                let vc = v[col];
                if vc != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dot = add_mod_u128(dot, mul_mod_u128(coeff, vc, r), r);
                }
            }
        }
        row_buf[r_idx] = if dot != 0 {
            ops.fmul += 1;
            mul_mod_u128(dot, di, r)
        } else {
            0
        };
    }
    for (row, &yr) in csr_rows.iter().zip(row_buf.iter()) {
        if yr == 0 {
            continue;
        }
        for &col in &row.pos_cols {
            ops.fadd += 1;
            out[col] = add_mod_u128(out[col], yr, r);
        }
        for &col in &row.neg_cols {
            ops.fadd += 1;
            out[col] = sub_mod_u128(out[col], yr, r);
        }
        for &(col, coeff) in &row.gen_terms {
            ops.fmul += 1;
            ops.fadd += 1;
            out[col] = add_mod_u128(out[col], mul_mod_u128(coeff, yr, r), r);
        }
    }
}

/// R4-L4: Beckermann–Labahn Matrix Berlekamp–Massey (`FPHPS`) over `F_r^{b x b}[x]`.
/// Given `seq_s[0..seq_len]` (`b x b` matrices), finds a right-approximant polynomial vector
/// `c(z) = sum_{j=0}^{d} c_j z^j in F_r^b[z]` (`1 <= d <= d_deg + 1`) with `c_0 == [1, 0, ..., 0]^T`
/// and `sum_{j=0}^{d} S_{t + j} c_j == 0` for `t = 0..d_deg` in `O(b^2 * d_deg^2)` time!
pub fn beckermann_labahn_matrix_bm(
    seq_s: &[Vec<Vec<u128>>],
    b: usize,
    d_deg: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Option<Vec<Vec<u128>>> {
    if b == 0 || d_deg == 0 || seq_s.len() < 2 * d_deg + 1 {
        return None;
    }
    let n_cols = 2 * b;
    let order = (2 * d_deg + 2).min(seq_s.len());
    let max_d = order + 3;
    // Each column `col in 0..2b` stores `2*b` lanes `[C(z); Q(z)]`.
    // Separate Hermite-Pade shifted degree `tau[col]` from populated array bound `c_deg[col]`.
    let mut m_poly = vec![vec![vec![0u128; n_cols]; max_d]; n_cols];
    let mut tau = vec![0usize; n_cols];
    let mut c_deg = vec![0usize; n_cols];
    for (i, col_poly) in m_poly.iter_mut().enumerate().take(n_cols) {
        col_poly[0][i] = 1;
        if i >= b {
            tau[i] = 1; // Hermite-Pade shift `(0..0, 1..1)` so `deg(Q_col) <= tau[col] - 1 < tau[col]`!
        }
    }

    for sigma in 0..order {
        let mut delta = vec![vec![0u128; b]; n_cols];
        for col in 0..n_cols {
            let lim = sigma.min(c_deg[col]);
            for j in 0..=lim {
                let s_mat = &seq_s[sigma - j];
                let cv = &m_poly[col][j];
                for ui in 0..b {
                    let mut acc = delta[col][ui];
                    for vi in 0..b {
                        if cv[vi] != 0 && s_mat[ui][vi] != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            acc = add_mod_u128(acc, mul_mod_u128(s_mat[ui][vi], cv[vi], r), r);
                        }
                    }
                    delta[col][ui] = acc;
                }
            }
            if sigma <= c_deg[col] {
                for ui in 0..b {
                    let qv = m_poly[col][sigma][b + ui];
                    if qv != 0 {
                        ops.fadd += 1;
                        delta[col][ui] = sub_mod_u128(delta[col][ui], qv, r);
                    }
                }
            }
        }

        for ui in 0..b {
            // Find minimum-`tau` column `piv` with `delta[piv][ui] != 0`.
            let mut piv_opt: Option<usize> = None;
            for col in 0..n_cols {
                if delta[col][ui] != 0 {
                    let better = match piv_opt {
                        None => true,
                        Some(p_col) => tau[col] < tau[p_col],
                    };
                    if better {
                        piv_opt = Some(col);
                    }
                }
            }
            let Some(piv) = piv_opt else {
                continue;
            };
            let inv_piv = inv_mod_u128(delta[piv][ui], r)?;
            ops.finv += 1;
            let p_deg = c_deg[piv];
            for col in 0..n_cols {
                if col == piv || delta[col][ui] == 0 {
                    continue;
                }
                ops.fmul += 1;
                let fac = mul_mod_u128(delta[col][ui], inv_piv, r);
                let neg_fac = neg_mod_u128(fac, r);
                for u2 in ui..b {
                    if delta[piv][u2] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        delta[col][u2] = add_mod_u128(
                            delta[col][u2],
                            mul_mod_u128(neg_fac, delta[piv][u2], r),
                            r,
                        );
                    }
                }
                if p_deg > c_deg[col] {
                    c_deg[col] = p_deg;
                }
                for j in 0..=p_deg {
                    for lane in 0..n_cols {
                        let pv = m_poly[piv][j][lane];
                        if pv != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            m_poly[col][j][lane] =
                                add_mod_u128(m_poly[col][j][lane], mul_mod_u128(neg_fac, pv, r), r);
                        }
                    }
                }
            }
            // Shift pivot column by `z`: `m_poly[piv] <- z * m_poly[piv]`, `tau[piv] += 1`.
            for j in (0..=p_deg).rev() {
                for lane in 0..n_cols {
                    m_poly[piv][j + 1][lane] = m_poly[piv][j][lane];
                }
            }
            m_poly[piv][0].fill(0);
            // After multiplying `M_piv(z)` by `z`, its `z^sigma` discrepancy is identically 0!
            delta[piv].fill(0);
            c_deg[piv] = p_deg + 1;
            tau[piv] += 1;
        }
    }

    // Reconstruct `C^*(z) = sum_{col in good} alpha_col * z^{d_target - tau[col]} * C_col(z)`
    // such that `[C^*(z)]_{z^{d_target}} == e_0 = [1, 0, ..., 0]^T`, then reverse!
    for d_target in [d_deg, d_deg + 1] {
        if order <= d_target {
            continue;
        }
        let good_cols: Vec<usize> = (0..n_cols).filter(|&c| tau[c] <= d_target).collect();
        if good_cols.is_empty() {
            continue;
        }
        let ng = good_cols.len();
        // Solve `b x ng` linear system `W * alpha == e_0` over `F_r` via Gauss-Jordan RREF.
        let mut aug = vec![vec![0u128; ng + 1]; b];
        for (k, &col) in good_cols.iter().enumerate() {
            let t_col = tau[col];
            for (vi, aug_row) in aug.iter_mut().enumerate().take(b) {
                aug_row[k] = m_poly[col][t_col][vi];
            }
        }
        aug[0][ng] = 1; // `e_0 = [1, 0, ..., 0]^T`

        let mut piv_cols = Vec::with_capacity(b);
        let mut r_idx = 0usize;
        let mut inconsistent = false;
        for c_idx in 0..=ng {
            if r_idx >= b {
                break;
            }
            let Some(sel) = (r_idx..b).find(|&ri| aug[ri][c_idx] != 0) else {
                continue;
            };
            if c_idx == ng {
                inconsistent = true;
                break;
            }
            aug.swap(r_idx, sel);
            let inv_p = inv_mod_u128(aug[r_idx][c_idx], r)?;
            ops.finv += 1;
            for cell in aug[r_idx].iter_mut().skip(c_idx) {
                if *cell != 0 {
                    ops.fmul += 1;
                    *cell = mul_mod_u128(*cell, inv_p, r);
                }
            }
            for ri in 0..b {
                if ri == r_idx || aug[ri][c_idx] == 0 {
                    continue;
                }
                let fac = aug[ri][c_idx];
                for col2 in c_idx..=ng {
                    let pv = aug[r_idx][col2];
                    if pv != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        aug[ri][col2] = sub_mod_u128(aug[ri][col2], mul_mod_u128(fac, pv, r), r);
                    }
                }
            }
            piv_cols.push((r_idx, c_idx));
            r_idx += 1;
        }
        if inconsistent || aug.iter().skip(r_idx).any(|row| row[ng] != 0) {
            continue;
        }

        let mut alpha = vec![0u128; ng];
        for &(ri, ci) in &piv_cols {
            alpha[ci] = aug[ri][ng];
        }
        let mut c_star = vec![vec![0u128; b]; d_target + 1];
        for (k, &col) in good_cols.iter().enumerate() {
            let ak = alpha[k];
            if ak == 0 {
                continue;
            }
            let shift = d_target - tau[col];
            let max_j = c_deg[col].min(tau[col]);
            for j in 0..=max_j {
                for vi in 0..b {
                    let mv = m_poly[col][j][vi];
                    if mv != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        c_star[j + shift][vi] =
                            add_mod_u128(c_star[j + shift][vi], mul_mod_u128(ak, mv, r), r);
                    }
                }
            }
        }

        let mut c_vecs: Vec<Vec<u128>> = (0..=d_target)
            .map(|j| c_star[d_target - j].clone())
            .collect();
        while c_vecs.len() > 1 && c_vecs.last().unwrap().iter().all(|&v| v == 0) {
            c_vecs.pop();
        }
        if c_vecs.len() <= 1 || c_vecs[0][0] != 1 || c_vecs[0][1..b].iter().any(|&v| v != 0) {
            continue;
        }

        let eff_d = c_vecs.len() - 1;
        let max_t = order.saturating_sub(d_target);
        let mut valid = max_t > 0;
        #[allow(clippy::needless_range_loop)]
        'chk: for t in 0..max_t.min(seq_s.len().saturating_sub(eff_d)) {
            for ui in 0..b {
                let mut acc = 0u128;
                for (j, cv) in c_vecs.iter().enumerate() {
                    for (vi, &cval) in cv.iter().enumerate() {
                        if cval != 0 && seq_s[t + j][ui][vi] != 0 {
                            acc = add_mod_u128(acc, mul_mod_u128(seq_s[t + j][ui][vi], cval, r), r);
                        }
                    }
                }
                if acc != 0 {
                    valid = false;
                    break 'chk;
                }
            }
        }
        if valid {
            return Some(c_vecs);
        }
    }
    None
}

/// R5-L4: Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Adaptive Block Wiedemann
/// (`b = 16` if `ncols >= 128`, `b = 8` if `ncols >= 64`, else `b = 4`) with pure
/// Beckermann–Labahn Matrix Berlekamp–Massey (`0` dense Gaussian fallback).
pub fn block_wiedemann_delayed_solve(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, usize, usize)> {
    let b: usize = if ncols >= 128 {
        16
    } else if ncols >= 64 {
        8
    } else {
        4
    };
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    let m = rows.len();
    let d_deg = ncols.div_ceil(b);
    let seq_len = 2 * d_deg + 2;
    let csr_rows: Vec<DelayedCsrRow> = rows
        .iter()
        .map(|(entries, _)| DelayedCsrRow::from_sparse(entries, r))
        .collect();

    for _attempt in 0..6 {
        let diag: Vec<u128> = (0..m).map(|_| 1 + rng.gen_range_u128(r - 1)).collect();
        let mut b_vec = vec![0u128; ncols];
        for ((_, rhs), (csr, &di)) in rows.iter().zip(csr_rows.iter().zip(diag.iter())) {
            if *rhs == 0 {
                continue;
            }
            ops.fmul += 1;
            let dr = mul_mod_u128(di, *rhs, r);
            for &col in &csr.pos_cols {
                ops.fadd += 1;
                b_vec[col] = add_mod_u128(b_vec[col], dr, r);
            }
            for &col in &csr.neg_cols {
                ops.fadd += 1;
                b_vec[col] = sub_mod_u128(b_vec[col], dr, r);
            }
            for &(col, coeff) in &csr.gen_terms {
                ops.fmul += 1;
                ops.fadd += 1;
                b_vec[col] = add_mod_u128(b_vec[col], mul_mod_u128(coeff, dr, r), r);
            }
        }
        if b_vec.iter().all(|&v| v == 0) {
            continue;
        }

        // Sparse weight-4 `{0, +1}` Coppersmith left/right projections (`0 fmul` per projection!):
        let w_proj = ncols.min(4);
        let mut u_coords: Vec<Vec<usize>> = Vec::with_capacity(b);
        for _ in 0..b {
            let mut cs = Vec::with_capacity(w_proj);
            while cs.len() < w_proj {
                let c = rng.gen_range_usize(ncols);
                if !cs.contains(&c) {
                    cs.push(c);
                }
            }
            u_coords.push(cs);
        }
        let mut v_init = vec![vec![0u128; ncols]; b];
        v_init[0] = b_vec.clone();
        let mut v_coords: Vec<Vec<usize>> = vec![Vec::new(); b];
        for bi in 1..b {
            let mut cs = Vec::with_capacity(w_proj);
            while cs.len() < w_proj {
                let c = rng.gen_range_usize(ncols);
                if !cs.contains(&c) {
                    cs.push(c);
                    v_init[bi][c] = 1;
                }
            }
            v_coords[bi] = cs;
        }

        let mut cur_y = v_init.clone();
        let mut next_y = vec![vec![0u128; ncols]; b];
        let mut row_buf = vec![0u128; m];
        let mut seq_s = vec![vec![vec![0u128; b]; b]; seq_len];
        let mut spmv_passes = 0usize;

        for s_k in seq_s.iter_mut().take(seq_len) {
            for (ui, u_cs) in u_coords.iter().enumerate() {
                for (vi, y_col) in cur_y.iter().enumerate() {
                    let mut dot = 0u128;
                    for &c in u_cs {
                        if y_col[c] != 0 {
                            ops.fadd += 1;
                            dot = add_mod_u128(dot, y_col[c], r);
                        }
                    }
                    s_k[ui][vi] = dot;
                }
            }
            for bi in 0..b {
                apply_mt_d_m_delayed(
                    &csr_rows,
                    &diag,
                    &cur_y[bi],
                    &mut row_buf,
                    &mut next_y[bi],
                    r,
                    ops,
                );
            }
            std::mem::swap(&mut cur_y, &mut next_y);
            spmv_passes += 1;
        }

        // Solve matrix Krylov recurrence strictly via Beckermann–Labahn Matrix BM (`O(b^2 * d_deg^2)`)
        // over `F_r^{b x b}[x]` (zero fallback to `sparse_gaussian_extract`!).
        let Some(c_vecs) = beckermann_labahn_matrix_bm(&seq_s, b, d_deg, r, ops) else {
            continue;
        };
        let eff_d = c_vecs.len() - 1;

        let mut acc = vec![0u128; ncols];
        let mut tmp = vec![0u128; ncols];
        for j in (1..=eff_d).rev() {
            if j < eff_d {
                apply_mt_d_m_delayed(&csr_rows, &diag, &acc, &mut row_buf, &mut tmp, r, ops);
                std::mem::swap(&mut acc, &mut tmp);
                spmv_passes += 1;
            }
            let c0 = c_vecs[j][0];
            if c0 != 0 {
                for col in 0..ncols {
                    if b_vec[col] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        acc[col] = add_mod_u128(acc[col], mul_mod_u128(c0, b_vec[col], r), r);
                    }
                }
            }
            for vi in 1..b {
                let cj = c_vecs[j][vi];
                if cj != 0 {
                    for &c in &v_coords[vi] {
                        ops.fadd += 1;
                        acc[c] = add_mod_u128(acc[c], cj, r);
                    }
                }
            }
        }
        for v in &mut acc {
            *v = neg_mod_u128(*v, r);
        }
        if verify_sparse_solution(rows, &acc, r) {
            return Some((acc, spmv_passes, b));
        }
    }
    None
}

/// R4-L3 + R4-L4: Exact Markowitz SGE (`weight <= 3`, `max_fill <= 4`) compressing `N -> N_core`
/// followed by Delayed-Reduction Adaptive `b = 8` / `b = 4` Block Wiedemann + reverse backsubstitution.
pub fn solve_markowitz_sge_delayed_bw(
    relations: &[LpRelation],
    num_fb: usize,
    known_zero: &[bool],
    d_cap: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(LinAlgSolution, MarkowitzSgeStats)> {
    let (mut kept, lps_before) = prune_2core(relations);
    if kept.is_empty() {
        return None;
    }
    let raw_2core_nnz: usize = kept
        .iter()
        .map(|row| row.fb_terms.len() + row.lp_terms.len())
        .sum();
    let cols_2core_lp_before = lps_before.len();

    // Phase 1: Bounded-degree `D_cap` LP contraction + Markowitz `weight <= 3, max_fill <= 4` SGE!
    let mut elim_stack: Vec<(u64, LpRelation)> = Vec::new();
    let max_deg = d_cap.max(4);
    loop {
        let mut deg_map: BTreeMap<u64, (usize, usize, usize)> = BTreeMap::new();
        for (ri, row) in kept.iter().enumerate() {
            let wt = row.fb_terms.len() + row.lp_terms.len();
            for &(k, _) in &row.lp_terms {
                let e = deg_map.entry(k).or_insert((0, ri, wt));
                e.0 += 1;
                if wt < e.2 {
                    e.1 = ri;
                    e.2 = wt;
                }
            }
        }
        let mut chosen: Option<(u64, usize, usize)> = None;
        for (&k, &(deg, piv_r, piv_wt)) in &deg_map {
            // Markowitz cost `(deg - 1) * (piv_wt - 1)` bounded by `max_fill <= 4` or `deg <= d_cap`
            if deg >= 2 && (deg <= max_deg || (piv_wt <= 3 && (deg - 1) * (piv_wt - 1) <= 4)) {
                let better = match chosen {
                    None => true,
                    Some((_, best_deg, _)) => deg < best_deg,
                };
                if better {
                    chosen = Some((k, deg, piv_r));
                    if deg == 2 && piv_wt <= 16 {
                        break;
                    }
                }
            }
        }
        let Some((lp_k, _, piv_r)) = chosen else {
            break;
        };
        let piv_row = kept.swap_remove(piv_r);
        let piv_coeff = piv_row
            .lp_terms
            .iter()
            .find(|&&(k, _)| k == lp_k)
            .map(|&(_, w)| w)?;
        let inv_piv = inv_mod_u128(piv_coeff, r)?;
        ops.finv += 1;
        let norm_piv = scale_lp_relation(&piv_row, inv_piv, r, ops);

        let mut new_kept = Vec::with_capacity(kept.len());
        for row in kept {
            if let Some(&(_, w)) = row.lp_terms.iter().find(|&&(k, _)| k == lp_k) {
                let neg_w = neg_mod_u128(w, r);
                if let Some(combined) = combine_lp_relations(&row, &norm_piv, neg_w, r, ops) {
                    new_kept.push(combined);
                }
            } else {
                new_kept.push(row);
            }
        }
        kept = new_kept;
        elim_stack.push((lp_k, norm_piv));
    }

    let mut fb_to_col = vec![usize::MAX; num_fb];
    let mut active_fb = Vec::new();
    for row in &kept {
        for &(j, _) in &row.fb_terms {
            if !known_zero[j] && fb_to_col[j] == usize::MAX {
                fb_to_col[j] = active_fb.len();
                active_fb.push(j);
            }
        }
    }
    let mut rem_lp_map: BTreeMap<u64, usize> = BTreeMap::new();
    let mut rem_lps = Vec::new();
    for row in &kept {
        for &(k, _) in &row.lp_terms {
            if let std::collections::btree_map::Entry::Vacant(e) = rem_lp_map.entry(k) {
                e.insert(active_fb.len() + rem_lps.len());
                rem_lps.push(k);
            }
        }
    }
    let ncols = active_fb.len() + rem_lps.len();
    if ncols == 0 || kept.len() < ncols {
        return None;
    }

    let mut dense_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::with_capacity(kept.len());
    let mut operator_nnz = 0usize;
    for row in &kept {
        let mut entries = Vec::with_capacity(row.fb_terms.len() + row.lp_terms.len());
        for &(j, c) in &row.fb_terms {
            if !known_zero[j] && fb_to_col[j] != usize::MAX {
                entries.push((fb_to_col[j], c));
            }
        }
        for &(k, w) in &row.lp_terms {
            if let Some(&col) = rem_lp_map.get(&k) {
                entries.push((col, w));
            }
        }
        entries.sort_unstable_by_key(|&(col, _)| col);
        operator_nnz += entries.len();
        if !entries.is_empty() {
            dense_rows.push((entries, row.rhs));
        }
    }

    if dense_rows.len() < ncols || dense_rows.iter().all(|(_, rhs)| *rhs == 0) {
        return None;
    }

    let (sol_vec, spmv_passes, block_size_used) =
        block_wiedemann_delayed_solve(&dense_rows, ncols, r, rng, ops)?;

    let mut fb_logs = vec![None; num_fb];
    for (j, &kz) in known_zero.iter().enumerate() {
        if kz {
            fb_logs[j] = Some(0);
        }
    }
    for (col, &j) in active_fb.iter().enumerate() {
        fb_logs[j] = Some(sol_vec[col]);
    }
    let mut lp_logs: HashMap<u64, u128> = HashMap::new();
    for (i, &k) in rem_lps.iter().enumerate() {
        lp_logs.insert(k, sol_vec[active_fb.len() + i]);
    }
    for (lp_k, piv_row) in elim_stack.into_iter().rev() {
        let mut val = piv_row.rhs;
        let mut ok = true;
        for &(j, c) in &piv_row.fb_terms {
            if let Some(lv) = fb_logs[j] {
                ops.fmul += 1;
                ops.fadd += 1;
                val = sub_mod_u128(val, mul_mod_u128(c, lv, r), r);
            } else {
                ok = false;
                break;
            }
        }
        for &(k, w) in &piv_row.lp_terms {
            if k == lp_k {
                continue;
            }
            if let Some(&lv) = lp_logs.get(&k) {
                ops.fmul += 1;
                ops.fadd += 1;
                val = sub_mod_u128(val, mul_mod_u128(w, lv, r), r);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            lp_logs.insert(lp_k, val);
        }
    }

    let cols_before = active_fb.len() + cols_2core_lp_before;
    let stats = MarkowitzSgeStats {
        cols_before,
        cols_core: ncols,
        cols_eliminated: cols_before.saturating_sub(ncols),
        block_size_used,
        spmv_passes,
    };
    Some((
        LinAlgSolution {
            fb_logs,
            lp_logs,
            rows_2core: kept.len(),
            cols_active_fb: active_fb.len(),
            cols_2core_lp_before,
            cols_2core_lp_after: rem_lps.len(),
            raw_2core_nnz,
            operator_nnz,
            wiedemann_succeeded: true,
        },
        stats,
    ))
}

/// Saved unimodular (`piv_c in {+1, -1}`) integer elimination pivot `(col, piv_c, piv_row)`.
pub type UnimodularSgePivot = (usize, i64, IntRelationRow);

/// R4-L3: Exact Unimodular (`pivot in {+-1}`) Markowitz SGE over `Z` for Order-Free CRT,
/// returning `(compressed_rows, pivots, col_remap, active_cols)` so both cold basis certification
/// AND per-target descent rows project directly onto the compressed `active_cols` system!
pub fn unimodular_sge_int_with_pivots(
    rows: &[IntRelationRow],
    ncols: usize,
    max_col_deg: usize,
) -> (
    Vec<IntRelationRow>,
    Vec<UnimodularSgePivot>,
    Vec<usize>,
    usize,
) {
    let mut work: Vec<IntRelationRow> = rows.to_vec();
    let mut pivots: Vec<UnimodularSgePivot> = Vec::new();
    let mut col_eliminated = vec![false; ncols];
    let mut rem_cols = ncols;

    for (col, elim_slot) in col_eliminated.iter_mut().enumerate().take(ncols) {
        if rem_cols <= 2 || work.len() <= rem_cols + 2 {
            break;
        }
        let mut inc: Vec<(usize, i64, usize)> = Vec::new();
        for (ri, (entries, _, _)) in work.iter().enumerate() {
            if let Some(&(_, c)) = entries.iter().find(|&&(j, _)| j == col) {
                inc.push((ri, c, entries.len()));
            }
        }
        if inc.len() < 2 || inc.len() > max_col_deg {
            continue;
        }
        // Choose lightest row with unimodular `c in {+1, -1}`, bounded weight `<= 10`, and small entries `<= 4`.
        let best_piv = inc
            .iter()
            .filter(|&&(ri, c, wt)| {
                (c == 1 || c == -1)
                    && (max_col_deg <= 3
                        || (wt <= 10 && work[ri].0.iter().all(|&(_, v)| v.abs() <= 4)))
            })
            .min_by_key(|&&(_, _, wt)| wt)
            .copied();
        let Some((piv_r, piv_c, _)) = best_piv else {
            continue;
        };
        let piv_row = work.swap_remove(piv_r);
        let (ref piv_entries, piv_a, piv_b) = piv_row;
        let mut next_work = Vec::with_capacity(work.len());
        for (entries, a, b) in work {
            if let Some(&(_, c)) = entries.iter().find(|&&(j, _)| j == col) {
                let mult = -c * piv_c; // since `piv_c in {+-1}`, `c + mult * piv_c == 0`!
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(j, v) in &entries {
                    *map.entry(j).or_insert(0) += v;
                }
                for &(j, v) in piv_entries {
                    *map.entry(j).or_insert(0) += mult * v;
                }
                let new_entries: Vec<(usize, i64)> =
                    map.into_iter().filter(|&(_, v)| v != 0).collect();
                let new_a = a + (mult as i128) * piv_a;
                let new_b = b + (mult as i128) * piv_b;
                if !new_entries.is_empty() {
                    next_work.push((new_entries, new_a, new_b));
                }
            } else {
                next_work.push((entries, a, b));
            }
        }
        work = next_work;
        *elim_slot = true;
        rem_cols -= 1;
        pivots.push((col, piv_c, piv_row));
    }

    let mut col_remap = vec![usize::MAX; ncols];
    let mut active_cols = 0usize;
    for (j, &elim) in col_eliminated.iter().enumerate() {
        if !elim {
            col_remap[j] = active_cols;
            active_cols += 1;
        }
    }
    let remapped_rows: Vec<IntRelationRow> = work
        .into_iter()
        .filter_map(|(es, a, b)| {
            let mut nes: Vec<(usize, i64)> = es
                .into_iter()
                .filter_map(|(j, c)| {
                    let nj = col_remap[j];
                    if nj != usize::MAX && c != 0 {
                        Some((nj, c))
                    } else {
                        None
                    }
                })
                .collect();
            nes.sort_unstable_by_key(|&(j, _)| j);
            if nes.is_empty() {
                None
            } else {
                Some((nes, a, b))
            }
        })
        .collect();
    (remapped_rows, pivots, col_remap, active_cols)
}

/// Projects a new integer target row through the saved `UnimodularSgePivot` elimination stack
/// onto the compressed `0..active_cols` column space over `Z`.
pub fn project_row_unimodular_sge(
    row: &IntRelationRow,
    pivots: &[UnimodularSgePivot],
    col_remap: &[usize],
) -> Option<IntRelationRow> {
    let (mut entries, mut a, mut b) = row.clone();
    for &(col, piv_c, (ref piv_entries, piv_a, piv_b)) in pivots {
        if let Some(&(_, c)) = entries.iter().find(|&&(j, _)| j == col) {
            let mult = -c * piv_c;
            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for &(j, v) in &entries {
                *map.entry(j).or_insert(0) += v;
            }
            for &(j, v) in piv_entries {
                *map.entry(j).or_insert(0) += mult * v;
            }
            entries = map.into_iter().filter(|&(_, v)| v != 0).collect();
            a += (mult as i128) * piv_a;
            b += (mult as i128) * piv_b;
        }
    }
    let mut remapped: Vec<(usize, i64)> = entries
        .into_iter()
        .filter_map(|(j, c)| {
            let nj = *col_remap.get(j)?;
            if nj != usize::MAX && c != 0 {
                Some((nj, c))
            } else {
                None
            }
        })
        .collect();
    remapped.sort_unstable_by_key(|&(j, _)| j);
    if remapped.is_empty() {
        None
    } else {
        Some((remapped, a, b))
    }
}

/// R4-L3: Exact Unimodular (`pivot in {+-1}`) Markowitz SGE over `Z` for Order-Free CRT.
/// Eliminates integer columns of degree `<= 3` with `pivot in {+1, -1}` (zero fractions, exact over `Z`!),
/// returning the compressed rows `(entries, alpha, beta)` and number of eliminated columns.
pub fn unimodular_sge_int(rows: &[IntRelationRow], ncols: usize) -> (Vec<IntRelationRow>, usize) {
    let mut work: Vec<IntRelationRow> = rows.to_vec();
    let mut eliminated = 0usize;
    for col in 0..ncols {
        let mut inc: Vec<(usize, i64)> = Vec::new();
        for (ri, (entries, _, _)) in work.iter().enumerate() {
            if let Some(&(_, c)) = entries.iter().find(|&&(j, _)| j == col) {
                inc.push((ri, c));
            }
        }
        if inc.len() < 2 || inc.len() > 3 {
            continue;
        }
        let Some(&(piv_r, piv_c)) = inc.iter().find(|&&(_, c)| c == 1 || c == -1) else {
            continue;
        };
        let (piv_entries, piv_a, piv_b) = work.swap_remove(piv_r);
        let mut next_work = Vec::with_capacity(work.len());
        for (entries, a, b) in work {
            if let Some(&(_, c)) = entries.iter().find(|&&(j, _)| j == col) {
                let mult = -c * piv_c; // since `piv_c in {+-1}`, `c + mult * piv_c == 0`!
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(j, v) in &entries {
                    *map.entry(j).or_insert(0) += v;
                }
                for &(j, v) in &piv_entries {
                    *map.entry(j).or_insert(0) += mult * v;
                }
                let new_entries: Vec<(usize, i64)> =
                    map.into_iter().filter(|&(_, v)| v != 0).collect();
                let new_a = a + (mult as i128) * piv_a;
                let new_b = b + (mult as i128) * piv_b;
                if !new_entries.is_empty() {
                    next_work.push((new_entries, new_a, new_b));
                }
            } else {
                next_work.push((entries, a, b));
            }
        }
        work = next_work;
        eliminated += 1;
    }
    (work, eliminated)
}
