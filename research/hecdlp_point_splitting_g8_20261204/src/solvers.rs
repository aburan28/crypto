//! Strictly coordinate-only Genus-8 Jacobian discrete-logarithm solvers:
//! `solve_jacobian_logarithm(curve, d1, d2, r, method, seed)` takes ONLY
//! public curve parameters, Mumford coordinates `(d1, d2)`, prime subgroup
//! order `r`, and PRNG seed — never any planted scalar witness — and checks
//! `[d_hat] d1 == d2` on `Jac(C_8)(F_p)` before returning `Ok`.

use std::collections::{HashMap, HashSet};

use crate::bigint::{Prng, U256};
use crate::curve::{Curve8, Div8, GENUS};
use crate::field::OpCounter;
use crate::linalg::{
    build_2core_system, relations_to_folded_rows, relations_to_unfolded_rows, signed_i32_mod_r,
    solve_dense_gauss_u256, solve_sparse_wiedemann_u256, LaStats, QuadOrbitKey, RawRelRow,
    SparseRow, Zeta17Folder,
};

type MixedRelRow = (Vec<(usize, U256)>, Vec<(QuadPlace, U256)>, U256, U256);
use crate::sieve::{
    run_one_relation_pencil, try_split_target_collision_pencil, try_split_target_with_known_quads,
    PencilSieveConfig, Relation, SieveStats,
};
use crate::splitting::{try_split_divisor, FactorBase1, QuadPlace, SplitMode};

/// Solver arms evaluated head-to-head in the Genus-8 benchmark suite.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverMethod {
    /// Distinguished-point negation (and `zeta_{17}`-orbit when cyclic) Pollard rho.
    BaselineRho,
    /// Random Cantor walk + Pellet-Stickelberger + `x^p mod u` + CZ over `B=1`.
    BaselineIcB1,
    /// Enge-Gaudry dense `B=2` Cantor walk + dense Gaussian elimination mod `r`.
    BaselineIcB2Dense,
    /// Lead G8-L1: Cantor walk + Frobenius composition `Quad-1LP`/`Quad-2LP` + implicit 2-core Wiedemann.
    LeadG8L1Quad2Lp,
    /// Lead G8-L2: Degree-9 function-pencil sieve + Vieta `Quad-2LP` + implicit 2-core Wiedemann.
    LeadG8L2PencilSieve,
    /// Lead G8-L3: `G8-L2` relation sieve + Pole-Cancellation & Collision-Pencil target splitter.
    LeadG8L3CollisionTarget,
    /// Lead G8-L4: 17x `zeta_{17}` automorphism-folded FB & Quad-LP + pencil sieve + collision target + `U256` Wiedemann.
    LeadG8L4Zeta17Folded,
}

impl SolverMethod {
    pub const fn as_str(&self) -> &'static str {
        match self {
            Self::BaselineRho => "Baseline-Rho",
            Self::BaselineIcB1 => "Baseline-IC-B1",
            Self::BaselineIcB2Dense => "Baseline-IC-B2-Dense",
            Self::LeadG8L1Quad2Lp => "Lead-G8-L1-Quad2LP",
            Self::LeadG8L2PencilSieve => "Lead-G8-L2-PencilSieve",
            Self::LeadG8L3CollisionTarget => "Lead-G8-L3-CollisionTarget",
            Self::LeadG8L4Zeta17Folded => "Lead-G8-L4-Zeta17Folded",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveError {
    InvalidInput(String),
    BudgetExhausted(String),
    LinearAlgebraFailed(String),
    VerificationFailed(String),
}

/// Phase-by-phase op-counted outcome of a coordinate-only solve attempt.
#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub method: SolverMethod,
    pub d_hat: Option<U256>,
    pub verified_on_jac: bool,
    pub censored: bool,
    pub projected_total_fpm: Option<f64>,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub la_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub relations_collected: usize,
    pub walk_steps: u64,
    pub la_stats: LaStats,
    pub sieve_stats: SieveStats,
    pub target_sieve_stats: SieveStats,
}

/// Coordinate-only Genus-8 Jacobian logarithm solver.
/// Inputs: `(curve, d1, d2, r, method, seed)` — ZERO access to any secret scalar `d`.
pub fn solve_jacobian_logarithm(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: SolverMethod,
    seed: u64,
) -> Result<SolveOutcome, SolveError> {
    curve.reset_ops();

    // 1. Strict input & subgroup validation (rejects off-curve and non-subgroup negative controls!)
    if d1.is_identity() || r <= U256::ONE {
        return Err(SolveError::InvalidInput(
            "generator d1 must be non-identity and r > 1".into(),
        ));
    }
    if !curve.is_valid(&d1) || !curve.is_valid(&d2) {
        return Err(SolveError::InvalidInput(
            "d1 or d2 is not a valid reduced Mumford divisor on C_8".into(),
        ));
    }
    if !curve.mul_u256(d1, r).is_identity() || !curve.mul_u256(d2, r).is_identity() {
        return Err(SolveError::InvalidInput(
            "d1 or d2 does not lie in the r-torsion subgroup".into(),
        ));
    }
    let setup_after_valid = curve.ops();

    // Trivial edge cases (`d2 == O` or `d2 == d1`)
    if d2.is_identity() {
        return Ok(SolveOutcome {
            method,
            d_hat: Some(U256::ZERO),
            verified_on_jac: true,
            censored: false,
            projected_total_fpm: None,
            setup_ops: setup_after_valid,
            rel_ops: OpCounter::default(),
            la_ops: OpCounter::default(),
            descent_ops: OpCounter::default(),
            verify_ops: OpCounter::default(),
            total_ops: setup_after_valid,
            relations_collected: 0,
            walk_steps: 0,
            la_stats: LaStats::default(),
            sieve_stats: SieveStats::default(),
            target_sieve_stats: SieveStats::default(),
        });
    }

    match method {
        SolverMethod::BaselineRho => solve_rho(curve, d1, d2, r, seed, setup_after_valid),
        SolverMethod::BaselineIcB1 => {
            solve_ic_walk(curve, d1, d2, r, method, seed, setup_after_valid)
        }
        SolverMethod::BaselineIcB2Dense => {
            solve_ic_b2_dense(curve, d1, d2, r, seed, setup_after_valid)
        }
        SolverMethod::LeadG8L1Quad2Lp => {
            solve_ic_walk(curve, d1, d2, r, method, seed, setup_after_valid)
        }
        SolverMethod::LeadG8L2PencilSieve => {
            solve_ic_pencil_unfolded(curve, d1, d2, r, method, false, seed, setup_after_valid)
        }
        SolverMethod::LeadG8L3CollisionTarget => {
            solve_ic_pencil_unfolded(curve, d1, d2, r, method, true, seed, setup_after_valid)
        }
        SolverMethod::LeadG8L4Zeta17Folded => {
            solve_ic_zeta17_folded(curve, d1, d2, r, seed, setup_after_valid)
        }
    }
}

/// Canonicalize a divisor `d` under hyperelliptic negation `+-1` (and `<phi_omega>`
/// when `folder_opt` is `Some`), returning `(canonical_div, multiplier mod r)` such that
/// `canonical_div == [multiplier] d` on `<d1>`.
fn canonicalize_rho_state(
    curve: &Curve8,
    d: Div8,
    r: U256,
    folder_opt: Option<&Zeta17Folder>,
) -> (Div8, U256) {
    let neg_d = curve.neg(d);
    if let Some(folder) = folder_opt {
        let mut best_d = d;
        let mut best_mult = U256::ONE;
        let mut best_key = div_ord_key(&d);
        for (k, &lam_k) in folder.lambda_pows.iter().enumerate() {
            let dk = if k == 0 { d } else { curve.apply_zeta17(d, k) };
            let key_pos = div_ord_key(&dk);
            if key_pos < best_key {
                best_key = key_pos;
                best_d = dk;
                best_mult = lam_k;
            }
            let dk_neg = curve.neg(dk);
            let key_neg = div_ord_key(&dk_neg);
            if key_neg < best_key {
                best_key = key_neg;
                best_d = dk_neg;
                best_mult = lam_k.neg_mod(r);
            }
        }
        (best_d, best_mult)
    } else if div_ord_key(&neg_d) < div_ord_key(&d) {
        (neg_d, r.sub(U256::ONE))
    } else {
        (d, U256::ONE)
    }
}

#[inline]
fn div_ord_key(d: &Div8) -> (u8, [u32; GENUS], [u32; GENUS]) {
    (d.deg, d.u, d.v)
}

fn solve_rho(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    seed: u64,
    _initial_ops: OpCounter,
) -> Result<SolveOutcome, SolveError> {
    let mut rng = Prng::new(seed ^ 0x48_00_99_11);

    // Enable `zeta_{17}` automorphism folding for rho on cyclic `x^{17}+a` curves (fair matched baseline!)
    let folder_opt = if curve.zeta17_pows.is_some() && r.rem_u64(17) == 1 {
        let dummy_fb = FactorBase1 {
            p: curve.p(),
            places: Vec::new(),
            by_x: Vec::new(),
            is_weierstrass_x: Vec::new(),
        };
        Zeta17Folder::build(curve, &dummy_fb, d1, r).ok()
    } else {
        None
    };
    let aut_size: f64 = if folder_opt.is_some() { 34.0 } else { 2.0 };

    // Build 32 pseudo-random walk jump steps `J_i = [a_i] d1 + [b_i] d2`
    const N_JUMPS: usize = 32;
    let mut jumps = Vec::with_capacity(N_JUMPS);
    for _ in 0..N_JUMPS {
        let a = rng.next_nonzero_u256_below(r);
        let b = rng.next_nonzero_u256_below(r);
        let jd = curve.add(curve.mul_u256(d1, a), curve.mul_u256(d2, b));
        jumps.push((jd, a, b));
    }
    let setup_ops = curve.ops();

    let r_bits = r.bits();
    let step_budget: u64 = if r_bits <= 26 {
        160_000
    } else if r_bits <= 30 {
        40_000
    } else {
        // Large `r`: calibrate exact empirical FPM/step over 1,024 live DP steps and project!
        1_024
    };
    let dp_mask: u64 = if r_bits <= 20 {
        0x3
    } else if r_bits <= 26 {
        0xF
    } else {
        0x3F
    };

    let rel_start = curve.ops();
    let mut dp_table: HashMap<Div8, (U256, U256)> = HashMap::new();
    let mut walk_steps = 0u64;

    let mut cur_a = rng.next_nonzero_u256_below(r);
    let mut cur_b = rng.next_nonzero_u256_below(r);
    let mut cur = curve.add(curve.mul_u256(d1, cur_a), curve.mul_u256(d2, cur_b));

    let mut found_d: Option<U256> = None;
    let mut chain_len = 0u64;
    let max_chain = 20 * (dp_mask + 1);

    while walk_steps < step_budget {
        let (canon_d, mult) = canonicalize_rho_state(curve, cur, r, folder_opt.as_ref());
        let fp = curve.fingerprint(&canon_d);
        if (fp & dp_mask) == 0 {
            let ca = cur_a.mul_mod(mult, r);
            let cb = cur_b.mul_mod(mult, r);
            if let Some(&(prev_a, prev_b)) = dp_table.get(&canon_d) {
                let db = cb.sub_mod(prev_b, r);
                if !db.is_zero() {
                    if let Some(inv_db) = db.inv_mod(r) {
                        let da = prev_a.sub_mod(ca, r);
                        let cand = da.mul_mod(inv_db, r);
                        found_d = Some(cand);
                        break;
                    }
                }
                // Fruitless cycle: restart walk
                cur_a = rng.next_nonzero_u256_below(r);
                cur_b = rng.next_nonzero_u256_below(r);
                cur = curve.add(curve.mul_u256(d1, cur_a), curve.mul_u256(d2, cur_b));
                chain_len = 0;
                continue;
            }
            dp_table.insert(canon_d, (ca, cb));
            chain_len = 0;
        }
        if chain_len >= max_chain {
            cur_a = rng.next_nonzero_u256_below(r);
            cur_b = rng.next_nonzero_u256_below(r);
            cur = curve.add(curve.mul_u256(d1, cur_a), curve.mul_u256(d2, cur_b));
            chain_len = 0;
            continue;
        }
        let j_idx = ((fp >> 16) as usize) & (N_JUMPS - 1);
        let (jd, ja, jb) = jumps[j_idx];
        cur = curve.add(canon_d, jd);
        cur_a = cur_a.mul_mod(mult, r).add_mod(ja, r);
        cur_b = cur_b.mul_mod(mult, r).add_mod(jb, r);
        walk_steps += 1;
        chain_len += 1;
    }
    let rel_ops = curve.ops().delta_since(rel_start);

    if let Some(d_hat) = found_d {
        let ver_start = curve.ops();
        let ok = curve.mul_u256_rtl(d1, d_hat) == d2;
        let verify_ops = curve.ops().delta_since(ver_start);
        if !ok {
            return Err(SolveError::VerificationFailed(
                "Baseline-Rho candidate failed [d_hat]d1 == d2".into(),
            ));
        }
        let mut total_ops = setup_ops;
        total_ops.add_assign(rel_ops);
        total_ops.add_assign(verify_ops);
        return Ok(SolveOutcome {
            method: SolverMethod::BaselineRho,
            d_hat: Some(d_hat),
            verified_on_jac: true,
            censored: false,
            projected_total_fpm: None,
            setup_ops,
            rel_ops,
            la_ops: OpCounter::default(),
            descent_ops: OpCounter::default(),
            verify_ops,
            total_ops,
            relations_collected: dp_table.len(),
            walk_steps,
            la_stats: LaStats::default(),
            sieve_stats: SieveStats::default(),
            target_sieve_stats: SieveStats::default(),
        });
    }

    // Budget censored: report exact measured FPM/step and calibrated expected Pollard rho FPM
    let r_f64 = u256_to_f64(r);
    let fpm_per_step = (rel_ops.fpm() as f64) / (walk_steps.max(1) as f64);
    let expected_steps = (core::f64::consts::PI * r_f64 / (2.0 * aut_size)).sqrt();
    let projected = (setup_ops.fpm() as f64) + expected_steps * fpm_per_step;
    let mut total_ops = setup_ops;
    total_ops.add_assign(rel_ops);
    Ok(SolveOutcome {
        method: SolverMethod::BaselineRho,
        d_hat: None,
        verified_on_jac: false,
        censored: true,
        projected_total_fpm: Some(projected),
        setup_ops,
        rel_ops,
        la_ops: OpCounter::default(),
        descent_ops: OpCounter::default(),
        verify_ops: OpCounter::default(),
        total_ops,
        relations_collected: dp_table.len(),
        walk_steps,
        la_stats: LaStats::default(),
        sieve_stats: SieveStats::default(),
        target_sieve_stats: SieveStats::default(),
    })
}

/// Build an augmented sparse row from a target decomposition `[a] d1 + [b] d2 == dec`.
fn target_dec_to_row_unfolded(
    dec: &crate::splitting::SplitDecomposition,
    fb_to_col: &HashMap<usize, usize>,
    lp_to_col: &HashMap<QuadPlace, usize>,
    rhs: U256,
    r: U256,
) -> Option<SparseRow> {
    let mut entries = Vec::with_capacity(dec.deg1_terms.len() + dec.quad_terms.len());
    for &(idx, c) in &dec.deg1_terms {
        let &col = fb_to_col.get(&idx)?;
        entries.push((col, signed_i32_mod_r(c, r)));
    }
    for &(qp, c) in &dec.quad_terms {
        let &col = lp_to_col.get(&qp)?;
        entries.push((col, signed_i32_mod_r(c, r)));
    }
    let mut row = SparseRow { entries, rhs };
    row.canonicalize(r);
    if row.entries.is_empty() {
        None
    } else {
        Some(row)
    }
}

/// Enge-Gaudry dense `B=2` baseline (`Baseline-IC-B2-Dense`): Cantor random walk
/// collecting `FullB2` relations over `[FB_1 | FB_2]` + dense Gaussian elimination mod `r`.
fn solve_ic_b2_dense(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    seed: u64,
    _initial_ops: OpCounter,
) -> Result<SolveOutcome, SolveError> {
    let mut rng = Prng::new(seed ^ 0xB2_DE_11_5E);
    let fb = FactorBase1::build(curve);

    // Precompute 16 random walk steps `J_i = [a_i] d1 + [b_i] d2` (mixed walk!)
    let mut jumps = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = rng.next_nonzero_u256_below(r);
        let b = rng.next_nonzero_u256_below(r);
        let jd = curve.add(curve.mul_u256(d1, a), curve.mul_u256(d2, b));
        jumps.push((jd, a, b));
    }
    let setup_ops = curve.ops();

    // Collect mixed relations `[a_k] d1 + [b_k] d2 = sum c_i P_i + sum e_j Q_j`
    // directly in Enge-Gaudry dense `B=2` style until `(rows >= cols + 4)` on the active dense matrix!
    let rel_start = curve.ops();
    let mut cur_a = rng.next_nonzero_u256_below(r);
    let mut cur_b = rng.next_nonzero_u256_below(r);
    let mut cur = curve.add(curve.mul_u256(d1, cur_a), curve.mul_u256(d2, cur_b));

    let mut raw_mixed: Vec<MixedRelRow> = Vec::new();
    let mut walk_steps = 0u64;
    let step_cap: u64 = if curve.p() <= 31 {
        45_000
    } else if curve.p() <= 43 {
        12_000
    } else {
        8_000
    };

    // Wait until dense `B=2` matrix solves cleanly (peeling degree-1 leaves before dense Gauss)
    let mut solved_b2: Option<(U256, LaStats)> = None;
    let mut fb_seen: HashSet<usize> = HashSet::new();
    let mut quad_seen: HashSet<QuadPlace> = HashSet::new();
    let mut next_try_rels = fb.places.len() + ((curve.p() as usize * curve.p() as usize) / 4);
    let mut la_ops_acc = OpCounter::default();

    while walk_steps < step_cap {
        let j = (rng.next_u64() as usize) & 15;
        let (jd, ja, jb) = jumps[j];
        cur = curve.add(cur, jd);
        cur_a = cur_a.add_mod(ja, r);
        cur_b = cur_b.add_mod(jb, r);
        walk_steps += 1;

        if let Some(dec) = try_split_divisor(curve, &fb, &cur, SplitMode::FullB2, &mut rng) {
            let mut fbt = Vec::with_capacity(dec.deg1_terms.len());
            for &(idx, c) in &dec.deg1_terms {
                fb_seen.insert(idx);
                fbt.push((idx, signed_i32_mod_r(c, r)));
            }
            let mut lpt = Vec::with_capacity(dec.quad_terms.len());
            for &(qp, c) in &dec.quad_terms {
                quad_seen.insert(qp);
                lpt.push((qp, signed_i32_mod_r(c, r)));
            }
            if !fbt.is_empty() || !lpt.is_empty() {
                raw_mixed.push((fbt, lpt, cur_a, cur_b));
            }
            let total_seen = fb_seen.len() + quad_seen.len();
            if raw_mixed.len() >= next_try_rels.max(total_seen + 4)
                && fb_seen.len() >= (fb.places.len() * 3) / 4
            {
                let raw_pairs: Vec<RawRelRow<QuadPlace>> = raw_mixed
                    .iter()
                    .map(|(f, l, _, _)| (f.clone(), l.clone()))
                    .collect();
                let tc = build_2core_system(&raw_pairs, r);
                let col_d = tc.total_cols;
                let total_cols = col_d + 1;
                let mut rows = Vec::with_capacity(tc.rows.len());
                for (fbt, lpt, a, b) in &raw_mixed {
                    if !lpt.iter().all(|(qp, _)| tc.lp_to_col.contains_key(qp))
                        || !fbt.iter().all(|(idx, _)| tc.fb_to_col.contains_key(idx))
                    {
                        continue;
                    }
                    let mut entries = Vec::with_capacity(fbt.len() + lpt.len() + 1);
                    for &(idx, v) in fbt {
                        entries.push((tc.fb_to_col[&idx], v));
                    }
                    for &(qp, v) in lpt {
                        entries.push((tc.lp_to_col[&qp], v));
                    }
                    entries.push((col_d, b.neg_mod(r)));
                    let mut row = SparseRow { entries, rhs: *a };
                    row.canonicalize(r);
                    if !row.entries.is_empty() {
                        rows.push(row);
                    }
                }
                if rows.len() >= total_cols + 2 {
                    if let Some((sol, st)) =
                        solve_dense_gauss_u256(&rows, total_cols, tc.num_fb_cols, r)
                    {
                        la_ops_acc.add_assign(st.weighted_ops);
                        solved_b2 = Some((sol[col_d], st));
                        break;
                    }
                }
                next_try_rels = raw_mixed.len() + 25;
            }
        }
    }
    let rel_ops = curve.ops().delta_since(rel_start);

    let Some((d_hat, la_stats)) = solved_b2 else {
        // Censor honestly with exact projected dense `B=2` cost (`rel` + `O(cols^3)` dense Gauss!)
        let est_cols = (fb.places.len() as f64) + ((curve.p() as f64).powi(2) / 4.0);
        let fpm_per_rel = (rel_ops.fpm() as f64) / (raw_mixed.len().max(1) as f64);
        let proj_rel = (est_cols + 10.0) * fpm_per_rel;
        let proj_la = (est_cols.powi(3) / 3.0) * (r.bits().div_ceil(64).pow(2) as f64);
        let mut total_ops = setup_ops;
        total_ops.add_assign(rel_ops);
        total_ops.add_assign(la_ops_acc);
        return Ok(SolveOutcome {
            method: SolverMethod::BaselineIcB2Dense,
            d_hat: None,
            verified_on_jac: false,
            censored: true,
            projected_total_fpm: Some((setup_ops.fpm() as f64) + proj_rel + proj_la),
            setup_ops,
            rel_ops,
            la_ops: la_ops_acc,
            descent_ops: OpCounter::default(),
            verify_ops: OpCounter::default(),
            total_ops,
            relations_collected: raw_mixed.len(),
            walk_steps,
            la_stats: LaStats {
                num_rows: raw_mixed.len(),
                num_cols: fb_seen.len() + quad_seen.len() + 1,
                num_fb_cols: fb_seen.len(),
                num_lp_cols: quad_seen.len(),
                ..LaStats::default()
            },
            sieve_stats: SieveStats::default(),
            target_sieve_stats: SieveStats::default(),
        });
    };
    let la_ops = la_ops_acc;

    let ver_start = curve.ops();
    let ok = curve.mul_u256_rtl(d1, d_hat) == d2;
    let verify_ops = curve.ops().delta_since(ver_start);
    if !ok {
        return Err(SolveError::VerificationFailed(
            "Baseline-IC-B2-Dense candidate failed [d_hat]d1 == d2".into(),
        ));
    }
    let mut total_ops = setup_ops;
    total_ops.add_assign(rel_ops);
    total_ops.add_assign(la_ops);
    total_ops.add_assign(verify_ops);
    Ok(SolveOutcome {
        method: SolverMethod::BaselineIcB2Dense,
        d_hat: Some(d_hat),
        verified_on_jac: true,
        censored: false,
        projected_total_fpm: None,
        setup_ops,
        rel_ops,
        la_ops,
        descent_ops: OpCounter::default(),
        verify_ops,
        total_ops,
        relations_collected: raw_mixed.len(),
        walk_steps,
        la_stats,
        sieve_stats: SieveStats::default(),
        target_sieve_stats: SieveStats::default(),
    })
}

/// Cantor random-walk IC solvers: `Baseline-IC-B1` (`PelletB1`) and `Lead-G8-L1-Quad2LP` (`Quad2Lp`).
/// Uses pure random Cantor walks of `[a] d1 + [b] d2`, 2-core peeling on quadratic LPs, and
/// unmaterialized implicit 2-core sparse Wiedemann mod `r`.
fn solve_ic_walk(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: SolverMethod,
    seed: u64,
    _initial_ops: OpCounter,
) -> Result<SolveOutcome, SolveError> {
    let mut rng = Prng::new(seed ^ 0x1C_88_AA_01);
    let fb = FactorBase1::build(curve);
    let split_mode = match method {
        SolverMethod::BaselineIcB1 => SplitMode::PelletB1,
        SolverMethod::LeadG8L1Quad2Lp => SplitMode::Quad2Lp,
        _ => unreachable!(),
    };

    let mut jumps = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = rng.next_nonzero_u256_below(r);
        let b = rng.next_nonzero_u256_below(r);
        let jd = curve.add(curve.mul_u256(d1, a), curve.mul_u256(d2, b));
        jumps.push((jd, a, b));
    }
    let setup_ops = curve.ops();

    let rel_start = curve.ops();
    let mut cur_a = rng.next_nonzero_u256_below(r);
    let mut cur_b = rng.next_nonzero_u256_below(r);
    let mut cur = curve.add(curve.mul_u256(d1, cur_a), curve.mul_u256(d2, cur_b));

    // Store mixed walk relations `(fb_terms, quad_terms, a, b)`
    let mut mixed_rels: Vec<MixedRelRow> = Vec::new();
    let mut walk_steps = 0u64;
    let step_cap: u64 = match method {
        SolverMethod::BaselineIcB1 => {
            if curve.p() <= 17 {
                12_000
            } else {
                4_000
            }
        }
        SolverMethod::LeadG8L1Quad2Lp => {
            if curve.p() <= 31 {
                70_000
            } else if curve.p() <= 43 {
                18_000
            } else {
                10_000
            }
        }
        _ => unreachable!(),
    };

    let mut solved_tuple: Option<(U256, LaStats)> = None;
    let mut last_la_stats = LaStats::default();
    let mut check_stride = (fb.places.len().max(6) * 2).min(40);
    let mut next_check = fb.places.len() + 4;

    while walk_steps < step_cap {
        let j = (rng.next_u64() as usize) & 15;
        let (jd, ja, jb) = jumps[j];
        cur = curve.add(cur, jd);
        cur_a = cur_a.add_mod(ja, r);
        cur_b = cur_b.add_mod(jb, r);
        walk_steps += 1;

        if let Some(dec) = try_split_divisor(curve, &fb, &cur, split_mode, &mut rng) {
            let mut fbt = Vec::with_capacity(dec.deg1_terms.len());
            for &(idx, c) in &dec.deg1_terms {
                fbt.push((idx, signed_i32_mod_r(c, r)));
            }
            let mut lpt = Vec::with_capacity(dec.quad_terms.len());
            for &(qp, c) in &dec.quad_terms {
                lpt.push((qp, signed_i32_mod_r(c, r)));
            }
            if !fbt.is_empty() || !lpt.is_empty() {
                mixed_rels.push((fbt, lpt, cur_a, cur_b));
            }

            if mixed_rels.len() >= next_check {
                // Build 2-core over LP vertices, keeping `(a, b)` side-by-side!
                let raw_pairs: Vec<RawRelRow<QuadPlace>> = mixed_rels
                    .iter()
                    .map(|(f, l, _, _)| (f.clone(), l.clone()))
                    .collect();
                let tc = build_2core_system(&raw_pairs, r);
                // Re-attach `(a, b)` for surviving rows (every row whose LPs are all in `tc.lp_to_col`)
                let col_d = tc.total_cols;
                let total_cols = col_d + 1;
                let mut rows_aug = Vec::with_capacity(tc.rows.len());
                for (fbt, lpt, a, b) in &mixed_rels {
                    if !lpt.iter().all(|(qp, _)| tc.lp_to_col.contains_key(qp)) {
                        continue;
                    }
                    if !fbt.iter().all(|(idx, _)| tc.fb_to_col.contains_key(idx)) {
                        continue;
                    }
                    let mut entries = Vec::with_capacity(fbt.len() + lpt.len() + 1);
                    for &(idx, v) in fbt {
                        entries.push((tc.fb_to_col[&idx], v));
                    }
                    for &(qp, v) in lpt {
                        entries.push((tc.lp_to_col[&qp], v));
                    }
                    entries.push((col_d, b.neg_mod(r)));
                    let mut row = SparseRow { entries, rhs: *a };
                    row.canonicalize(r);
                    if !row.entries.is_empty() {
                        rows_aug.push(row);
                    }
                }
                if rows_aug.len() >= total_cols + 2 && tc.num_fb_cols >= 3 {
                    let solve_res =
                        if r > U256::from_u64(8 * (total_cols as u64) * (total_cols as u64)) {
                            solve_sparse_wiedemann_u256(
                                &rows_aug,
                                total_cols,
                                tc.num_fb_cols,
                                r,
                                seed.wrapping_add(walk_steps),
                            )
                        } else {
                            None
                        }
                        .or_else(|| {
                            if total_cols <= 1024 {
                                solve_dense_gauss_u256(&rows_aug, total_cols, tc.num_fb_cols, r)
                            } else {
                                None
                            }
                        });
                    if let Some((sol, st)) = solve_res {
                        solved_tuple = Some((sol[col_d], st));
                        break;
                    }
                }
                last_la_stats = LaStats {
                    num_rows: rows_aug.len(),
                    num_cols: total_cols,
                    num_fb_cols: tc.num_fb_cols,
                    num_lp_cols: tc.lp_to_col.len(),
                    ..LaStats::default()
                };
                next_check = mixed_rels.len() + check_stride;
                check_stride = (check_stride * 5 / 4).min(200);
            }
        }
    }
    let rel_ops = curve.ops().delta_since(rel_start);

    if let Some((d_hat, la_stats)) = solved_tuple {
        let la_ops = la_stats.weighted_ops;
        let ver_start = curve.ops();
        let ok = curve.mul_u256_rtl(d1, d_hat) == d2;
        let verify_ops = curve.ops().delta_since(ver_start);
        if !ok {
            return Err(SolveError::VerificationFailed(format!(
                "{} candidate failed [d_hat]d1 == d2",
                method.as_str()
            )));
        }
        let mut total_ops = setup_ops;
        total_ops.add_assign(rel_ops);
        total_ops.add_assign(la_ops);
        total_ops.add_assign(verify_ops);
        return Ok(SolveOutcome {
            method,
            d_hat: Some(d_hat),
            verified_on_jac: true,
            censored: false,
            projected_total_fpm: None,
            setup_ops,
            rel_ops,
            la_ops,
            descent_ops: OpCounter::default(),
            verify_ops,
            total_ops,
            relations_collected: mixed_rels.len(),
            walk_steps,
            la_stats,
            sieve_stats: SieveStats::default(),
            target_sieve_stats: SieveStats::default(),
        });
    }

    // Censored: project expected FPM honestly from measured per-step FPM and S_8 split rate!
    let fpm_per_step = (rel_ops.fpm() as f64) / (walk_steps.max(1) as f64);
    let projected = match method {
        SolverMethod::BaselineIcB1 => {
            let need_rels = (fb.places.len() as f64) + 4.0;
            let expected_steps = need_rels * 40_320.0;
            (setup_ops.fpm() as f64) + expected_steps * fpm_per_step
        }
        SolverMethod::LeadG8L1Quad2Lp => {
            let v_quad = (curve.p() as f64).powi(2) / 4.0;
            let need_rels = (fb.places.len() as f64) + v_quad;
            let expected_steps = need_rels * (40_320.0 / 239.0);
            (setup_ops.fpm() as f64) + expected_steps * fpm_per_step
        }
        _ => (setup_ops.fpm() + rel_ops.fpm()) as f64,
    };
    let mut total_ops = setup_ops;
    total_ops.add_assign(rel_ops);
    Ok(SolveOutcome {
        method,
        d_hat: None,
        verified_on_jac: false,
        censored: true,
        projected_total_fpm: Some(projected),
        setup_ops,
        rel_ops,
        la_ops: OpCounter::default(),
        descent_ops: OpCounter::default(),
        verify_ops: OpCounter::default(),
        total_ops,
        relations_collected: mixed_rels.len(),
        walk_steps,
        la_stats: last_la_stats,
        sieve_stats: SieveStats::default(),
        target_sieve_stats: SieveStats::default(),
    })
}

/// Sample 8 distinct factor-base indices and random signs for a pencil base divisor.
fn sample_base_8_tuple(n_fb: usize, rng: &mut Prng) -> ([usize; GENUS], [i8; GENUS]) {
    assert!(n_fb >= GENUS, "need at least 8 degree-1 FB points");
    let mut idxs = [0usize; GENUS];
    let mut signs = [1i8; GENUS];
    let mut placed = 0usize;
    while placed < GENUS {
        let cand = (rng.next_u64() as usize) % n_fb;
        if idxs[..placed].contains(&cand) {
            continue;
        }
        idxs[placed] = cand;
        signs[placed] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
        placed += 1;
    }
    (idxs, signs)
}

/// Leads G8-L2 (`use_collision_target = false`) and G8-L3 (`use_collision_target = true`):
/// 1. Relation phase: zero-group-op Degree-9 Function-Pencil Sieve (`G8-L2`)
/// 2. 2-Core peeling + Target individual-log phase (either Cantor walk `Quad2Lp`
///    for `G8-L2` OR Pole-Cancellation + Collision-Pencil `G8-L3`!)
/// 3. Implicit 2-core sparse Wiedemann mod `r` (`U256`) + `[d_hat] d1 == d2` check!
#[allow(clippy::too_many_arguments)]
fn solve_ic_pencil_unfolded(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: SolverMethod,
    use_collision_target: bool,
    seed: u64,
    _initial_ops: OpCounter,
) -> Result<SolveOutcome, SolveError> {
    let mut rng = Prng::new(seed ^ 0x9E_2C_11_88);
    let fb = FactorBase1::build(curve);
    if fb.places.len() < GENUS {
        return Err(SolveError::BudgetExhausted(
            "fewer than 8 degree-1 places in factor base".into(),
        ));
    }
    let setup_ops = curve.ops();

    // Adaptive pencil sieve config: for small/medium p <= 70 use Quad-2LP,
    // for larger unfolded p use Quad-1LP/Quad-2LP with generous pencil cap.
    // Adaptive pencil sieve config: for general primes `p <= 64`, use `Quad-3LP`
    // (`(1^3, 2, 2, 2)`, `1,675 / 362,880` = `4.04x` higher yield over the same quadratic set);
    // for larger unfolded primes `p > 64`, use `ZERO_LP` to avoid quadratic column growth.
    let cfg = if curve.p() <= 64 {
        PencilSieveConfig {
            max_quad_lps: 3,
            min_bucket_hits: 3,
        }
    } else {
        PencilSieveConfig::ZERO_LP
    };

    let rel_start = curve.ops();
    let mut rels: Vec<Relation> = Vec::new();
    let mut sieve_stats = SieveStats::default();
    let pencil_cap: u64 = if curve.p() <= 43 {
        80_000
    } else if curve.p() <= 64 {
        40_000
    } else {
        260_000
    };

    let mut two_core_ready = None;
    let mut next_peel_at = (fb.places.len() + 6).max(20);
    let mut peel_stride = (fb.places.len() * 2).max(20);
    let mut seen_pencils: HashSet<([usize; GENUS], [i8; GENUS])> = HashSet::new();
    let dedup_pencils = fb.places.len() <= 13;
    let mut dup_streak = 0usize;

    while sieve_stats.pencils_run < pencil_cap {
        let (mut idxs, mut signs) = sample_base_8_tuple(fb.places.len(), &mut rng);
        if dedup_pencils {
            // Canonicalize tuple order + global sign flip so duplicate pencils are skipped
            let mut pairs: [(usize, i8); GENUS] = core::array::from_fn(|j| (idxs[j], signs[j]));
            pairs.sort_unstable_by_key(|&(idx, _)| idx);
            if pairs[0].1 < 0 {
                for p in &mut pairs {
                    p.1 = -p.1;
                }
            }
            for j in 0..GENUS {
                idxs[j] = pairs[j].0;
                signs[j] = pairs[j].1;
            }
            if !seen_pencils.insert((idxs, signs)) {
                dup_streak += 1;
                if dup_streak > 256 {
                    break;
                }
                continue;
            }
            dup_streak = 0;
        }
        run_one_relation_pencil(
            curve,
            &fb,
            &idxs,
            &signs,
            cfg,
            &mut rng,
            &mut rels,
            &mut sieve_stats,
        );
        if rels.len() >= next_peel_at || sieve_stats.pencils_run.is_multiple_of(500) {
            let raw = relations_to_unfolded_rows(&rels, r);
            let tc = build_2core_system(&raw, r);
            if tc.rows.len() >= tc.total_cols + 4 && tc.num_fb_cols == fb.places.len() {
                two_core_ready = Some(tc);
                break;
            }
            if rels.len() >= next_peel_at {
                next_peel_at = rels.len() + peel_stride;
                peel_stride = (peel_stride * 5 / 4).min(200);
            }
        }
    }
    if two_core_ready.is_none() && !rels.is_empty() {
        let raw = relations_to_unfolded_rows(&rels, r);
        let tc = build_2core_system(&raw, r);
        if tc.rows.len() >= tc.total_cols + 2 && tc.num_fb_cols >= fb.places.len().saturating_sub(1)
        {
            two_core_ready = Some(tc);
        }
    }
    let mut rel_ops = curve.ops().delta_since(rel_start);

    let Some(mut tc) = two_core_ready else {
        let mut total_ops = setup_ops;
        total_ops.add_assign(rel_ops);
        return Ok(SolveOutcome {
            method,
            d_hat: None,
            verified_on_jac: false,
            censored: true,
            projected_total_fpm: None,
            setup_ops,
            rel_ops,
            la_ops: OpCounter::default(),
            descent_ops: OpCounter::default(),
            verify_ops: OpCounter::default(),
            total_ops,
            relations_collected: rels.len(),
            walk_steps: 0,
            la_stats: LaStats::default(),
            sieve_stats,
            target_sieve_stats: SieveStats::default(),
        });
    };

    // Target individual-log phase: find TWO independent target splits
    // `dec_1` for `[a1] d1` (normalization) and `dec_2` for `[a2] d1 + [b2] d2` (`b2 != 0`)
    let desc_start = curve.ops();
    let known_quads: HashSet<QuadPlace> = tc.lp_to_col.keys().copied().collect();
    let mut target_sieve_stats = SieveStats::default();
    let mut walk_steps = 0u64;

    let find_target_split = |is_d2: bool,
                             rng_t: &mut Prng,
                             walk_steps: &mut u64,
                             tstats: &mut SieveStats|
     -> Option<(U256, U256, crate::splitting::SplitDecomposition)> {
        let mut step_a = rng_t.next_nonzero_u256_below(r);
        let mut step_b = if is_d2 {
            rng_t.next_nonzero_u256_below(r)
        } else {
            U256::ZERO
        };
        let mut cur = if is_d2 {
            curve.add(curve.mul_u256(d1, step_a), curve.mul_u256(d2, step_b))
        } else {
            curve.mul_u256(d1, step_a)
        };
        let inc_a = rng_t.next_nonzero_u256_below(r);
        let inc_d = curve.mul_u256(d1, inc_a);

        for _ in 0..80_000 {
            *walk_steps += 1;
            let split_opt = if use_collision_target {
                try_split_target_with_known_quads(
                    curve,
                    &fb,
                    &cur,
                    &known_quads,
                    cfg.max_quad_lps,
                    rng_t,
                    tstats,
                )
            } else {
                let mode = if cfg.max_quad_lps >= 3 {
                    SplitMode::FullB2
                } else if cfg.max_quad_lps == 2 {
                    SplitMode::Quad2Lp
                } else if cfg.max_quad_lps == 1 {
                    SplitMode::Quad1Lp
                } else {
                    SplitMode::NaiveB1
                };
                try_split_divisor(curve, &fb, &cur, mode, rng_t).filter(|dec| {
                    dec.quad_terms
                        .iter()
                        .all(|(qp, _)| known_quads.contains(qp))
                })
            };
            if let Some(dec) = split_opt {
                if dec
                    .deg1_terms
                    .iter()
                    .all(|(i, _)| tc.fb_to_col.contains_key(i))
                    && (!dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty())
                {
                    return Some((step_a, step_b, dec));
                }
            }
            cur = curve.add(cur, inc_d);
            step_a = step_a.add_mod(inc_a, r);
            let _ = &mut step_b;
        }
        None
    };

    let (a1, _b1, dec1) =
        find_target_split(false, &mut rng, &mut walk_steps, &mut target_sieve_stats).ok_or_else(
            || SolveError::BudgetExhausted("target D1 split budget exhausted".into()),
        )?;
    let (a2, b2, dec2) =
        find_target_split(true, &mut rng, &mut walk_steps, &mut target_sieve_stats).ok_or_else(
            || SolveError::BudgetExhausted("target D2 split budget exhausted".into()),
        )?;
    let descent_ops = curve.ops().delta_since(desc_start);

    // Linear algebra: prepend `[dec1 == a1]` to `tc.rows` and solve via unmaterialized sparse Wiedemann!
    // If `tc` has a hidden corank (disconnected 2-core component), `[d_hat]d1 == d2` rejects the
    // non-unique particular solution and harvests extra relations to close the rank!
    let mut la_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();
    let mut final_la_stats = LaStats::default();
    let mut verified_d_hat: Option<U256> = None;
    let inv_b2 = b2
        .inv_mod(r)
        .ok_or_else(|| SolveError::LinearAlgebraFailed("b2 not invertible mod r".into()))?;

    for extra_round in 0..5 {
        let norm_row = target_dec_to_row_unfolded(&dec1, &tc.fb_to_col, &tc.lp_to_col, a1, r)
            .ok_or_else(|| SolveError::LinearAlgebraFailed("empty D1 normalization row".into()))?;
        let mut aug_rows = Vec::with_capacity(tc.rows.len() + 1);
        aug_rows.push(norm_row);
        aug_rows.extend(tc.rows.iter().cloned());

        let solve_res =
            if r > U256::from_u64(8 * (tc.total_cols as u64) * (tc.total_cols as u64)) {
                solve_sparse_wiedemann_u256(
                    &aug_rows,
                    tc.total_cols,
                    tc.num_fb_cols,
                    r,
                    seed.wrapping_add(extra_round * 997),
                )
            } else {
                None
            }
            .or_else(|| {
                if tc.total_cols <= 1024 {
                    solve_dense_gauss_u256(&aug_rows, tc.total_cols, tc.num_fb_cols, r)
                } else {
                    None
                }
            });

        if let Some((vec_x, st)) = solve_res {
            la_ops.add_assign(st.weighted_ops);
            final_la_stats = st;
            if let Some(row2) =
                target_dec_to_row_unfolded(&dec2, &tc.fb_to_col, &tc.lp_to_col, U256::ZERO, r)
            {
                let mut lhs2 = U256::ZERO;
                for &(col, val) in &row2.entries {
                    lhs2 = lhs2.add_mod(val.mul_mod(vec_x[col], r), r);
                }
                let cand_d = lhs2.sub_mod(a2, r).mul_mod(inv_b2, r);
                let ver_start = curve.ops();
                let ok = curve.mul_u256_rtl(d1, cand_d) == d2;
                verify_ops.add_assign(curve.ops().delta_since(ver_start));
                if ok {
                    verified_d_hat = Some(cand_d);
                    break;
                }
            }
        }
        // Harvest extra pencils and re-peel 2-core to close any remaining corank
        let rel_more_start = curve.ops();
        for _ in 0..400 {
            let (idxs, signs) = sample_base_8_tuple(fb.places.len(), &mut rng);
            run_one_relation_pencil(
                curve,
                &fb,
                &idxs,
                &signs,
                cfg,
                &mut rng,
                &mut rels,
                &mut sieve_stats,
            );
        }
        rel_ops.add_assign(curve.ops().delta_since(rel_more_start));
        let raw = relations_to_unfolded_rows(&rels, r);
        tc = build_2core_system(&raw, r);
    }

    let d_hat = verified_d_hat.ok_or_else(|| {
        SolveError::VerificationFailed(format!(
            "{} recovered scalar failed [d_hat]d1 == d2",
            method.as_str()
        ))
    })?;

    let mut total_ops = setup_ops;
    total_ops.add_assign(rel_ops);
    total_ops.add_assign(la_ops);
    total_ops.add_assign(descent_ops);
    total_ops.add_assign(verify_ops);

    Ok(SolveOutcome {
        method,
        d_hat: Some(d_hat),
        verified_on_jac: true,
        censored: false,
        projected_total_fpm: None,
        setup_ops,
        rel_ops,
        la_ops,
        descent_ops,
        verify_ops,
        total_ops,
        relations_collected: rels.len(),
        walk_steps,
        la_stats: final_la_stats,
        sieve_stats,
        target_sieve_stats,
    })
}

/// Lead G8-L4: `Zeta_{17}` Automorphism-Equivariant 17x Folded FB & Quad-LP Orbit Solver
/// on `C_8: y^2 = x^{17} + a` (`p = 1 mod 34`), combining:
/// - 17x folded degree-1 FB + 17x folded irreducible quadratic orbits,
/// - Degree-9 Function-Pencil Sieve (`G8-L2`),
/// - Pole-Cancellation & Collision-Pencil Target Splitter (`G8-L3`),
/// - Implicit 2-Core Sparse Wiedemann over `U256` prime subgroups (53–104+ bits)!
fn solve_ic_zeta17_folded(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    seed: u64,
    _initial_ops: OpCounter,
) -> Result<SolveOutcome, SolveError> {
    let mut rng = Prng::new(seed ^ 0x17_5E_7A_88);
    let fb = FactorBase1::build(curve);
    let folder = Zeta17Folder::build(curve, &fb, d1, r).map_err(SolveError::InvalidInput)?;
    let setup_ops = curve.ops();

    // Adaptive LP regime:
    // - For `p <= 350` (folded quad orbits `<= 1,400`), `Quad-2LP` builds the 2-core in < 10 ms!
    // - For `p > 350` (`p = 1021`, `p = 4421`, `p = 8263`), pure `0LP` degree-9 pencil sieve
    //   completely avoids quadratic orbit growth while keeping folded FB tiny (`30..243` cols)!
    let cfg = if curve.p() <= 350 {
        PencilSieveConfig::QUAD_2LP
    } else {
        PencilSieveConfig::ZERO_LP
    };

    let rel_start = curve.ops();
    let mut rels: Vec<Relation> = Vec::new();
    let mut sieve_stats = SieveStats::default();
    let pencil_cap: u64 = if curve.p() <= 350 {
        20_000
    } else if curve.p() <= 1500 {
        40_000
    } else {
        180_000
    };

    let mut two_core_ready = None;
    let mut next_peel_at = (folder.num_deg1_orbits + 5).max(12);
    let mut peel_stride = (folder.num_deg1_orbits / 2).max(12);

    while sieve_stats.pencils_run < pencil_cap {
        let (idxs, signs) = sample_base_8_tuple(fb.places.len(), &mut rng);
        run_one_relation_pencil(
            curve,
            &fb,
            &idxs,
            &signs,
            cfg,
            &mut rng,
            &mut rels,
            &mut sieve_stats,
        );
        if rels.len() >= next_peel_at {
            let raw = relations_to_folded_rows(&rels, &folder);
            let tc = build_2core_system(&raw, r);
            if tc.rows.len() >= tc.total_cols + 4 && tc.num_fb_cols == folder.num_deg1_orbits {
                two_core_ready = Some(tc);
                break;
            }
            next_peel_at = rels.len() + peel_stride;
            peel_stride = (peel_stride * 5 / 4).min(250);
        }
    }
    let rel_ops = curve.ops().delta_since(rel_start);

    let Some(mut tc) = two_core_ready else {
        return Err(SolveError::BudgetExhausted(format!(
            "Lead-G8-L4 relation sieve exhausted {} pencils ({} rels)",
            sieve_stats.pencils_run,
            rels.len()
        )));
    };

    // Target individual-log phase using Collision-Pencil Target Splitter (`G8-L3`)
    // accepting any quadratic place whose 17x folded orbit lies in `tc.lp_to_col`!
    let desc_start = curve.ops();
    let known_quad_orbits: HashSet<QuadOrbitKey> = tc.lp_to_col.keys().copied().collect();
    let mut target_sieve_stats = SieveStats::default();
    let mut walk_steps = 0u64;

    let find_folded_target = |is_d2: bool,
                              rng_t: &mut Prng,
                              walk_steps: &mut u64,
                              tstats: &mut SieveStats|
     -> Option<(U256, U256, SparseRow)> {
        let mut step_a = rng_t.next_nonzero_u256_below(r);
        let step_b = if is_d2 {
            rng_t.next_nonzero_u256_below(r)
        } else {
            U256::ZERO
        };
        let mut cur = if is_d2 {
            curve.add(curve.mul_u256(d1, step_a), curve.mul_u256(d2, step_b))
        } else {
            curve.mul_u256(d1, step_a)
        };
        let inc_a = rng_t.next_nonzero_u256_below(r);
        let inc_d = curve.mul_u256(d1, inc_a);

        for _ in 0..80_000 {
            *walk_steps += 1;
            if let Some(dec) = try_split_target_collision_pencil(
                curve,
                &fb,
                &cur,
                cfg.max_quad_lps,
                |qp| {
                    let (okey, _) = folder.fold_quad(qp);
                    known_quad_orbits.contains(&okey)
                },
                rng_t,
                tstats,
            ) {
                let mut entries = Vec::with_capacity(dec.deg1_terms.len() + dec.quad_terms.len());
                let mut ok_all = true;
                for &(idx, c) in &dec.deg1_terms {
                    if let Some((oid, gain)) = folder.deg1_map[idx] {
                        if let Some(&col) = tc.fb_to_col.get(&oid) {
                            entries.push((col, folder.signed_coeff(c, gain)));
                        } else {
                            ok_all = false;
                            break;
                        }
                    }
                }
                if ok_all {
                    for &(qp, c) in &dec.quad_terms {
                        let (okey, gain) = folder.fold_quad(&qp);
                        if let Some(&col) = tc.lp_to_col.get(&okey) {
                            entries.push((col, folder.signed_coeff(c, gain)));
                        } else {
                            ok_all = false;
                            break;
                        }
                    }
                }
                if ok_all {
                    let mut row = SparseRow {
                        entries,
                        rhs: step_a,
                    };
                    row.canonicalize(r);
                    if !row.entries.is_empty() {
                        return Some((step_a, step_b, row));
                    }
                }
            }
            cur = curve.add(cur, inc_d);
            step_a = step_a.add_mod(inc_a, r);
        }
        None
    };

    let (_a1, _b1, row1) =
        find_folded_target(false, &mut rng, &mut walk_steps, &mut target_sieve_stats).ok_or_else(
            || SolveError::BudgetExhausted("folded D1 target split exhausted".into()),
        )?;
    let (a2, b2, row2) =
        find_folded_target(true, &mut rng, &mut walk_steps, &mut target_sieve_stats).ok_or_else(
            || SolveError::BudgetExhausted("folded D2 target split exhausted".into()),
        )?;
    let descent_ops = curve.ops().delta_since(desc_start);

    // Implicit 2-core sparse Wiedemann over `U256` prime subgroup `r`
    let mut la_ops = OpCounter::default();
    let mut final_la_stats = LaStats::default();
    let mut log_vec_opt = None;

    for extra_round in 0..4 {
        let mut aug_rows = Vec::with_capacity(tc.rows.len() + 1);
        aug_rows.push(row1.clone());
        aug_rows.extend(tc.rows.iter().cloned());

        if let Some((vec_x, st)) = solve_sparse_wiedemann_u256(
            &aug_rows,
            tc.total_cols,
            tc.num_fb_cols,
            r,
            seed.wrapping_add(extra_round * 1_009),
        ) {
            la_ops.add_assign(st.weighted_ops);
            final_la_stats = st;
            log_vec_opt = Some(vec_x);
            break;
        }
        // Harvest a small extra batch of pencils if rank-deficient
        let extra_pencils = if curve.p() <= 350 { 200 } else { 1_500 };
        for _ in 0..extra_pencils {
            let (idxs, signs) = sample_base_8_tuple(fb.places.len(), &mut rng);
            run_one_relation_pencil(
                curve,
                &fb,
                &idxs,
                &signs,
                cfg,
                &mut rng,
                &mut rels,
                &mut sieve_stats,
            );
        }
        let raw = relations_to_folded_rows(&rels, &folder);
        tc = build_2core_system(&raw, r);
    }

    let log_vec = log_vec_opt.ok_or_else(|| {
        SolveError::LinearAlgebraFailed("Lead-G8-L4 sparse Wiedemann did not converge".into())
    })?;

    let mut lhs2 = U256::ZERO;
    for &(col, val) in &row2.entries {
        lhs2 = lhs2.add_mod(val.mul_mod(log_vec[col], r), r);
    }
    let inv_b2 = b2
        .inv_mod(r)
        .ok_or_else(|| SolveError::LinearAlgebraFailed("b2 not invertible mod r".into()))?;
    let d_hat = lhs2.sub_mod(a2, r).mul_mod(inv_b2, r);

    let ver_start = curve.ops();
    let ok = curve.mul_u256_rtl(d1, d_hat) == d2;
    let verify_ops = curve.ops().delta_since(ver_start);
    if !ok {
        return Err(SolveError::VerificationFailed(
            "Lead-G8-L4 candidate failed [d_hat]d1 == d2".into(),
        ));
    }

    let mut total_ops = setup_ops;
    total_ops.add_assign(rel_ops);
    total_ops.add_assign(la_ops);
    total_ops.add_assign(descent_ops);
    total_ops.add_assign(verify_ops);

    Ok(SolveOutcome {
        method: SolverMethod::LeadG8L4Zeta17Folded,
        d_hat: Some(d_hat),
        verified_on_jac: true,
        censored: false,
        projected_total_fpm: None,
        setup_ops,
        rel_ops,
        la_ops,
        descent_ops,
        verify_ops,
        total_ops,
        relations_collected: rels.len(),
        walk_steps,
        la_stats: final_la_stats,
        sieve_stats,
        target_sieve_stats,
    })
}

fn u256_to_f64(v: U256) -> f64 {
    let mut acc = 0.0f64;
    for &w in v.0.iter().rev() {
        acc = acc * 18_446_744_073_709_551_616.0 + (w as f64);
    }
    acc
}
