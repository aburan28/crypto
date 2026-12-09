//! Coordinate-only Genus-9 HECDLP solver (`solve(curve, d1, d2, r, config, seed)`):
//! Takes ONLY Mumford coordinates `(d1, d2)`, curve equation, prime subgroup order `r` (`U256`),
//! solver configuration, and PRNG seed — ZERO access to any planted scalar!
//! Every successful return checks `[d_hat] d1 == d2` directly on `Jac(C_9)(F_p)`.

use std::collections::{BTreeMap, HashMap};

use crate::field::{pow_raw, OpCounter};
use crate::jacobian::{Div9, HypCurve9};
use crate::sieve::{build_9tuple_hub, reduce_10tuple_single_step, sieve_pencil_for_divisor};
use crate::splitting::{split_divisor, PrimePlace, SplitMode};
use crate::u256::{is_prime_u256, ModR, Rng64, U256};
use crate::wiedemann::{solve_implicit_2core_wiedemann, SparseRelation};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    BaselineIcB1,
    LeadL1Quad2Lp,
    LeadL1EngeGaudryB2,
    LeadL2PencilSieve,
    LeadL4Zeta19Folded,
    BaselineRho,
}

impl SolverArm {
    pub fn label(self) -> &'static str {
        match self {
            Self::BaselineIcB1 => "Baseline-IC-B1",
            Self::LeadL1Quad2Lp => "Lead-G9-L1-Quad2LP",
            Self::LeadL1EngeGaudryB2 => "Lead-G9-L1-EngeGaudry-B2",
            Self::LeadL2PencilSieve => "Lead-G9-L2-PencilSieve",
            Self::LeadL4Zeta19Folded => "Lead-G9-L4-Zeta19-Folded",
            Self::BaselineRho => "Baseline-Rho",
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolverConfig {
    pub arm: SolverArm,
    pub max_trials: u64,
    pub target_extra_rows: usize,
    pub use_zeta_in_rho: bool,
}

impl SolverConfig {
    pub fn default_for(arm: SolverArm, max_trials: u64) -> Self {
        Self {
            arm,
            max_trials,
            target_extra_rows: 16,
            use_zeta_in_rho: true,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveError {
    InvalidOrder,
    InvalidDivisor,
    NotInPrimeSubgroup,
    BudgetExhausted {
        trials: u64,
        relations_collected: usize,
        ops: OpCounter,
    },
    VerificationFailed,
}

#[derive(Clone, Debug)]
pub struct SolveReceipt {
    pub arm: SolverArm,
    pub d_hat: U256,
    pub verified: bool,
    pub trials: u64,
    pub relations_collected: usize,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub ops_total: OpCounter,
    pub ops_relation: OpCounter,
    pub ops_la: OpCounter,
    pub ops_descent: OpCounter,
    pub ops_verify: OpCounter,
    pub orbit_compression_factor: usize,
}

/// Public coordinate-only solver entry point for `Jac(C_9)(F_p)`.
/// Receives ONLY `(curve, d1, d2, r, config, seed)` — never any planted witness scalar.
pub fn solve(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    config: &SolverConfig,
    seed: u64,
) -> Result<SolveReceipt, SolveError> {
    let mut ops = OpCounter::default();
    if r <= U256::from_u64(2) || !r.is_odd() || !is_prime_u256(r) {
        return Err(SolveError::InvalidOrder);
    }
    if !curve.is_valid_divisor(d1, &mut ops) || !curve.is_valid_divisor(d2, &mut ops) {
        return Err(SolveError::InvalidDivisor);
    }
    if curve.is_zero(d1) {
        return Err(SolveError::InvalidDivisor);
    }
    // Subgroup membership checks: [r] d1 == 0 and [r] d2 == 0 on Jac(C_9)(F_p).
    let chk1 = curve.scalar_mul(&r, d1, &mut ops);
    let chk2 = curve.scalar_mul(&r, d2, &mut ops);
    if !curve.is_zero(&chk1) || !curve.is_zero(&chk2) {
        return Err(SolveError::NotInPrimeSubgroup);
    }
    if curve.is_zero(d2) {
        return Ok(SolveReceipt {
            arm: config.arm,
            d_hat: U256::ZERO,
            verified: true,
            trials: 0,
            relations_collected: 0,
            active_rows: 0,
            active_cols: 0,
            active_nnz: 0,
            ops_total: ops,
            ops_relation: OpCounter::default(),
            ops_la: OpCounter::default(),
            ops_descent: OpCounter::default(),
            ops_verify: ops,
            orbit_compression_factor: 1,
        });
    }

    match config.arm {
        SolverArm::BaselineRho => solve_rho(curve, d1, d2, r, config, seed, ops),
        SolverArm::BaselineIcB1 => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            SplitMode::BaselineB1PelletCz,
            config,
            seed,
            ops,
        ),
        SolverArm::LeadL1Quad2Lp => {
            solve_walk_ic(curve, d1, d2, r, SplitMode::Quad2Lp, config, seed, ops)
        }
        SolverArm::LeadL1EngeGaudryB2 => {
            solve_walk_ic(curve, d1, d2, r, SplitMode::EngeGaudryB2, config, seed, ops)
        }
        SolverArm::LeadL2PencilSieve => {
            solve_pencil_sieve_ic(curve, d1, d2, r, false, config, seed, ops)
        }
        SolverArm::LeadL4Zeta19Folded => {
            solve_pencil_sieve_ic(curve, d1, d2, r, true, config, seed, ops)
        }
    }
}

/// Discover the public eigenvalue `lambda in F_r^*` (`lambda^{19} == 1 mod r`) such that
/// `phi_zeta(d1) == [lambda] d1` on `Jac(C_9)(F_p)` using at most 19 scalar multiplications.
pub fn find_zeta19_eigenvalue(
    curve: &HypCurve9,
    d1: &Div9,
    mod_r: &ModR,
    ops: &mut OpCounter,
) -> Option<U256> {
    curve.zeta19?;
    let d1_z = curve.apply_zeta(d1, 1, ops);
    if d1_z == *d1 {
        return Some(U256::ONE);
    }
    let r_minus_1 = mod_r.r.wrapping_sub(&U256::ONE);
    let (exp, rem19) = r_minus_1.div_rem(&U256::from_u64(19));
    if !rem19.is_zero() {
        return None;
    }
    // Find a primitive 19-th root of unity omega in F_r^*.
    let mut omega = U256::ONE;
    for base in 2u64..1000 {
        let cand = mod_r.pow(mod_r.from_u64(base), exp);
        if cand != U256::ONE {
            omega = cand;
            break;
        }
    }
    if omega == U256::ONE {
        return None;
    }
    let mut lam = omega;
    for _ in 1..19 {
        let scaled = curve.scalar_mul(&lam, d1, ops);
        if scaled == d1_z {
            return Some(lam);
        }
        lam = mod_r.mul(lam, omega);
    }
    None
}

/// Column mapper supporting both unfolded prime places and `Zeta_{19}` automorphism-equivariant orbit folding!
struct ColumnMapper {
    p: u64,
    mod_r: ModR,
    zeta_powers: Option<[u64; 19]>,
    zeta_inv_powers: Option<[u64; 19]>,
    lambda_powers: Option<[U256; 19]>,
    col_map: HashMap<PrimePlace, usize>,
    next_col: usize,
}

impl ColumnMapper {
    fn new(p: u64, mod_r: ModR, zeta19: Option<u64>, lambda: Option<U256>) -> Self {
        let (zeta_powers, zeta_inv_powers, lambda_powers) = match (zeta19, lambda) {
            (Some(z), Some(lam)) => {
                let mut zp = [1u64; 19];
                let mut zip = [1u64; 19];
                let mut lp = [U256::ONE; 19];
                let z_inv = pow_raw(z, 18, p);
                for k in 1..19 {
                    zp[k] = (((zp[k - 1] as u128) * (z as u128)) % (p as u128)) as u64;
                    zip[k] = (((zip[k - 1] as u128) * (z_inv as u128)) % (p as u128)) as u64;
                    lp[k] = mod_r.mul(lp[k - 1], lam);
                }
                (Some(zp), Some(zip), Some(lp))
            }
            _ => (None, None, None),
        };
        Self {
            p,
            mod_r,
            zeta_powers,
            zeta_inv_powers,
            lambda_powers,
            col_map: HashMap::new(),
            next_col: 0,
        }
    }

    fn signed_coeff(&self, sign_count: i64) -> U256 {
        if sign_count >= 0 {
            self.mod_r.from_u64(sign_count as u64)
        } else {
            self.mod_r
                .neg(self.mod_r.from_u64(sign_count.unsigned_abs()))
        }
    }

    /// Map a signed `(PrimePlace, mult)` into `(column_id, weight_mod_r)`.
    /// When `Zeta_{19}` folding is active:
    /// - Degree-1 `(x, y_canon)`: finds canonical `x_rep = min_j (zeta^{-j} x)`, maps `P = phi_zeta^k(P_rep)` -> `+lambda^k`.
    ///   For `x == 0`, `phi_zeta(0, y) = (0, y) => (1 - lambda) log(P) == 0`, so `log(P) == 0` when `lambda != 1`.
    /// - Degree-2 `[x^2 + q1*x + q0, v1*x + v0]`: finds unique `k` minimizing `(zeta^{-k} q1, zeta^{-2k} q0)`
    ///   and pulls back `v_rep = (zeta^k v1) x + v0`, canonicalizing `+-v_rep` -> `+-lambda^k`!
    fn map_place(&mut self, place: &PrimePlace, mult: i64) -> Option<(usize, U256)> {
        if mult == 0 {
            return None;
        }
        let base_c = self.signed_coeff(mult);
        if let (Some(zp), Some(zip), Some(lp)) =
            (self.zeta_powers, self.zeta_inv_powers, self.lambda_powers)
        {
            let p = self.p;
            match *place {
                PrimePlace::Deg1 { x, y_canon } => {
                    if x == 0 {
                        // Fixed point under phi_zeta: if lambda != 1, its r-Sylow projection is 0!
                        if lp[1] != U256::ONE {
                            return None;
                        }
                        let col = *self.col_map.entry(place.clone()).or_insert_with(|| {
                            let id = self.next_col;
                            self.next_col += 1;
                            id
                        });
                        return Some((col, base_c));
                    }
                    let mut best_x = x;
                    let mut best_k = 0usize;
                    for (k, &zik) in zip.iter().enumerate() {
                        let cand_x = (((x as u128) * (zik as u128)) % (p as u128)) as u64;
                        if cand_x < best_x {
                            best_x = cand_x;
                            best_k = k;
                        }
                    }
                    // (x, y_canon) = phi_zeta^{best_k}(best_x, y_canon) because phi_zeta^k preserves y!
                    let rep = PrimePlace::Deg1 { x: best_x, y_canon };
                    let col = *self.col_map.entry(rep).or_insert_with(|| {
                        let id = self.next_col;
                        self.next_col += 1;
                        id
                    });
                    return Some((col, self.mod_r.mul(base_c, lp[best_k])));
                }
                PrimePlace::Deg2 {
                    q1,
                    q0,
                    v1_canon,
                    v0_canon,
                } => {
                    let mut best_pair = (q1, q0);
                    let mut best_k = 0usize;
                    for (k, &zik) in zip.iter().enumerate() {
                        let a1 = (((q1 as u128) * (zik as u128)) % (p as u128)) as u64;
                        let zik2 = (((zik as u128) * (zik as u128)) % (p as u128)) as u64;
                        let a0 = (((q0 as u128) * (zik2 as u128)) % (p as u128)) as u64;
                        if (a1, a0) < best_pair {
                            best_pair = (a1, a0);
                            best_k = k;
                        }
                    }
                    // Pull v back by phi_zeta^{-best_k}: b1 = zeta^{best_k} * v1_canon, b0 = v0_canon.
                    let b1 = (((v1_canon as u128) * (zp[best_k] as u128)) % (p as u128)) as u64;
                    let b0 = v0_canon;
                    let neg_b1 = if b1 == 0 { 0 } else { p - b1 };
                    let neg_b0 = if b0 == 0 { 0 } else { p - b0 };
                    let (rep_v1, rep_v0, sign_flip) =
                        if b1 < neg_b1 || (b1 == neg_b1 && b0 <= neg_b0) {
                            (b1, b0, false)
                        } else {
                            (neg_b1, neg_b0, true)
                        };
                    let rep = PrimePlace::Deg2 {
                        q1: best_pair.0,
                        q0: best_pair.1,
                        v1_canon: rep_v1,
                        v0_canon: rep_v0,
                    };
                    let col = *self.col_map.entry(rep).or_insert_with(|| {
                        let id = self.next_col;
                        self.next_col += 1;
                        id
                    });
                    let mut weight = self.mod_r.mul(base_c, lp[best_k]);
                    if sign_flip {
                        weight = self.mod_r.neg(weight);
                    }
                    return Some((col, weight));
                }
                PrimePlace::Deg3 { .. } => {}
            }
        }
        let col = *self.col_map.entry(place.clone()).or_insert_with(|| {
            let id = self.next_col;
            self.next_col += 1;
            id
        });
        Some((col, base_c))
    }

    fn encode_terms(&mut self, terms: &[(PrimePlace, i64)]) -> Vec<(usize, U256)> {
        let mut merged: BTreeMap<usize, U256> = BTreeMap::new();
        for (place, mult) in terms {
            if let Some((col, w)) = self.map_place(place, *mult) {
                let entry = merged.entry(col).or_insert(U256::ZERO);
                *entry = self.mod_r.add(*entry, w);
            }
        }
        merged.into_iter().filter(|&(_, v)| !v.is_zero()).collect()
    }
}

/// Walk-based Index Calculus (`BaselineIcB1`, `LeadL1Quad2Lp`, `LeadL1EngeGaudryB2`)
/// using 32-step precomputed pseudo-random Jacobian walk + Frobenius splitting + Implicit 2-Core Wiedemann.
#[allow(clippy::too_many_arguments)]
fn solve_walk_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    mode: SplitMode,
    config: &SolverConfig,
    seed: u64,
    mut ops: OpCounter,
) -> Result<SolveReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x1C09_2026_1205);
    let ops_start_rel = ops;

    // 32 pseudo-random walk increments R_j = [a_j] D_1 + [b_j] D_2.
    let mut step_a = Vec::with_capacity(32);
    let mut step_b = Vec::with_capacity(32);
    let mut step_div = Vec::with_capacity(32);
    for _ in 0..32 {
        let a = rng.next_nonzero_mod_r(&r);
        let b = rng.next_nonzero_mod_r(&r);
        let da = curve.scalar_mul(&a, d1, &mut ops);
        let db = curve.scalar_mul(&b, d2, &mut ops);
        step_div.push(curve.add(&da, &db, &mut ops));
        step_a.push(a);
        step_b.push(b);
    }

    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_div = {
        let da = curve.scalar_mul(&cur_a, d1, &mut ops);
        let db = curve.scalar_mul(&cur_b, d2, &mut ops);
        curve.add(&da, &db, &mut ops)
    };

    let mut mapper = ColumnMapper::new(curve.fp.p, mod_r, None, None);
    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut trials = 0u64;
    let mut last_solve_at = 0usize;

    let mut ops_la_accum = OpCounter::default();

    while trials < config.max_trials {
        trials += 1;
        let idx = (cur_div.u.coeff(0) ^ cur_div.v.coeff(0)) as usize & 31;
        cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);

        if cur_div.u.deg() <= 0 {
            continue;
        }
        if let Some(decomp) = split_divisor(curve, &cur_div, mode, &mut rng, &mut ops) {
            // Divisor identity: [cur_a] D_1 + [cur_b] D_2 == sum(c_j P_j) => (-cur_a) D_1 + (-cur_b) D_2 + sum(c_j P_j) == 0.
            let encoded = mapper.encode_terms(&decomp.terms);
            relations.push(SparseRelation {
                alpha: mod_r.neg(cur_a),
                beta: mod_r.neg(cur_b),
                terms: encoded,
            });

            // Periodically test 2-core rank & solve once 2-core excess >= target_extra_rows!
            let est_ready = relations.len() >= last_solve_at + 12
                && estimate_2core_excess(&relations) >= config.target_extra_rows as isize;
            if est_ready {
                last_solve_at = relations.len();
                let before_la = ops;
                if let Some(sol) =
                    solve_implicit_2core_wiedemann(&relations, &mod_r, &mut rng, &mut ops)
                {
                    ops_la_accum.add_assign(&ops.delta_since(&before_la));
                    let before_ver = ops;
                    let verify_div = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                    let ops_ver = ops.delta_since(&before_ver);
                    if verify_div == *d2 {
                        let total_rel = ops.delta_since(&ops_start_rel);
                        let ops_rel_accum = OpCounter {
                            fmul: total_rel.fmul - ops_la_accum.fmul - ops_ver.fmul,
                            fsqr: total_rel.fsqr - ops_la_accum.fsqr - ops_ver.fsqr,
                            fadd: total_rel.fadd - ops_la_accum.fadd - ops_ver.fadd,
                            finv: total_rel.finv - ops_la_accum.finv - ops_ver.finv,
                            jacobian_ops: total_rel.jacobian_ops
                                - ops_la_accum.jacobian_ops
                                - ops_ver.jacobian_ops,
                            la_mul: 0,
                            la_add: 0,
                            la_inv: 0,
                        };
                        return Ok(SolveReceipt {
                            arm: config.arm,
                            d_hat: sol.d_hat,
                            verified: true,
                            trials,
                            relations_collected: relations.len(),
                            active_rows: sol.active_rows,
                            active_cols: sol.active_cols,
                            active_nnz: sol.active_nnz,
                            ops_total: ops,
                            ops_relation: ops_rel_accum,
                            ops_la: ops_la_accum,
                            ops_descent: OpCounter::default(),
                            ops_verify: ops_ver,
                            orbit_compression_factor: 1,
                        });
                    }
                } else {
                    ops_la_accum.add_assign(&ops.delta_since(&before_la));
                }
            }
        }
    }

    // Final solve attempt before declaring budget exhaustion.
    if !relations.is_empty() {
        let before_la = ops;
        if let Some(sol) = solve_implicit_2core_wiedemann(&relations, &mod_r, &mut rng, &mut ops) {
            ops_la_accum.add_assign(&ops.delta_since(&before_la));
            let before_ver = ops;
            let verify_div = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
            let ops_ver = ops.delta_since(&before_ver);
            if verify_div == *d2 {
                return Ok(SolveReceipt {
                    arm: config.arm,
                    d_hat: sol.d_hat,
                    verified: true,
                    trials,
                    relations_collected: relations.len(),
                    active_rows: sol.active_rows,
                    active_cols: sol.active_cols,
                    active_nnz: sol.active_nnz,
                    ops_total: ops,
                    ops_relation: ops.delta_since(&ops_start_rel),
                    ops_la: ops_la_accum,
                    ops_descent: OpCounter::default(),
                    ops_verify: ops_ver,
                    orbit_compression_factor: 1,
                });
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// Lead G9-L2 (`use_zeta_folding = false`) & Lead G9-L4 (`use_zeta_folding = true`):
/// Degree-10 Function-Pencil Sieve over 9-point smooth hubs (zero Cantor group ops during relation
/// harvesting!) + Collision-Pencil Target Splitter (`m >= 2` dropping target residual `10 -> <= 8`)
/// + optional `Zeta_{19}` Automorphism-Equivariant Folding (`19x` orbit compression)
/// + Implicit 2-Core Unmaterialized Sparse Wiedemann!
#[allow(clippy::too_many_arguments)]
fn solve_pencil_sieve_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    use_zeta_folding: bool,
    config: &SolverConfig,
    seed: u64,
    mut ops: OpCounter,
) -> Result<SolveReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x51E0_0009 ^ if use_zeta_folding { 0x1919 } else { 0 });
    let ops_start_rel = ops;

    let lambda = if use_zeta_folding {
        find_zeta19_eigenvalue(curve, d1, &mod_r, &mut ops)
    } else {
        None
    };
    let fold_active = use_zeta_folding && lambda.is_some();
    let orbit_compression_factor = if fold_active { 19 } else { 1 };
    let mut mapper = ColumnMapper::new(
        curve.fp.p,
        mod_r,
        if fold_active { curve.zeta19 } else { None },
        lambda,
    );

    let fb = curve.factor_base_deg1(&mut ops);
    // Use 9-tuple smooth hubs when plenty of FB points remain outside the hub (`fb.len() >= 24`, e.g. p >= 47, 191, 229);
    // for smaller primes (`p in {19, 23, 29, 37}`), sieve R_t(x) over cheap r-adding walk hubs so ALL `2*|FB|` signed
    // points enter the collision buckets (`m >= 2 => residual deg <= 8`, `m == 1 => residual deg 9`), never wasting
    // trials on degree-10 (`m == 0`) residuals!
    let can_use_fb_tuples = fb.len() >= 24;

    // Pre-register degree-1 FB columns so dense FB columns have compact IDs.
    for &(x, y_canon) in &fb {
        mapper.map_place(&PrimePlace::Deg1 { x, y_canon }, 1);
    }

    // Use B=2 quadratic splitting on degree-(10-m) pencil residuals (`m >= 1` always => deg <= 9; `m >= 2` => deg <= 8!).
    let split_mode = SplitMode::EngeGaudryB2;
    let avail_fb = if can_use_fb_tuples {
        fb.len().saturating_sub(9)
    } else {
        fb.len()
    };
    let min_hits_hub = if avail_fb * 2 >= curve.fp.p as usize {
        2usize
    } else {
        1usize
    };
    let min_hits_target = if fb.len() * 2 >= curve.fp.p as usize {
        2usize
    } else {
        1usize
    };

    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut target_rows_found = 0usize;
    let mut trials = 0u64;
    let mut ops_descent = OpCounter::default();
    let mut ops_la = OpCounter::default();
    let mut last_solve_rels = 0usize;

    // Phase 1: Harvest 4 independent target-bridging relations FIRST via the Collision-Pencil Target Splitter!
    // Each W = [alpha] D_1 + [beta] D_2 sieves R_t(x) across FB and tests highest-collision buckets (`m >= 2 => deg <= 8`).
    let before_descent = ops;
    let mut target_walk_steps = 0usize;
    while target_rows_found < 4 && trials < config.max_trials && target_walk_steps < 400 {
        target_walk_steps += 1;
        let alpha = rng.next_nonzero_mod_r(&r);
        let beta = if target_rows_found == 0 {
            U256::ZERO // first bridge pins scale of FB relative to D_1
        } else {
            rng.next_nonzero_mod_r(&r)
        };
        let da = curve.scalar_mul(&alpha, d1, &mut ops);
        let w_div = if beta.is_zero() {
            da
        } else {
            let db = curve.scalar_mul(&beta, d2, &mut ops);
            curve.add(&da, &db, &mut ops)
        };
        if w_div.u.deg() == 9 {
            let found = sieve_pencil_for_divisor(
                curve,
                &fb,
                &w_div,
                min_hits_target,
                24,
                2,
                split_mode,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            for prels in found {
                let encoded = mapper.encode_terms(&prels.r_t_terms);
                relations.push(SparseRelation {
                    alpha,
                    beta,
                    terms: encoded,
                });
                target_rows_found += 1;
                if target_rows_found >= 4 {
                    break;
                }
            }
        } else if w_div.u.deg() > 0 {
            trials += 1;
            if let Some(decomp) = split_divisor(curve, &w_div, split_mode, &mut rng, &mut ops) {
                let encoded = mapper.encode_terms(&decomp.terms);
                relations.push(SparseRelation {
                    alpha: mod_r.neg(alpha),
                    beta: mod_r.neg(beta),
                    terms: encoded,
                });
                target_rows_found += 1;
            }
        }
    }
    ops_descent.add_assign(&ops.delta_since(&before_descent));

    // Phase 2: Zero-group-op Degree-10 Function-Pencil Sieve!
    // When |FB| >= 10, uses 9-tuple smooth hubs (0 Cantor ops) + 10-tuple single-step Cantor reductions;
    // when |FB| < 10 (tiny primes like p = 19), sieves R_t(x) over cheap r-adding walk hubs!
    let mut walk_step_a = Vec::new();
    let mut walk_step_b = Vec::new();
    let mut walk_step_d = Vec::new();
    let mut walk_a = U256::ONE;
    let mut walk_b = U256::ZERO;
    let mut walk_d = d1.clone();
    if !can_use_fb_tuples {
        for _ in 0..16 {
            let a = rng.next_nonzero_mod_r(&r);
            let b = rng.next_nonzero_mod_r(&r);
            let da = curve.scalar_mul(&a, d1, &mut ops);
            let db = curve.scalar_mul(&b, d2, &mut ops);
            walk_step_d.push(curve.add(&da, &db, &mut ops));
            walk_step_a.push(a);
            walk_step_b.push(b);
        }
        walk_a = rng.next_nonzero_mod_r(&r);
        walk_b = rng.next_nonzero_mod_r(&r);
        let da = curve.scalar_mul(&walk_a, d1, &mut ops);
        let db = curve.scalar_mul(&walk_b, d2, &mut ops);
        walk_d = curve.add(&da, &db, &mut ops);
    }

    let mut hub_idx = 0usize;
    let mut used_indices = vec![false; fb.len()];
    let mut choices = Vec::with_capacity(10);

    while trials < config.max_trials {
        hub_idx += 1;
        if can_use_fb_tuples {
            choices.clear();
            used_indices.fill(false);
            let tuple_len = if hub_idx.is_multiple_of(16) { 10 } else { 9 };
            while choices.len() < tuple_len {
                let idx = (rng.next_u64() as usize) % fb.len();
                if !used_indices[idx] {
                    used_indices[idx] = true;
                    let sign = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                    choices.push((idx, sign));
                }
            }

            if tuple_len == 10 {
                // Enge-Gaudry 10-tuple smooth-input single-step Cantor reduction!
                trials += 1;
                let red = reduce_10tuple_single_step(curve, &fb, &choices, &mut ops);
                if red.u.deg() > 0 {
                    if let Some(decomp) = split_divisor(curve, &red, split_mode, &mut rng, &mut ops)
                    {
                        let mut combined: Vec<(PrimePlace, i64)> =
                            Vec::with_capacity(10 + decomp.terms.len());
                        for &(idx, sign) in &choices {
                            combined.push((
                                PrimePlace::Deg1 {
                                    x: fb[idx].0,
                                    y_canon: fb[idx].1,
                                },
                                sign,
                            ));
                        }
                        for (pl, c) in decomp.terms {
                            combined.push((pl, -c));
                        }
                        let encoded = mapper.encode_terms(&combined);
                        if !encoded.is_empty() {
                            relations.push(SparseRelation {
                                alpha: U256::ZERO,
                                beta: U256::ZERO,
                                terms: encoded,
                            });
                        }
                    }
                }
            } else {
                // 9-tuple smooth hub + Degree-10 Function-Pencil Sieve (0 group ops!).
                let hub = build_9tuple_hub(curve, &fb, &choices, &mut ops);
                let pencil_hits = sieve_pencil_for_divisor(
                    curve,
                    &fb,
                    &hub,
                    min_hits_hub,
                    28,
                    8,
                    split_mode,
                    &mut rng,
                    &mut trials,
                    &mut ops,
                );
                for prels in pencil_hits {
                    let mut combined: Vec<(PrimePlace, i64)> =
                        Vec::with_capacity(9 + prels.r_t_terms.len());
                    for &(idx, sign) in &choices {
                        combined.push((
                            PrimePlace::Deg1 {
                                x: fb[idx].0,
                                y_canon: fb[idx].1,
                            },
                            sign,
                        ));
                    }
                    combined.extend(prels.r_t_terms);
                    let encoded = mapper.encode_terms(&combined);
                    if !encoded.is_empty() {
                        relations.push(SparseRelation {
                            alpha: U256::ZERO,
                            beta: U256::ZERO,
                            terms: encoded,
                        });
                    }
                }
            }
        } else {
            // Walk-hub Collision-Pencil Sieve (`p <= 37`): 1 walk step spawns up to `2*|FB|` degree <= 9
            // (and `m >= 2` degree <= 8) candidates via 1 batched field inversion!
            let j = (walk_d.u.coeff(0) ^ walk_d.v.coeff(0)) as usize & 15;
            walk_d = curve.add(&walk_d, &walk_step_d[j], &mut ops);
            walk_a = mod_r.add(walk_a, walk_step_a[j]);
            walk_b = mod_r.add(walk_b, walk_step_b[j]);
            if walk_d.u.deg() == 9 {
                let pencil_hits = sieve_pencil_for_divisor(
                    curve,
                    &fb,
                    &walk_d,
                    min_hits_hub,
                    16,
                    4,
                    split_mode,
                    &mut rng,
                    &mut trials,
                    &mut ops,
                );
                for prels in pencil_hits {
                    let encoded = mapper.encode_terms(&prels.r_t_terms);
                    if !encoded.is_empty() {
                        relations.push(SparseRelation {
                            alpha: walk_a,
                            beta: walk_b,
                            terms: encoded,
                        });
                        target_rows_found += 1;
                    }
                }
            }
        }

        // Attempt Implicit 2-Core Sparse Wiedemann whenever excess crosses threshold!
        let min_step = if fold_active { 16 } else { 20 };
        if target_rows_found >= 2
            && relations.len() >= last_solve_rels + min_step
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve_rels = relations.len();
            let before_la = ops;
            if let Some(sol) =
                solve_implicit_2core_wiedemann(&relations, &mod_r, &mut rng, &mut ops)
            {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let verify_div = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if verify_div == *d2 {
                    let span = ops.delta_since(&ops_start_rel);
                    let ops_rel = OpCounter {
                        fmul: span
                            .fmul
                            .saturating_sub(ops_la.fmul + ops_descent.fmul + ops_ver.fmul),
                        fsqr: span
                            .fsqr
                            .saturating_sub(ops_la.fsqr + ops_descent.fsqr + ops_ver.fsqr),
                        fadd: span
                            .fadd
                            .saturating_sub(ops_la.fadd + ops_descent.fadd + ops_ver.fadd),
                        finv: span
                            .finv
                            .saturating_sub(ops_la.finv + ops_descent.finv + ops_ver.finv),
                        jacobian_ops: span.jacobian_ops.saturating_sub(
                            ops_la.jacobian_ops + ops_descent.jacobian_ops + ops_ver.jacobian_ops,
                        ),
                        la_mul: 0,
                        la_add: 0,
                        la_inv: 0,
                    };
                    return Ok(SolveReceipt {
                        arm: config.arm,
                        d_hat: sol.d_hat,
                        verified: true,
                        trials,
                        relations_collected: relations.len(),
                        active_rows: sol.active_rows,
                        active_cols: sol.active_cols,
                        active_nnz: sol.active_nnz,
                        ops_total: ops,
                        ops_relation: ops_rel,
                        ops_la,
                        ops_descent,
                        ops_verify: ops_ver,
                        orbit_compression_factor,
                    });
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// Fast `O(nnz)` 2-core excess estimate `(active_rows - active_cols)` on the connected component of `col 0`.
fn estimate_2core_excess(relations: &[SparseRelation]) -> isize {
    let mut max_col = 0usize;
    let mut has_target = false;
    for rel in relations {
        if !rel.beta.is_zero() {
            has_target = true;
        }
        for &(c, _) in &rel.terms {
            max_col = max_col.max(c + 1);
        }
    }
    if !has_target {
        return -1000;
    }
    let n_cols = max_col + 1;
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    let mut col_deg = vec![0usize; n_cols];
    let mut active_row = vec![true; relations.len()];

    for (ri, rel) in relations.iter().enumerate() {
        if !rel.beta.is_zero() {
            col_inc[0].push(ri);
            col_deg[0] += 1;
        }
        for &(c, _) in &rel.terms {
            let col = c + 1;
            col_inc[col].push(ri);
            col_deg[col] += 1;
        }
    }

    let mut q = std::collections::VecDeque::new();
    for (c, &d) in col_deg.iter().enumerate().skip(1) {
        if d == 1 {
            q.push_back(c);
        }
    }
    while let Some(c) = q.pop_front() {
        if c == 0 || col_deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_inc[c].iter().find(|&&r_i| active_row[r_i]) else {
            col_deg[c] = 0;
            continue;
        };
        active_row[ri] = false;
        if !relations[ri].beta.is_zero() {
            col_deg[0] = col_deg[0].saturating_sub(1);
        }
        for &(c2, _) in &relations[ri].terms {
            let col = c2 + 1;
            col_deg[col] = col_deg[col].saturating_sub(1);
            if col >= 1 && col_deg[col] == 1 {
                q.push_back(col);
            }
        }
    }
    if col_deg[0] == 0 {
        return -1000;
    }
    let mut vis_c = vec![false; n_cols];
    let mut vis_r = vec![false; relations.len()];
    let mut bfs = std::collections::VecDeque::new();
    vis_c[0] = true;
    bfs.push_back(0usize);
    let mut comp_cols = 0isize;
    let mut comp_rows = 0isize;
    while let Some(c) = bfs.pop_front() {
        comp_cols += 1;
        for &ri in &col_inc[c] {
            if active_row[ri] && !vis_r[ri] {
                vis_r[ri] = true;
                comp_rows += 1;
                if !relations[ri].beta.is_zero() && !vis_c[0] {
                    vis_c[0] = true;
                    bfs.push_back(0);
                }
                for &(c2, _) in &relations[ri].terms {
                    let col = c2 + 1;
                    if !vis_c[col] {
                        vis_c[col] = true;
                        bfs.push_back(col);
                    }
                }
            }
        }
    }
    comp_rows - comp_cols
}

/// Separate reference baseline: Distinguished-Point Negation (+ optional `Zeta_{19}` Automorphism)
/// Pollard rho on `Jac(C_9)(F_p)` for matched small-subgroup calibration and large-subgroup budget comparison.
fn solve_rho(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    config: &SolverConfig,
    seed: u64,
    mut ops: OpCounter,
) -> Result<SolveReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x2409_55AA);
    let ops_start = ops;

    let zeta_lam = if config.use_zeta_in_rho {
        find_zeta19_eigenvalue(curve, d1, &mod_r, &mut ops)
    } else {
        None
    };
    let orbit_factor = if zeta_lam.is_some() { 38 } else { 2 };
    let mut lam_pows = [U256::ONE; 19];
    if let Some(lam) = zeta_lam {
        for k in 1..19 {
            lam_pows[k] = mod_r.mul(lam_pows[k - 1], lam);
        }
    }

    // 32 r-adding walk jumps.
    let mut jump_a = Vec::with_capacity(32);
    let mut jump_b = Vec::with_capacity(32);
    let mut jump_d = Vec::with_capacity(32);
    for _ in 0..32 {
        let a = rng.next_nonzero_mod_r(&r);
        let b = rng.next_nonzero_mod_r(&r);
        let da = curve.scalar_mul(&a, d1, &mut ops);
        let db = curve.scalar_mul(&b, d2, &mut ops);
        jump_d.push(curve.add(&da, &db, &mut ops));
        jump_a.push(a);
        jump_b.push(b);
    }

    // Distinguished-point mask tuned to subgroup bit size (1 in 2^dp_bits).
    let r_bits = r.bits();
    let dp_bits = (r_bits / 4).clamp(2, 12);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut table: HashMap<Div9, (U256, U256)> = HashMap::new();
    let mut trials = 0u64;

    while trials < config.max_trials {
        let mut a = rng.next_nonzero_mod_r(&r);
        let mut b = rng.next_nonzero_mod_r(&r);
        let mut cur = {
            let da = curve.scalar_mul(&a, d1, &mut ops);
            let db = curve.scalar_mul(&b, d2, &mut ops);
            curve.add(&da, &db, &mut ops)
        };
        let trail_cap = (1u64 << (dp_bits + 4)).min(config.max_trials - trials);
        for _ in 0..trail_cap {
            trials += 1;
            // Canonicalize modulo negation (and optional zeta_19 orbit) for fair automorphism-reduced rho!
            let (canon, c_a, c_b) = canonicalize_rho_state(
                curve,
                &cur,
                a,
                b,
                zeta_lam.is_some(),
                &lam_pows,
                &mod_r,
                &mut ops,
            );
            let h = hash_div_fast(&canon);
            if (h & dp_mask) == 0 {
                if let Some(&(oa, ob)) = table.get(&canon) {
                    let db = mod_r.sub(c_b, ob);
                    if !db.is_zero() {
                        if let Some(inv_db) = mod_r.inv(db) {
                            let da = mod_r.sub(oa, c_a);
                            let d_hat = mod_r.mul(da, inv_db);
                            let before_ver = ops;
                            let check = curve.scalar_mul(&d_hat, d1, &mut ops);
                            let ops_ver = ops.delta_since(&before_ver);
                            if check == *d2 {
                                return Ok(SolveReceipt {
                                    arm: SolverArm::BaselineRho,
                                    d_hat,
                                    verified: true,
                                    trials,
                                    relations_collected: table.len(),
                                    active_rows: 0,
                                    active_cols: 0,
                                    active_nnz: 0,
                                    ops_total: ops,
                                    ops_relation: ops.delta_since(&ops_start),
                                    ops_la: OpCounter::default(),
                                    ops_descent: OpCounter::default(),
                                    ops_verify: ops_ver,
                                    orbit_compression_factor: orbit_factor,
                                });
                            }
                        }
                    }
                    break;
                } else {
                    table.insert(canon.clone(), (c_a, c_b));
                }
            }
            let j_idx = (h >> 12) as usize & 31;
            cur = curve.add(&canon, &jump_d[j_idx], &mut ops);
            a = mod_r.add(c_a, jump_a[j_idx]);
            b = mod_r.add(c_b, jump_b[j_idx]);
            if trials >= config.max_trials {
                break;
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: table.len(),
        ops,
    })
}

#[allow(clippy::too_many_arguments)]
fn canonicalize_rho_state(
    curve: &HypCurve9,
    d: &Div9,
    a: U256,
    b: U256,
    use_zeta: bool,
    lam_pows: &[U256; 19],
    mod_r: &ModR,
    ops: &mut OpCounter,
) -> (Div9, U256, U256) {
    let p = curve.fp.p;
    let mut best_div = d.clone();
    let mut best_a = a;
    let mut best_b = b;

    // Negation canonicalization: choose v with smaller top coeff vs -v.
    let neg_d = curve.neg(d, ops);
    if cmp_div(&neg_d, &best_div) == std::cmp::Ordering::Less {
        best_div = neg_d;
        best_a = mod_r.neg(a);
        best_b = mod_r.neg(b);
    }

    if use_zeta && curve.zeta19.is_some() {
        let mut cur_z = d.clone();
        for &lk in lam_pows.iter().skip(1) {
            cur_z = curve.apply_zeta(&cur_z, 1, ops);
            let za = mod_r.mul(a, lk);
            let zb = mod_r.mul(b, lk);
            if cmp_div(&cur_z, &best_div) == std::cmp::Ordering::Less {
                best_div = cur_z.clone();
                best_a = za;
                best_b = zb;
            }
            let neg_z = curve.neg(&cur_z, ops);
            if cmp_div(&neg_z, &best_div) == std::cmp::Ordering::Less {
                best_div = neg_z;
                best_a = mod_r.neg(za);
                best_b = mod_r.neg(zb);
            }
        }
    }
    let _ = p;
    (best_div, best_a, best_b)
}

fn cmp_div(a: &Div9, b: &Div9) -> std::cmp::Ordering {
    a.u.c.cmp(&b.u.c).then_with(|| a.v.c.cmp(&b.v.c))
}

fn hash_div_fast(d: &Div9) -> u64 {
    let mut h = 0xCBF2_9CE4_8422_2325u64;
    for &c in &d.u.c {
        h ^= c;
        h = h.wrapping_mul(0x100_0000_01B3);
    }
    for &c in &d.v.c {
        h ^= c.wrapping_add(0x9E37_79B9_7F4A_7C15);
        h = h.wrapping_mul(0x100_0000_01B3);
    }
    h ^ (h >> 33)
}
