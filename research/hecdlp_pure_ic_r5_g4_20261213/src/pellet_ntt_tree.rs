//! **Lead R4-L1**: Pellet-Stickelberger Discriminant-Parity & Division-Free Subresultant Early-Abort
//! Oracle (`R4-L1a`) + Scaled 2-Prime / 3-Prime NTT & Harvey Half-Length Cyclic Newton-Reciprocal
//! Remainder Tree (`R4-L1b`) up to `|B| in {1024, 2048, 4096}` and `M in {256, 512, 1024}`.
//!
//! ### `R4-L1a`: Pellet-Stickelberger (`1878 / 1897`) + Addition-Chain Frobenius + Montgomery Batch `inv`
//! - Uses division-free subresultant discriminant `subresultant_disc_monic(u, fp, ops)` (`0 finv`) paired
//!   with zero-`fmul` binary quadratic-reciprocity integer Jacobi symbol `jacobi_symbol_u64(disc, p)`:
//!   - **`deg u = 2`**: `(disc(u) | p) == +1` decides complete splitting outright with **`0` Frobenius powers**.
//!   - **`deg u = 3, 4`**: `(disc(u) | p) != +1` rejects **`~50%`** of uniform random polynomials before
//!     computing a single Frobenius `x^p mod u` power (`0 finv`, `0` Jacobi `fmul`s).
//! - Survivors evaluate `x^p mod u` via fixed-`p` top-monomial addition-chain Frobenius
//!   (`ModU4::pow_x_frobenius_addition_chain`), saving the top 2 polynomial squarings on every quartic.
//! - Non-monic polynomial batches normalize leading coefficients in one Montgomery simultaneous
//!   inversion (`fp.batch_inv`: `1 finv + 3*(M-1) fmul` instead of `M` inversions).
//!
//! ### `R4-L1b`: Scaled 2-Prime / 3-Prime NTT + Harvey Half-Length Cyclic (`2s`) Newton Reciprocal
//! - Supports both **2-prime NTT** (`P_1 = 998244353`, `P_2 = 1004535809`, modulus `~1.003 * 10^{18}`)
//!   and **3-prime NTT** (`P_1, P_2, P_3 = 469762049`, modulus `~4.711 * 10^{26}`) with exact `u128`/`U256`
//!   mixed-radix Garner CRT and strict `1 mul = 1 fmul` auxiliary-prime operation accounting.
//! - Upgrades Round-3's `4s`-padded Newton reciprocal to **Harvey's half-length cyclic `2s` Newton
//!   reciprocal** (`(f_pref * g_s) mod (x^{2s} - 1)` leaves indices `s..2s-1` untouched because
//!   `[x^0..x^{s-1}](f_pref * g_s) = (1, 0, ..., 0)` and `deg(f_pref * g_s) <= 3s - 2`), halving all
//!   Newton-reciprocal NTT lengths across `|B| in {1024, 2048, 4096}` and `M in {256, 512, 1024}`!

use crate::curve::{Curve4, GENUS};
use crate::field::{inv_mod_u64, jacobi_symbol_u64, FieldTables, Fp, OpCounter, Rng64, U256};
use crate::odd_sieve_zerowalk::FactorBase;
use crate::poly::{
    canonicalize_irreducible_quad_divisor, disc_character, solve_square_disc_cubic_zero_cz,
    split_ferrari_and_quad1lp, split_ferrari_zero_cz, split_monic_quadratic,
    subresultant_disc_monic, ModU4, Poly, PolyVec, SplitOutcome,
};

/// Auxiliary NTT primes (all have primitive root `g = 3`):
/// - `P_1 = 998244353 = 119 * 2^{23} + 1`
/// - `P_2 = 1004535809 = 479 * 2^{21} + 1`
/// - `P_3 = 469762049 = 7 * 2^{26} + 1`
pub const NTT_P1: u64 = 998_244_353;
pub const NTT_P2: u64 = 1_004_535_809;
pub const NTT_P3: u64 = 469_762_049;
pub const NTT_PRIM_ROOT: u64 = 3;

pub const NTT_POLY_MUL_THRESHOLD_R3: usize = 128;
pub const NTT_DIV_REM_THRESHOLD_R3: usize = 128;
pub const NTT_POLY_MUL_THRESHOLD_R4: usize = 96;
pub const NTT_DIV_REM_THRESHOLD_R4: usize = 96;

#[inline]
fn add_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn sub_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mul_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_ntt_counted(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_ntt(res, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_ntt(base, base, m, ops);
        }
    }
    res
}

/// **Lead R4-L1a**: Division-free subresultant `disc(u)` (`0 finv`) + zero-`fmul` integer Jacobi
/// symbol `(disc(u) | p)` Pellet-Stickelberger prefilter + fixed-`p` addition-chain Frobenius
/// `x^p mod u` splitting oracle for monic `u(x)` (`deg u <= 4`).
pub fn split_pellet_addition_chain_monic(
    tables: &FieldTables,
    u: &Poly,
    v_opt: Option<&Poly>,
    allow_quad_1lp: bool,
    ops: &mut OpCounter,
) -> SplitOutcome {
    let fp = &tables.fp;
    match u.deg() {
        0 => SplitOutcome::LinearRoots(Vec::new()),
        1 => SplitOutcome::LinearRoots(vec![fp.neg(u.c[0], ops)]),
        2 => {
            // Pellet-Stickelberger on deg 2: (disc(u) | p) == +1 decides complete splitting with 0 Frobenius powers!
            let disc = subresultant_disc_monic(u, fp, ops);
            if jacobi_symbol_u64(disc, fp.p) != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            let s = u64::from(tables.sqrt[disc as usize]);
            let nb = fp.neg(u.c[1], ops);
            let mut roots = vec![
                fp.mul(fp.add(nb, s, ops), fp.inv2, ops),
                fp.mul(fp.sub(nb, s, ops), fp.inv2, ops),
            ];
            roots.sort_unstable();
            SplitOutcome::LinearRoots(roots)
        }
        3 => {
            // Pellet-Stickelberger on deg 3: rejects ~50% ((1,2) and repeated-root) before Frobenius!
            let disc = subresultant_disc_monic(u, fp, ops);
            if jacobi_symbol_u64(disc, fp.p) != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            // Distinguish (1,1,1) (1/6) from (3) (1/3) via fixed-p addition-chain Frobenius x^p == x mod u:
            let ctx = ModU4::new(*fp, u);
            let xp = ctx.pow_x_frobenius_addition_chain(fp.p, ops);
            if xp[0] != 0 || xp[1] != 1 || xp[2] != 0 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            match solve_square_disc_cubic_zero_cz(tables, u.c[2], u.c[1], u.c[0], disc, ops) {
                Some(mut r3) => {
                    r3.sort_unstable();
                    SplitOutcome::LinearRoots(r3.to_vec())
                }
                None => SplitOutcome::Rejected {
                    prefilter_rejected: false,
                },
            }
        }
        4 => {
            let disc = subresultant_disc_monic(u, fp, ops);
            let jac = jacobi_symbol_u64(disc, fp.p);
            if jac == 0 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            if jac == -1 {
                if !allow_quad_1lp {
                    // Rejects 50% of uniform random quartics ((1,1,2) + (4)) with 0 Frobenius powers!
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                }
                let Some(v) = v_opt else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                };
                let ctx = ModU4::new(*fp, u);
                let xp = ctx.pow_x_frobenius_addition_chain(fp.p, ops);
                let mut h_minus_x = ctx.res_to_poly(&xp);
                if h_minus_x.n < 2 {
                    h_minus_x.n = 2;
                }
                h_minus_x.c[1] = fp.sub(h_minus_x.c[1], 1, ops);
                h_minus_x.trim();
                if h_minus_x.is_zero() {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                }
                let g1 = u.gcd_monic(&h_minus_x, fp, ops);
                if g1.deg() != 2 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                }
                let Some(mut lin_roots) = split_monic_quadratic(tables, g1.c[1], g1.c[0], ops)
                else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                };
                lin_roots.sort_unstable();
                let q1 = fp.sub(u.c[3], g1.c[1], ops);
                let q0 = fp.sub(fp.sub(u.c[2], g1.c[0], ops), fp.mul(g1.c[1], q1, ops), ops);
                let Some((quad_v_can, quad_sign)) =
                    canonicalize_irreducible_quad_divisor(tables, q0, q1, v, ops)
                else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                };
                return SplitOutcome::Quad1Lp {
                    linear_roots: lin_roots,
                    quad_u: [q0, q1],
                    quad_v_can,
                    quad_sign,
                };
            }
            // jac == +1: distinguish (1,1,1,1) (1/24) from (1,3) (8/24) and (2,2) (3/24) via
            // fixed-p addition-chain x^p == x mod u before entering radical root extraction!
            let ctx = ModU4::new(*fp, u);
            let xp = ctx.pow_x_frobenius_addition_chain(fp.p, ops);
            if xp[0] != 0 || xp[1] != 1 || xp[2] != 0 || xp[3] != 0 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            split_ferrari_zero_cz(tables, u, ops)
        }
        _ => SplitOutcome::Rejected {
            prefilter_rejected: false,
        },
    }
}

/// **Lead R4-L1a**: Batch non-monic polynomial complete-splitting classifier (`deg in 2..=4`) using
/// ONE Montgomery simultaneous batch inversion (`fp.batch_inv`) to normalize all leading coefficients,
/// followed by division-free subresultant Pellet-Stickelberger Jacobi prefiltering and fixed-`p`
/// addition-chain Frobenius `x^p mod u`.
pub fn classify_batch_pellet_addchain_montgomery(
    tables: &FieldTables,
    polys: &[Poly],
    ops: &mut OpCounter,
) -> (Vec<SplitOutcome>, usize) {
    let fp = &tables.fp;
    let m = polys.len();
    let mut non_monic_idx = Vec::with_capacity(m);
    let mut leads = Vec::with_capacity(m);
    for (idx, poly) in polys.iter().enumerate() {
        if !poly.is_zero() && poly.lead() != 1 {
            non_monic_idx.push(idx);
            leads.push(poly.lead());
        }
    }
    let mut inv_leads = vec![0u64; leads.len()];
    if !leads.is_empty() {
        fp.batch_inv(&leads, &mut inv_leads, ops);
    }

    let mut monic_polys: Vec<Poly> = polys.to_vec();
    for (k, &idx) in non_monic_idx.iter().enumerate() {
        let inv_l = inv_leads[k];
        let d = monic_polys[idx].deg();
        for c in monic_polys[idx].c.iter_mut().take(d) {
            *c = fp.mul(*c, inv_l, ops);
        }
        monic_polys[idx].c[d] = 1;
    }

    let mut prefilter_rejections = 0usize;
    let mut out = Vec::with_capacity(m);
    for u in &monic_polys {
        if u.is_zero() {
            out.push(SplitOutcome::Rejected {
                prefilter_rejected: true,
            });
            prefilter_rejections += 1;
            continue;
        }
        let dec = split_pellet_addition_chain_monic(tables, u, None, false, ops);
        if matches!(
            dec,
            SplitOutcome::Rejected {
                prefilter_rejected: true
            }
        ) {
            prefilter_rejections += 1;
        }
        out.push(dec);
    }
    (out, prefilter_rejections)
}

#[derive(Clone, Debug)]
pub struct PelletAddChainBenchRow {
    pub p: u64,
    pub deg: usize,
    pub candidates: usize,
    pub pellet_prefilter_rejected: usize,
    pub pellet_prefilter_reject_pct: f64,
    pub completely_split_hits: usize,
    pub exact_100pct_parity_vs_frozen: bool,
    pub r4_pellet_addchain_fpm_per_cand: f64,
    pub r4_pellet_finv_total: u64,
    pub frozen_r1_pellet_cz_fpm_per_cand: f64,
    pub frozen_r1_finv_total: u64,
    pub speedup_vs_frozen_pellet_cz: f64,
}

/// Benchmark **Lead R4-L1a** (`PelletAdditionChainOracle` + Montgomery batch `inv`) against
/// `Frozen-R1-Pellet-Frobenius-CZ` (`make_monic` + `disc_character` PRS + binary `pow_x_plus` + CZ)
/// across genuinely uniform random non-monic degree-`d` (`d in {2, 3, 4}`) polynomials over `F_p`,
/// verifying `~50%` Pellet rejection (`100%` zero-Frobenius decision at `d = 2`) and `100%` parity.
pub fn benchmark_pellet_addchain_oracle(
    p: u64,
    deg: usize,
    num_candidates: usize,
    seed: u64,
) -> PelletAddChainBenchRow {
    assert!((2..=4).contains(&deg));
    let mut setup_ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut setup_ops);
    let mut rng = Rng64::new(seed ^ (p * 0x5045_4C4C) ^ ((deg as u64) * 0x9E37));

    // Sample genuinely uniform random non-monic polynomials of exact degree `deg` over `F_p`:
    let mut polys = Vec::with_capacity(num_candidates);
    for _ in 0..num_candidates {
        let mut c = [0u64; 5];
        for slot in c.iter_mut().take(deg) {
            *slot = rng.gen_range_u64(p);
        }
        c[deg] = 1 + rng.gen_range_u64(p - 1);
        polys.push(Poly::from_slice(&c[..=deg]));
    }

    // Arm A: Lead R4-L1a (Montgomery batch_inv + division-free subresultant disc + 0-fmul Jacobi + addition-chain x^p):
    let mut ops_r4 = OpCounter::default();
    let (dec_r4, pellet_rejected) =
        classify_batch_pellet_addchain_montgomery(&tables, &polys, &mut ops_r4);

    // Arm B: Frozen Round-1/3 Pellet PRS + binary Frobenius + CZ (`make_monic` per polynomial):
    let mut ops_frozen = OpCounter::default();
    let mut cz_rng = Rng64::new(seed ^ 0x435A_5245_4600_0001);
    let mut dec_frozen = Vec::with_capacity(num_candidates);
    for poly in &polys {
        let u = poly.make_monic(&tables.fp, &mut ops_frozen);
        let d_out =
            if u.deg() >= 2 && disc_character(&tables.fp, &u, &tables.chi, &mut ops_frozen) == 0 {
                SplitOutcome::Rejected {
                    prefilter_rejected: true,
                }
            } else {
                crate::poly::split_r1_pellet_cz(&tables, &u, &mut cz_rng, &mut ops_frozen)
            };
        dec_frozen.push(d_out);
    }

    // Verify 100% squarefree root-set parity:
    let mut split_hits = 0usize;
    let mut parity = true;
    for j in 0..num_candidates {
        let r4_roots = match &dec_r4[j] {
            SplitOutcome::LinearRoots(rs) => {
                let mut dedup = rs.clone();
                dedup.dedup();
                if dedup.len() == deg {
                    split_hits += 1;
                    Some(dedup)
                } else {
                    None
                }
            }
            _ => None,
        };
        let fr_roots = match &dec_frozen[j] {
            SplitOutcome::LinearRoots(rs) => {
                let mut dedup = rs.clone();
                dedup.dedup();
                if dedup.len() == deg {
                    Some(dedup)
                } else {
                    None
                }
            }
            _ => None,
        };
        if r4_roots != fr_roots {
            parity = false;
        }
    }

    let r4_per = (ops_r4.fpm() as f64) / (num_candidates as f64);
    let fr_per = (ops_frozen.fpm() as f64) / (num_candidates as f64);
    PelletAddChainBenchRow {
        p,
        deg,
        candidates: num_candidates,
        pellet_prefilter_rejected: pellet_rejected,
        pellet_prefilter_reject_pct: 100.0 * (pellet_rejected as f64) / (num_candidates as f64),
        completely_split_hits: split_hits,
        exact_100pct_parity_vs_frozen: parity,
        r4_pellet_addchain_fpm_per_cand: r4_per,
        r4_pellet_finv_total: ops_r4.finv,
        frozen_r1_pellet_cz_fpm_per_cand: fr_per,
        frozen_r1_finv_total: ops_frozen.finv,
        speedup_vs_frozen_pellet_cz: fr_per / r4_per.max(1e-9),
    }
}

/// Number of auxiliary NTT primes used for exact integer convolution + Garner CRT.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NttModulusCount {
    TwoPrimes = 2,
    ThreePrimes = 3,
}

/// **Lead R4-L1b**: Scaled 2-Prime / 3-Prime Radix-2 NTT Engine (`P_1 = 998244353`,
/// `P_2 = 1004535809`, `P_3 = 469762049`) supporting both Frozen Round-3 (`4s`-padded Newton reciprocal)
/// and **Round-4 Harvey Half-Length Cyclic (`2s`) Newton Reciprocal + Sibling-Shared Top-Down Remainder Tree**.
#[derive(Clone, Debug)]
pub struct ScaledNttEngine {
    pub num_primes: usize,
    pub max_log2: usize,
    pub inv_p1_mod_p2: u64,
    pub inv_p1_mod_p3: u64,
    pub inv_p1p2_mod_p3: u64,
    pub p1_mod_p3: u64,
    pub p1_p2_u128: u128,
    pub twiddles_fwd: [Vec<Vec<u64>>; 3],
    pub twiddles_inv: [Vec<Vec<u64>>; 3],
    pub inv_len: [Vec<u64>; 3],
}

impl ScaledNttEngine {
    /// Select 2-prime NTT when `max_conv_len * (p - 1)^2 < P_1 * P_2` (`~1.003 * 10^{18}`), and
    /// automatically upgrade to 3-prime NTT (`~4.711 * 10^{26}`) for larger prime fields.
    pub fn select_modulus_count(p_field: u64, max_conv_len: usize) -> NttModulusCount {
        let pm1 = u128::from(p_field.saturating_sub(1));
        let bound = pm1.saturating_mul(pm1).saturating_mul(max_conv_len as u128);
        let cap2 = u128::from(NTT_P1) * u128::from(NTT_P2);
        if bound < cap2 {
            NttModulusCount::TwoPrimes
        } else {
            NttModulusCount::ThreePrimes
        }
    }

    pub fn build(max_len: usize, mod_count: NttModulusCount, setup_ops: &mut OpCounter) -> Self {
        let cap = max_len.next_power_of_two().max(8);
        let max_log2 = cap.trailing_zeros() as usize;
        assert!(max_log2 <= 21, "NTT_P2 supports 2^21 roots of unity");
        let num_primes = mod_count as usize;

        let inv_p1_mod_p2 = inv_mod_u64(NTT_P1, NTT_P2).expect("P1 inv mod P2");
        setup_ops.finv += 1;
        let p1_mod_p3 = NTT_P1 % NTT_P3;
        let p2_mod_p3 = NTT_P2 % NTT_P3;
        let inv_p1_mod_p3 = inv_mod_u64(p1_mod_p3, NTT_P3).expect("P1 inv mod P3");
        let p1p2_mod_p3 = mul_ntt(p1_mod_p3, p2_mod_p3, NTT_P3, setup_ops);
        let inv_p1p2_mod_p3 = inv_mod_u64(p1p2_mod_p3, NTT_P3).expect("P1*P2 inv mod P3");
        setup_ops.finv += 2;

        let primes = [NTT_P1, NTT_P2, NTT_P3];
        let mut twiddles_fwd = [
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
        ];
        let mut twiddles_inv = [
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
        ];
        let mut inv_len = [
            vec![1u64; max_log2 + 1],
            vec![1u64; max_log2 + 1],
            vec![1u64; max_log2 + 1],
        ];

        for pi in 0..num_primes {
            let m = primes[pi];
            for lvl in 1..=max_log2 {
                let n = 1u64 << lvl;
                let half = (n >> 1) as usize;
                let w = pow_ntt_counted(NTT_PRIM_ROOT, (m - 1) / n, m, setup_ops);
                let wi = inv_mod_u64(w, m).expect("root inv");
                let in_n = inv_mod_u64(n, m).expect("len inv");
                setup_ops.finv += 2;
                inv_len[pi][lvl] = in_n;

                let mut tf = Vec::with_capacity(half);
                let mut ti = Vec::with_capacity(half);
                let mut cur_f = 1u64;
                let mut cur_i = 1u64;
                for k in 0..half {
                    tf.push(cur_f);
                    ti.push(cur_i);
                    if k + 1 < half {
                        cur_f = mul_ntt(cur_f, w, m, setup_ops);
                        cur_i = mul_ntt(cur_i, wi, m, setup_ops);
                    }
                }
                twiddles_fwd[pi][lvl] = tf;
                twiddles_inv[pi][lvl] = ti;
            }
        }

        Self {
            num_primes,
            max_log2,
            inv_p1_mod_p2,
            inv_p1_mod_p3,
            inv_p1p2_mod_p3,
            p1_mod_p3,
            p1_p2_u128: u128::from(NTT_P1) * u128::from(NTT_P2),
            twiddles_fwd,
            twiddles_inv,
            inv_len,
        }
    }

    #[inline]
    pub fn prime_at(prime_idx: usize) -> u64 {
        match prime_idx {
            0 => NTT_P1,
            1 => NTT_P2,
            2 => NTT_P3,
            _ => unreachable!(),
        }
    }

    pub fn ntt_in_place(
        &self,
        buf: &mut [u64],
        inverse: bool,
        prime_idx: usize,
        ops: &mut OpCounter,
    ) {
        let n = buf.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let lg = n.trailing_zeros() as usize;
        assert!(
            lg <= self.max_log2,
            "NTT length exceeds ScaledNttEngine::max_log2"
        );
        let m = Self::prime_at(prime_idx);

        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                buf.swap(i, j);
            }
        }

        for start in (0..n).step_by(2) {
            let u = buf[start];
            let v = buf[start + 1];
            buf[start] = add_ntt(u, v, m, ops);
            buf[start + 1] = sub_ntt(u, v, m, ops);
        }

        for lvl in 2..=lg {
            let len = 1usize << lvl;
            let half = len >> 1;
            let tw = if inverse {
                &self.twiddles_inv[prime_idx][lvl]
            } else {
                &self.twiddles_fwd[prime_idx][lvl]
            };
            for start in (0..n).step_by(len) {
                let u0 = buf[start];
                let v0 = buf[start + half];
                buf[start] = add_ntt(u0, v0, m, ops);
                buf[start + half] = sub_ntt(u0, v0, m, ops);
                for k in 1..half {
                    let u = buf[start + k];
                    let v_raw = buf[start + k + half];
                    let v = if v_raw == 0 {
                        0
                    } else {
                        mul_ntt(v_raw, tw[k], m, ops)
                    };
                    buf[start + k] = add_ntt(u, v, m, ops);
                    buf[start + k + half] = sub_ntt(u, v, m, ops);
                }
            }
        }

        if inverse {
            let scale = self.inv_len[prime_idx][lg];
            for x in buf.iter_mut() {
                if *x != 0 {
                    *x = mul_ntt(*x, scale, m, ops);
                }
            }
        }
    }

    #[inline]
    pub fn crt_reconstruct_2prime(
        &self,
        r1: u64,
        r2: u64,
        p_target: u64,
        ops: &mut OpCounter,
    ) -> u64 {
        if r1 == 0 && r2 == 0 {
            return 0;
        }
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        let diff = sub_ntt(r2, r1_mod_p2, NTT_P2, ops);
        if diff == 0 {
            return r1 % p_target;
        }
        let t2 = mul_ntt(diff, self.inv_p1_mod_p2, NTT_P2, ops);
        ops.fmul += 1;
        ops.fadd += 1;
        let full = u128::from(r1) + u128::from(t2) * u128::from(NTT_P1);
        (full % u128::from(p_target)) as u64
    }

    /// Exact 3-prime mixed-radix Garner CRT in `[0, P_1 * P_2 * P_3)` reduced modulo `p_target`,
    /// charging every auxiliary multiplication (`1 mul = 1 fmul`).
    #[inline]
    pub fn crt_reconstruct_3prime(
        &self,
        r1: u64,
        r2: u64,
        r3: u64,
        p_target: u64,
        ops: &mut OpCounter,
    ) -> u64 {
        if r1 == 0 && r2 == 0 && r3 == 0 {
            return 0;
        }
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        let diff12 = sub_ntt(r2, r1_mod_p2, NTT_P2, ops);
        let t2 = if diff12 == 0 {
            0
        } else {
            mul_ntt(diff12, self.inv_p1_mod_p2, NTT_P2, ops)
        };
        // x_{12} = r1 + t2 * P1:
        let x12_mod_p3 = add_ntt(
            r1 % NTT_P3,
            mul_ntt(t2 % NTT_P3, self.p1_mod_p3, NTT_P3, ops),
            NTT_P3,
            ops,
        );
        let diff3 = sub_ntt(r3, x12_mod_p3, NTT_P3, ops);
        let t3 = if diff3 == 0 {
            0
        } else {
            mul_ntt(diff3, self.inv_p1p2_mod_p3, NTT_P3, ops)
        };
        let mut acc = U256::ZERO;
        acc.add_u128(u128::from(r1));
        if t2 != 0 {
            acc.add_mul_u128(u128::from(t2), u128::from(NTT_P1));
            ops.fmul += 1;
            ops.fadd += 1;
        }
        if t3 != 0 {
            acc.add_mul_u128(u128::from(t3), self.p1_p2_u128);
            ops.fmul += 1;
            ops.fadd += 1;
        }
        (acc.rem_mod_r(u128::from(p_target))) as u64
    }

    #[inline]
    fn crt_at(&self, bufs: &[Vec<u64>; 3], i: usize, p_target: u64, ops: &mut OpCounter) -> u64 {
        if self.num_primes == 2 {
            self.crt_reconstruct_2prime(bufs[0][i], bufs[1][i], p_target, ops)
        } else {
            self.crt_reconstruct_3prime(bufs[0][i], bufs[1][i], bufs[2][i], p_target, ops)
        }
    }

    /// Raw `num_primes`-prime (`2` or `3`) NTT linear convolution over `F_p`.
    pub fn poly_mul_ntt_raw(&self, a: &[u64], b: &[u64], fp: &Fp, ops: &mut OpCounter) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let out_len = a.len() + b.len() - 1;
        let n = out_len.next_power_of_two().max(2);
        let mut a_bufs = [Vec::new(), Vec::new(), Vec::new()];
        for (pi, a_slot) in a_bufs.iter_mut().enumerate().take(self.num_primes) {
            let m = Self::prime_at(pi);
            let mut ap = vec![0u64; n];
            let mut bp = vec![0u64; n];
            for (i, &v) in a.iter().enumerate() {
                ap[i] = v % m;
            }
            for (i, &v) in b.iter().enumerate() {
                bp[i] = v % m;
            }
            self.ntt_in_place(&mut ap, false, pi, ops);
            self.ntt_in_place(&mut bp, false, pi, ops);
            for i in 0..n {
                ap[i] = mul_ntt(ap[i], bp[i], m, ops);
            }
            self.ntt_in_place(&mut ap, true, pi, ops);
            *a_slot = ap;
        }
        let mut out = Vec::with_capacity(out_len);
        for i in 0..out_len {
            out.push(self.crt_at(&a_bufs, i, fp.p, ops));
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    /// Cyclic length-`L` (`L` power of two) NTT product `(A * B) mod (x^L - 1)` over `F_p`.
    pub fn cyclic_mul_ntt(
        &self,
        a_fold: &[u64],
        b_fold: &[u64],
        len_l: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        debug_assert!(len_l.is_power_of_two());
        let mut a_bufs = [Vec::new(), Vec::new(), Vec::new()];
        for (pi, a_slot) in a_bufs.iter_mut().enumerate().take(self.num_primes) {
            let m = Self::prime_at(pi);
            let mut ap = vec![0u64; len_l];
            let mut bp = vec![0u64; len_l];
            for (i, &v) in a_fold.iter().take(len_l).enumerate() {
                ap[i] = v % m;
            }
            for (i, &v) in b_fold.iter().take(len_l).enumerate() {
                bp[i] = v % m;
            }
            self.ntt_in_place(&mut ap, false, pi, ops);
            self.ntt_in_place(&mut bp, false, pi, ops);
            for i in 0..len_l {
                ap[i] = mul_ntt(ap[i], bp[i], m, ops);
            }
            self.ntt_in_place(&mut ap, true, pi, ops);
            *a_slot = ap;
        }
        let mut out = Vec::with_capacity(len_l);
        for i in 0..len_l {
            out.push(self.crt_at(&a_bufs, i, fp.p, ops));
        }
        out
    }

    pub fn poly_mul_hybrid_with_threshold(
        &self,
        a: &[u64],
        b: &[u64],
        threshold: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        if a.len().min(b.len()) <= threshold {
            let pv_a = PolyVec { c: a.to_vec() };
            let pv_b = PolyVec { c: b.to_vec() };
            return pv_a.mul_schoolbook_karatsuba(&pv_b, fp, ops).c;
        }
        self.poly_mul_ntt_raw(a, b, fp, ops)
    }

    /// **Lead R4-L1b**: Harvey Half-Length Cyclic (`n_cyc = 2s`) Newton-Hensel Reciprocal
    /// `f_rev(x)^{-1} mod x^k`!
    ///
    /// At each doubling `s -> s_next <= 2s` (`s` power of two), `(f_pref * g_s)` has coefficients
    /// `(1, 0, ..., 0)` on `0..s` and degree `<= 3s - 2`. Evaluating `(f_pref * g_s) mod (x^{2s} - 1)`
    /// wraps indices `2s..3s-2` onto `0..s-2`, leaving discrepancy indices `s..2s-1` **100% exact**
    /// at **half** the NTT transform length (`2s` instead of Round-3's `4s` linear padding)!
    pub fn inv_series_harvey_cyclic(
        &self,
        f_rev: &[u64],
        k: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        assert!(k >= 1 && f_rev.first().copied() == Some(1));
        let s0 = k.min(32);
        let mut g = vec![0u64; s0];
        g[0] = 1;
        let p128 = u128::from(fp.p);
        for i in 1..s0 {
            let j_lim = i.min(f_rev.len() - 1);
            let mut sum = 0u128;
            for j in 1..=j_lim {
                let fj = f_rev[j];
                let gij = g[i - j];
                if fj != 0 && gij != 0 {
                    sum += u128::from(fj) * u128::from(gij);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            g[i] = fp.neg((sum % p128) as u64, ops);
        }

        let mut s = s0;
        while s < k {
            let s_next = (2 * s).min(k);
            let delta = s_next - s;
            let f_pref = &f_rev[..f_rev.len().min(s_next)];
            if s >= 32 {
                // Half-length cyclic NTT of size `n_cyc = 2 * s` (vs R3's `4 * s`!):
                let n_cyc = (2 * s).next_power_of_two();
                let mut g_hat = [Vec::new(), Vec::new(), Vec::new()];
                let mut f_buf = [Vec::new(), Vec::new(), Vec::new()];
                for pi in 0..self.num_primes {
                    let m = Self::prime_at(pi);
                    let mut gp = vec![0u64; n_cyc];
                    for (i, &v) in g.iter().enumerate() {
                        gp[i] = v % m;
                    }
                    self.ntt_in_place(&mut gp, false, pi, ops);

                    let mut fp_vec = vec![0u64; n_cyc];
                    for (i, &v) in f_pref.iter().enumerate() {
                        fp_vec[i] = v % m;
                    }
                    self.ntt_in_place(&mut fp_vec, false, pi, ops);
                    for i in 0..n_cyc {
                        fp_vec[i] = mul_ntt(fp_vec[i], gp[i], m, ops);
                    }
                    self.ntt_in_place(&mut fp_vec, true, pi, ops);
                    g_hat[pi] = gp;
                    f_buf[pi] = fp_vec;
                }

                // Extract exact discrepancy E[0..delta] from indices s..s+delta (untouched by cyclic wrap!):
                let mut e_vals = Vec::with_capacity(delta);
                for idx in 0..delta {
                    e_vals.push(self.crt_at(&f_buf, s + idx, fp.p, ops));
                }

                // Second product `E * g_s mod x^delta` has degree `<= delta - 1 + s - 1 <= 2s - 2 < n_cyc`,
                // reusing `g_hat` at the same half-length `n_cyc = 2s` with ZERO aliasing!
                let mut e_buf = [Vec::new(), Vec::new(), Vec::new()];
                for pi in 0..self.num_primes {
                    let m = Self::prime_at(pi);
                    let mut ep = vec![0u64; n_cyc];
                    for (idx, &ev) in e_vals.iter().enumerate() {
                        ep[idx] = ev % m;
                    }
                    self.ntt_in_place(&mut ep, false, pi, ops);
                    for i in 0..n_cyc {
                        ep[i] = mul_ntt(ep[i], g_hat[pi][i], m, ops);
                    }
                    self.ntt_in_place(&mut ep, true, pi, ops);
                    e_buf[pi] = ep;
                }

                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = self.crt_at(&e_buf, idx, fp.p, ops);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            } else {
                let prod = self.poly_mul_hybrid_with_threshold(
                    f_pref,
                    &g,
                    NTT_POLY_MUL_THRESHOLD_R4,
                    fp,
                    ops,
                );
                let mut e_slice = vec![0u64; delta];
                for (idx, slot) in e_slice.iter_mut().enumerate() {
                    if let Some(&val) = prod.get(s + idx) {
                        *slot = val;
                    }
                }
                let corr = self.poly_mul_hybrid_with_threshold(
                    &e_slice,
                    &g[..delta],
                    NTT_POLY_MUL_THRESHOLD_R4,
                    fp,
                    ops,
                );
                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = corr.get(idx).copied().unwrap_or(0);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            }
            s = s_next;
        }
        g
    }

    /// Frozen Round-3 linear-padded (`4s`) Newton reciprocal (preserved faithfully for IC-vs-IC parity).
    pub fn inv_series_frozen_r3(
        &self,
        f_rev: &[u64],
        k: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        assert!(k >= 1 && f_rev.first().copied() == Some(1));
        let s0 = k.min(32);
        let mut g = vec![0u64; s0];
        g[0] = 1;
        let p128 = u128::from(fp.p);
        for i in 1..s0 {
            let j_lim = i.min(f_rev.len() - 1);
            let mut sum = 0u128;
            for j in 1..=j_lim {
                let fj = f_rev[j];
                let gij = g[i - j];
                if fj != 0 && gij != 0 {
                    sum += u128::from(fj) * u128::from(gij);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            g[i] = fp.neg((sum % p128) as u64, ops);
        }

        let mut s = s0;
        while s < k {
            let s_next = (2 * s).min(k);
            let delta = s_next - s;
            let f_pref = &f_rev[..f_rev.len().min(s_next)];
            if delta > NTT_POLY_MUL_THRESHOLD_R3 / 2 {
                let n_fft = (f_pref.len() + g.len() - 1).next_power_of_two();
                let mut g_hat = [Vec::new(), Vec::new(), Vec::new()];
                let mut f_buf = [Vec::new(), Vec::new(), Vec::new()];
                for pi in 0..self.num_primes {
                    let m = Self::prime_at(pi);
                    let mut gp = vec![0u64; n_fft];
                    for (i, &v) in g.iter().enumerate() {
                        gp[i] = v % m;
                    }
                    self.ntt_in_place(&mut gp, false, pi, ops);

                    let mut fp_vec = vec![0u64; n_fft];
                    for (i, &v) in f_pref.iter().enumerate() {
                        fp_vec[i] = v % m;
                    }
                    self.ntt_in_place(&mut fp_vec, false, pi, ops);
                    for i in 0..n_fft {
                        fp_vec[i] = mul_ntt(fp_vec[i], gp[i], m, ops);
                    }
                    self.ntt_in_place(&mut fp_vec, true, pi, ops);
                    g_hat[pi] = gp;
                    f_buf[pi] = fp_vec;
                }

                let mut e_vals = Vec::with_capacity(delta);
                for idx in 0..delta {
                    e_vals.push(self.crt_at(&f_buf, s + idx, fp.p, ops));
                }

                let mut e_buf = [Vec::new(), Vec::new(), Vec::new()];
                for pi in 0..self.num_primes {
                    let m = Self::prime_at(pi);
                    let mut ep = vec![0u64; n_fft];
                    for (idx, &ev) in e_vals.iter().enumerate() {
                        ep[idx] = ev % m;
                    }
                    self.ntt_in_place(&mut ep, false, pi, ops);
                    for i in 0..n_fft {
                        ep[i] = mul_ntt(ep[i], g_hat[pi][i], m, ops);
                    }
                    self.ntt_in_place(&mut ep, true, pi, ops);
                    e_buf[pi] = ep;
                }

                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = self.crt_at(&e_buf, idx, fp.p, ops);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            } else {
                let prod = self.poly_mul_hybrid_with_threshold(
                    f_pref,
                    &g,
                    NTT_POLY_MUL_THRESHOLD_R3,
                    fp,
                    ops,
                );
                let mut e_slice = vec![0u64; delta];
                for (idx, slot) in e_slice.iter_mut().enumerate() {
                    if let Some(&val) = prod.get(s + idx) {
                        *slot = val;
                    }
                }
                let corr = self.poly_mul_hybrid_with_threshold(
                    &e_slice,
                    &g[..delta],
                    NTT_POLY_MUL_THRESHOLD_R3,
                    fp,
                    ops,
                );
                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = corr.get(idx).copied().unwrap_or(0);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            }
            s = s_next;
        }
        g
    }

    /// Polynomial division with remainder `(Q, R)` (`A = B Q + R`, `deg R < deg B`, `B` monic),
    /// parameterized by `harvey_cyclic` (`true` => Round-4 half-length `2s` cyclic reciprocal,
    /// `false` => Frozen Round-3 `4s` padded reciprocal).
    pub fn div_rem_ntt_mode(
        &self,
        a: &[u64],
        b: &[u64],
        harvey_cyclic: bool,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> (Vec<u64>, Vec<u64>) {
        assert_eq!(b.last().copied(), Some(1));
        let mut a_trim = a;
        while a_trim.last() == Some(&0) {
            a_trim = &a_trim[..a_trim.len() - 1];
        }
        if a_trim.len() < b.len() {
            return (Vec::new(), a_trim.to_vec());
        }
        let m = b.len() - 1;
        if m == 0 {
            return (a_trim.to_vec(), Vec::new());
        }
        let n = a_trim.len() - 1;
        let k = n - m + 1;
        let thresh = if harvey_cyclic {
            NTT_POLY_MUL_THRESHOLD_R4
        } else {
            NTT_POLY_MUL_THRESHOLD_R3
        };

        let mut a_rev = Vec::with_capacity(k);
        for i in 0..k {
            a_rev.push(a_trim[n - i]);
        }
        let b_rev_len = k.min(b.len());
        let mut b_rev = Vec::with_capacity(b_rev_len);
        for i in 0..b_rev_len {
            b_rev.push(b[m - i]);
        }

        let inv_b_rev = if harvey_cyclic {
            self.inv_series_harvey_cyclic(&b_rev, k, fp, ops)
        } else {
            self.inv_series_frozen_r3(&b_rev, k, fp, ops)
        };
        let q_rev_prod = self.poly_mul_hybrid_with_threshold(&a_rev, &inv_b_rev, thresh, fp, ops);
        let mut q = vec![0u64; k];
        for i in 0..k {
            q[k - 1 - i] = q_rev_prod.get(i).copied().unwrap_or(0);
        }
        while q.last() == Some(&0) {
            q.pop();
        }

        let mut r = self.recover_cyclic_remainder(a_trim, b, &q, m, thresh, fp, ops);
        while r.last() == Some(&0) {
            r.pop();
        }
        (q, r)
    }

    #[allow(clippy::too_many_arguments)]
    fn recover_cyclic_remainder(
        &self,
        a_trim: &[u64],
        b: &[u64],
        q: &[u64],
        m: usize,
        thresh: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        if m > thresh {
            let len_l = m.next_power_of_two();
            let mut b_fold = vec![0u64; len_l];
            for (i, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    let slot = i & (len_l - 1);
                    b_fold[slot] = if b_fold[slot] == 0 {
                        bv
                    } else {
                        fp.add(b_fold[slot], bv, ops)
                    };
                }
            }
            let mut q_fold = vec![0u64; len_l];
            for (i, &qv) in q.iter().enumerate() {
                if qv != 0 {
                    let slot = i & (len_l - 1);
                    q_fold[slot] = if q_fold[slot] == 0 {
                        qv
                    } else {
                        fp.add(q_fold[slot], qv, ops)
                    };
                }
            }
            let bq_cyclic = self.cyclic_mul_ntt(&b_fold, &q_fold, len_l, fp, ops);
            let mut a_fold = vec![0u64; m];
            for (i, &av) in a_trim.iter().enumerate() {
                let slot = i & (len_l - 1);
                if slot < m && av != 0 {
                    a_fold[slot] = if a_fold[slot] == 0 {
                        av
                    } else {
                        fp.add(a_fold[slot], av, ops)
                    };
                }
            }
            let mut rem = Vec::with_capacity(m);
            for i in 0..m {
                rem.push(fp.sub(a_fold[i], bq_cyclic[i], ops));
            }
            rem
        } else {
            let bq = self.poly_mul_hybrid_with_threshold(&b[..m], q, thresh, fp, ops);
            let mut rem = Vec::with_capacity(m);
            for i in 0..m {
                let av = a_trim.get(i).copied().unwrap_or(0);
                let bqv = bq.get(i).copied().unwrap_or(0);
                rem.push(fp.sub(av, bqv, ops));
            }
            rem
        }
    }

    pub fn rem_monic_mode(
        &self,
        a: &PolyVec,
        b: &PolyVec,
        harvey_cyclic: bool,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> PolyVec {
        assert_eq!(b.c.last().copied(), Some(1));
        if a.c.len() < b.c.len() {
            return a.clone();
        }
        let dm = b.deg();
        if a.c.len() == b.c.len() {
            let lead_a = a.c[dm];
            let mut r = Vec::with_capacity(dm);
            if lead_a == 1 {
                for j in 0..dm {
                    r.push(fp.sub(a.c[j], b.c[j], ops));
                }
            } else {
                for j in 0..dm {
                    let sub = if b.c[j] == 0 {
                        0
                    } else {
                        fp.mul(lead_a, b.c[j], ops)
                    };
                    r.push(fp.sub(a.c[j], sub, ops));
                }
            }
            let mut pv = PolyVec { c: r };
            pv.trim();
            return pv;
        }
        let thresh = if harvey_cyclic {
            NTT_DIV_REM_THRESHOLD_R4
        } else {
            NTT_DIV_REM_THRESHOLD_R3
        };
        let q_len = a.c.len() - b.c.len() + 1;
        if dm <= thresh || q_len <= 12 {
            return a.rem_monic_schoolbook(b, fp, ops);
        }
        let (_, r) = self.div_rem_ntt_mode(&a.c, &b.c, harvey_cyclic, fp, ops);
        PolyVec { c: r }
    }

    /// **Lead R4-L1b Sibling-Shared Remainder Pair**: Computes `(pr mod b_left, pr mod b_right)`
    /// simultaneously when both children have equal degree `m > NTT_DIV_REM_THRESHOLD_R4`, sharing
    /// `NTT(rev(pr)[..k])` AND folded `pr mod (x^L - 1)` across BOTH children instead of transforming
    /// the parent polynomial twice!
    pub fn rem_sibling_pair_harvey(
        &self,
        pr: &PolyVec,
        b_left: &PolyVec,
        b_right: &PolyVec,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> (PolyVec, PolyVec) {
        let m = b_left.deg();
        if b_right.deg() != m || m <= NTT_DIV_REM_THRESHOLD_R4 || pr.c.len() <= b_left.c.len() + 12
        {
            return (
                self.rem_monic_mode(pr, b_left, true, fp, ops),
                self.rem_monic_mode(pr, b_right, true, fp, ops),
            );
        }
        let n = pr.c.len() - 1;
        let k = n - m + 1;
        if k <= NTT_POLY_MUL_THRESHOLD_R4 {
            return (
                self.rem_monic_mode(pr, b_left, true, fp, ops),
                self.rem_monic_mode(pr, b_right, true, fp, ops),
            );
        }

        // Transform `a_rev` ONCE at `n_q = (2 * k - 1).next_power_of_two()` and fold `pr` ONCE at `len_l`:
        let n_q = (2 * k - 1).next_power_of_two();
        let mut a_rev_hat = [Vec::new(), Vec::new(), Vec::new()];
        for (pi, rev_slot) in a_rev_hat.iter_mut().enumerate().take(self.num_primes) {
            let mod_p = Self::prime_at(pi);
            let mut ap = vec![0u64; n_q];
            for i in 0..k {
                ap[i] = pr.c[n - i] % mod_p;
            }
            self.ntt_in_place(&mut ap, false, pi, ops);
            *rev_slot = ap;
        }

        let len_l = m.next_power_of_two();
        let mut a_fold = vec![0u64; m];
        for (i, &av) in pr.c.iter().enumerate() {
            let slot = i & (len_l - 1);
            if slot < m && av != 0 {
                a_fold[slot] = if a_fold[slot] == 0 {
                    av
                } else {
                    fp.add(a_fold[slot], av, ops)
                };
            }
        }

        let rem_one_child = |b_poly: &PolyVec, ops: &mut OpCounter| -> PolyVec {
            let b = &b_poly.c;
            let b_rev_len = k.min(b.len());
            let mut b_rev = Vec::with_capacity(b_rev_len);
            for i in 0..b_rev_len {
                b_rev.push(b[m - i]);
            }
            let inv_b_rev = self.inv_series_harvey_cyclic(&b_rev, k, fp, ops);
            let mut q_bufs = [Vec::new(), Vec::new(), Vec::new()];
            for pi in 0..self.num_primes {
                let mod_p = Self::prime_at(pi);
                let mut ip = vec![0u64; n_q];
                for (i, &v) in inv_b_rev.iter().enumerate() {
                    ip[i] = v % mod_p;
                }
                self.ntt_in_place(&mut ip, false, pi, ops);
                for i in 0..n_q {
                    ip[i] = mul_ntt(a_rev_hat[pi][i], ip[i], mod_p, ops);
                }
                self.ntt_in_place(&mut ip, true, pi, ops);
                q_bufs[pi] = ip;
            }
            let mut q = vec![0u64; k];
            for i in 0..k {
                q[k - 1 - i] = self.crt_at(&q_bufs, i, fp.p, ops);
            }
            while q.last() == Some(&0) {
                q.pop();
            }

            let mut b_fold = vec![0u64; len_l];
            for (i, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    let slot = i & (len_l - 1);
                    b_fold[slot] = if b_fold[slot] == 0 {
                        bv
                    } else {
                        fp.add(b_fold[slot], bv, ops)
                    };
                }
            }
            let mut q_fold = vec![0u64; len_l];
            for (i, &qv) in q.iter().enumerate() {
                if qv != 0 {
                    let slot = i & (len_l - 1);
                    q_fold[slot] = if q_fold[slot] == 0 {
                        qv
                    } else {
                        fp.add(q_fold[slot], qv, ops)
                    };
                }
            }
            let bq_cyclic = self.cyclic_mul_ntt(&b_fold, &q_fold, len_l, fp, ops);
            let mut rem = Vec::with_capacity(m);
            for i in 0..m {
                rem.push(fp.sub(a_fold[i], bq_cyclic[i], ops));
            }
            let mut pv = PolyVec { c: rem };
            pv.trim();
            pv
        };

        let r_left = rem_one_child(b_left, ops);
        let r_right = rem_one_child(b_right, ops);
        (r_left, r_right)
    }
}

/// Factor-base subproduct tree `T_B` built over `B`.
#[derive(Clone, Debug)]
pub struct SubproductFbTree {
    pub leaf_count: usize,
    pub tree_cap: usize,
    pub nodes: Vec<PolyVec>,
}

impl SubproductFbTree {
    pub fn build_frozen_schoolbook(fb: &FactorBase, fp: &Fp, setup_ops: &mut OpCounter) -> Self {
        let n = fb.len();
        assert!(n >= 2);
        let tree_cap = n.next_power_of_two();
        let mut nodes = vec![PolyVec { c: vec![1] }; 2 * tree_cap];
        for i in 0..n {
            let neg_x = fp.neg(fb.xs[i], setup_ops);
            nodes[tree_cap + i] = PolyVec { c: vec![neg_x, 1] };
        }
        for idx in (1..tree_cap).rev() {
            let left = &nodes[2 * idx];
            let right = &nodes[2 * idx + 1];
            nodes[idx] = if right.deg() == 0 {
                left.clone()
            } else {
                left.mul_schoolbook_karatsuba(right, fp, setup_ops)
            };
        }
        Self {
            leaf_count: n,
            tree_cap,
            nodes,
        }
    }

    pub fn build_ntt(
        fb: &FactorBase,
        ntt: &ScaledNttEngine,
        harvey_r4: bool,
        fp: &Fp,
        setup_ops: &mut OpCounter,
    ) -> Self {
        let n = fb.len();
        assert!(n >= 2);
        let thresh = if harvey_r4 {
            NTT_POLY_MUL_THRESHOLD_R4
        } else {
            NTT_POLY_MUL_THRESHOLD_R3
        };
        let tree_cap = n.next_power_of_two();
        let mut nodes = vec![PolyVec { c: vec![1] }; 2 * tree_cap];
        for i in 0..n {
            let neg_x = fp.neg(fb.xs[i], setup_ops);
            nodes[tree_cap + i] = PolyVec { c: vec![neg_x, 1] };
        }
        for idx in (1..tree_cap).rev() {
            let left = &nodes[2 * idx];
            let right = &nodes[2 * idx + 1];
            nodes[idx] = if right.deg() == 0 {
                left.clone()
            } else {
                PolyVec {
                    c: ntt.poly_mul_hybrid_with_threshold(&left.c, &right.c, thresh, fp, setup_ops),
                }
            };
        }
        Self {
            leaf_count: n,
            tree_cap,
            nodes,
        }
    }

    #[inline]
    pub fn root_poly(&self) -> &PolyVec {
        &self.nodes[1]
    }

    pub fn extract_fb_roots_frozen_tree(
        &self,
        tables: &FieldTables,
        g: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        let mut out = Vec::with_capacity(g.deg());
        self.descend_roots_schoolbook(1, tables, g, &mut out, ops);
        out.sort_unstable();
        out
    }

    fn descend_roots_schoolbook(
        &self,
        node_idx: usize,
        tables: &FieldTables,
        g: &Poly,
        out: &mut Vec<u64>,
        ops: &mut OpCounter,
    ) {
        let fp = &tables.fp;
        match g.deg() {
            0 => {}
            1 => out.push(fp.neg(g.c[0], ops)),
            2 => {
                let [r1, r2] = split_monic_quadratic(tables, g.c[1], g.c[0], ops)
                    .expect("divisor of P_B splits over F_p");
                out.push(r1);
                out.push(r2);
            }
            _ => {
                let left_pv = &self.nodes[2 * node_idx];
                let g_pv = PolyVec::from_poly(g);
                let rem_left = left_pv.rem_monic_schoolbook(&g_pv, fp, ops).to_poly_small();
                let g_left = if rem_left.is_zero() {
                    *g
                } else {
                    g.gcd_monic(&rem_left, fp, ops)
                };
                let dl = g_left.deg();
                if dl == 0 {
                    self.descend_roots_schoolbook(2 * node_idx + 1, tables, g, out, ops);
                } else if dl == g.deg() {
                    self.descend_roots_schoolbook(2 * node_idx, tables, g, out, ops);
                } else {
                    let g_right = g.div_exact(&g_left, fp, ops);
                    self.descend_roots_schoolbook(2 * node_idx, tables, &g_left, out, ops);
                    self.descend_roots_schoolbook(2 * node_idx + 1, tables, &g_right, out, ops);
                }
            }
        }
    }

    #[inline]
    pub fn extract_fb_roots_o1(tables: &FieldTables, g: &Poly, ops: &mut OpCounter) -> Vec<u64> {
        match split_ferrari_zero_cz(tables, g, ops) {
            SplitOutcome::LinearRoots(roots) => roots,
            _ => unreachable!("divisor g of P_B splits completely over F_p"),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RemTreeDecision {
    Rejected,
    SmoothLinear {
        all_roots: Vec<u64>,
        lp_count: usize,
    },
    Quad1Lp {
        fb_roots: [u64; 2],
        quad_u: [u64; 2],
        quad_v_can: [u64; 2],
        quad_sign: i8,
    },
}

#[allow(clippy::too_many_arguments)]
fn classify_from_leaf_remainders(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    batch_uv: &[(Poly, Poly)],
    leaf_rems: &[PolyVec],
    require_squarefree: bool,
    use_o1_root_extract: bool,
    use_r4_subresultant_disc: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let fp = &tables.fp;
    let m = batch_uv.len();
    let mut decisions = Vec::with_capacity(m);

    for j in 0..m {
        let (ref uj, ref vj) = batch_uv[j];
        let du = uj.deg();
        if du == 0 {
            decisions.push(RemTreeDecision::SmoothLinear {
                all_roots: Vec::new(),
                lp_count: 0,
            });
            continue;
        }
        let rj = leaf_rems[j].to_poly_small();
        let gj = if rj.is_zero() {
            *uj
        } else {
            uj.gcd_monic(&rj, fp, ops)
        };
        let dg = gj.deg();
        if dg + 2 < du {
            decisions.push(RemTreeDecision::Rejected);
            continue;
        }
        if require_squarefree && du >= 2 {
            let is_sq_free = if use_r4_subresultant_disc && du <= 4 {
                subresultant_disc_monic(uj, fp, ops) != 0
            } else {
                disc_character(fp, uj, &tables.chi, ops) != 0
            };
            if !is_sq_free {
                decisions.push(RemTreeDecision::Rejected);
                continue;
            }
        }

        let mut roots = if use_o1_root_extract && fb_tree.leaf_count >= 256 {
            SubproductFbTree::extract_fb_roots_o1(tables, &gj, ops)
        } else {
            fb_tree.extract_fb_roots_frozen_tree(tables, &gj, ops)
        };
        let cj = uj.div_exact(&gj, fp, ops);
        match cj.deg() {
            0 => {
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: 0,
                });
            }
            1 => {
                let r_rem = fp.neg(cj.c[0], ops);
                let is_fb = fb.x_to_col[r_rem as usize] != u16::MAX;
                if require_squarefree && roots.contains(&r_rem) {
                    decisions.push(RemTreeDecision::Rejected);
                    continue;
                }
                roots.push(r_rem);
                roots.sort_unstable();
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: usize::from(!is_fb),
                });
            }
            2 => {
                let b1 = cj.c[1];
                let b0 = cj.c[0];
                let four_b0 = fp.dbl(fp.dbl(b0, ops), ops);
                let disc_c = fp.sub(fp.sqr(b1, ops), four_b0, ops);
                let ch = if use_r4_subresultant_disc {
                    jacobi_symbol_u64(disc_c, fp.p)
                } else {
                    tables.chi[disc_c as usize]
                };
                if ch == 1 {
                    let s = u64::from(tables.sqrt[disc_c as usize]);
                    let nb1 = fp.neg(b1, ops);
                    let r1 = fp.mul(fp.add(nb1, s, ops), fp.inv2, ops);
                    let r2 = fp.mul(fp.sub(nb1, s, ops), fp.inv2, ops);
                    if require_squarefree
                        && (r1 == r2 || roots.contains(&r1) || roots.contains(&r2))
                    {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    }
                    let lp_cnt = usize::from(fb.x_to_col[r1 as usize] == u16::MAX)
                        + usize::from(fb.x_to_col[r2 as usize] == u16::MAX);
                    roots.push(r1);
                    roots.push(r2);
                    roots.sort_unstable();
                    decisions.push(RemTreeDecision::SmoothLinear {
                        all_roots: roots,
                        lp_count: lp_cnt,
                    });
                } else if ch == -1 && dg == 2 {
                    let Some((quad_v_can, quad_sign)) =
                        canonicalize_irreducible_quad_divisor(tables, b0, b1, vj, ops)
                    else {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    };
                    decisions.push(RemTreeDecision::Quad1Lp {
                        fb_roots: [roots[0], roots[1]],
                        quad_u: [b0, b1],
                        quad_v_can,
                        quad_sign,
                    });
                } else {
                    decisions.push(RemTreeDecision::Rejected);
                }
            }
            _ => decisions.push(RemTreeDecision::Rejected),
        }
    }
    decisions
}

/// `Frozen-R2-Schoolbook-RemTree` batch smoothness classifier.
pub fn classify_batch_frozen_r2_schoolbook_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();
    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        sub_tree[cap + j] = if uj.deg() >= 1 && uj.lead() == 1 {
            Some(PolyVec::from_poly(uj))
        } else {
            Some(PolyVec { c: vec![1] })
        };
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }
    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(l.mul_schoolbook_karatsuba(r, fp, ops));
            }
        }
    }

    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(p_b.rem_monic_schoolbook(root_u, fp, ops));
    }
    for idx in 1..cap {
        let parent_rem = rems[idx].take();
        for child in [2 * idx, 2 * idx + 1] {
            let Some(child_u) = &sub_tree[child] else {
                continue;
            };
            if child_u.deg() == 0 {
                continue;
            }
            if let Some(ref pr) = parent_rem {
                rems[child] = Some(pr.rem_monic_schoolbook(child_u, fp, ops));
            } else if (child >= cap || sub_tree[child].is_some()) && child_u.deg() <= deg_pb + 4 {
                rems[child] = Some(p_b.rem_monic_schoolbook(child_u, fp, ops));
            }
        }
    }

    let leaf_rems: Vec<PolyVec> = (0..m)
        .map(|j| {
            rems[cap + j]
                .take()
                .unwrap_or_else(|| PolyVec { c: vec![0] })
        })
        .collect();
    classify_from_leaf_remainders(
        tables,
        fb,
        fb_tree,
        batch_uv,
        &leaf_rems,
        require_squarefree,
        false,
        false,
        ops,
    )
}

/// `Frozen-R3-NTT-RemTree` (`PR #7588` linear `4s`-padded Newton reciprocal baseline).
pub fn classify_batch_frozen_r3_ntt_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    ntt: &ScaledNttEngine,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();
    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        sub_tree[cap + j] = if uj.deg() >= 1 && uj.lead() == 1 {
            Some(PolyVec::from_poly(uj))
        } else {
            Some(PolyVec { c: vec![1] })
        };
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }
    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(PolyVec {
                    c: ntt.poly_mul_hybrid_with_threshold(
                        &l.c,
                        &r.c,
                        NTT_POLY_MUL_THRESHOLD_R3,
                        fp,
                        ops,
                    ),
                });
            }
        }
    }

    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(ntt.rem_monic_mode(p_b, root_u, false, fp, ops));
    }
    for idx in 1..cap {
        let parent_rem = rems[idx].take();
        for child in [2 * idx, 2 * idx + 1] {
            let Some(child_u) = &sub_tree[child] else {
                continue;
            };
            if child_u.deg() == 0 {
                continue;
            }
            if let Some(ref pr) = parent_rem {
                rems[child] = Some(ntt.rem_monic_mode(pr, child_u, false, fp, ops));
            } else if (child >= cap || sub_tree[child].is_some()) && child_u.deg() <= deg_pb + 4 {
                rems[child] = Some(ntt.rem_monic_mode(p_b, child_u, false, fp, ops));
            }
        }
    }

    let leaf_rems: Vec<PolyVec> = (0..m)
        .map(|j| {
            rems[cap + j]
                .take()
                .unwrap_or_else(|| PolyVec { c: vec![0] })
        })
        .collect();
    classify_from_leaf_remainders(
        tables,
        fb,
        fb_tree,
        batch_uv,
        &leaf_rems,
        require_squarefree,
        true,
        false,
        ops,
    )
}

/// **Lead R4-L1b**: Scaled 2-Prime / 3-Prime NTT + Harvey Half-Length Cyclic (`2s`) Newton-Reciprocal
/// + Sibling-Shared Parent-Transform Top-Down Remainder Tree + `R4-L1a` Subresultant-Jacobi Leaf Filter.
pub fn classify_batch_r4_harvey_cyclic_ntt_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    ntt: &ScaledNttEngine,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();
    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        sub_tree[cap + j] = if uj.deg() >= 1 && uj.lead() == 1 {
            Some(PolyVec::from_poly(uj))
        } else {
            Some(PolyVec { c: vec![1] })
        };
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }
    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(PolyVec {
                    c: ntt.poly_mul_hybrid_with_threshold(
                        &l.c,
                        &r.c,
                        NTT_POLY_MUL_THRESHOLD_R4,
                        fp,
                        ops,
                    ),
                });
            }
        }
    }

    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(ntt.rem_monic_mode(p_b, root_u, true, fp, ops));
    }
    for idx in 1..cap {
        if let Some(pr) = rems[idx].take() {
            match (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
                (Some(cl), Some(cr)) if cl.deg() > 0 && cr.deg() > 0 => {
                    let (rl, rr) = ntt.rem_sibling_pair_harvey(&pr, cl, cr, fp, ops);
                    rems[2 * idx] = Some(rl);
                    rems[2 * idx + 1] = Some(rr);
                }
                (Some(cl), _) if cl.deg() > 0 => {
                    rems[2 * idx] = Some(ntt.rem_monic_mode(&pr, cl, true, fp, ops));
                }
                (_, Some(cr)) if cr.deg() > 0 => {
                    rems[2 * idx + 1] = Some(ntt.rem_monic_mode(&pr, cr, true, fp, ops));
                }
                _ => {}
            }
        } else {
            for child in [2 * idx, 2 * idx + 1] {
                if let Some(child_u) = &sub_tree[child] {
                    if child_u.deg() > 0 && child_u.deg() <= deg_pb + 4 {
                        rems[child] = Some(ntt.rem_monic_mode(p_b, child_u, true, fp, ops));
                    }
                }
            }
        }
    }

    let leaf_rems: Vec<PolyVec> = (0..m)
        .map(|j| {
            rems[cap + j]
                .take()
                .unwrap_or_else(|| PolyVec { c: vec![0] })
        })
        .collect();
    classify_from_leaf_remainders(
        tables,
        fb,
        fb_tree,
        batch_uv,
        &leaf_rems,
        require_squarefree,
        true,
        true,
        ops,
    )
}

/// **Lead R4-L1a** per-divisor smoothness classifier (`subresultant_disc_monic` + zero-`fmul`
/// `jacobi_symbol_u64` + fixed-`p` addition-chain Frobenius `x^p mod u` + `Quad-1LP`).
pub fn classify_r4_l1a_pellet_addchain(
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> RemTreeDecision {
    let du = u.deg();
    match split_pellet_addition_chain_monic(tables, u, Some(v), true, ops) {
        SplitOutcome::Rejected { .. } => RemTreeDecision::Rejected,
        SplitOutcome::LinearRoots(roots) => {
            if roots.len() != du {
                return RemTreeDecision::Rejected;
            }
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return RemTreeDecision::Rejected;
                }
            }
            let lp_cnt = roots
                .iter()
                .filter(|&&x| fb.x_to_col[x as usize] == u16::MAX)
                .count();
            if lp_cnt <= 2 {
                RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: lp_cnt,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
        SplitOutcome::Quad1Lp {
            linear_roots,
            quad_u,
            quad_v_can,
            quad_sign,
        } => {
            if linear_roots[0] == linear_roots[1] {
                return RemTreeDecision::Rejected;
            }
            if fb.x_to_col[linear_roots[0] as usize] != u16::MAX
                && fb.x_to_col[linear_roots[1] as usize] != u16::MAX
            {
                RemTreeDecision::Quad1Lp {
                    fb_roots: linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
    }
}

/// Frozen Round-2/3 per-divisor Ferrari/ZeroCZ reference classifier.
pub fn classify_frozen_reference_ferrari_quad1lp(
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> RemTreeDecision {
    let du = u.deg();
    if du >= 2 && disc_character(&tables.fp, u, &tables.chi, ops) == 0 {
        return RemTreeDecision::Rejected;
    }
    match split_ferrari_and_quad1lp(tables, u, v, ops) {
        SplitOutcome::Rejected { .. } => RemTreeDecision::Rejected,
        SplitOutcome::LinearRoots(roots) => {
            if roots.len() != du {
                return RemTreeDecision::Rejected;
            }
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return RemTreeDecision::Rejected;
                }
            }
            let lp_cnt = roots
                .iter()
                .filter(|&&x| fb.x_to_col[x as usize] == u16::MAX)
                .count();
            if lp_cnt <= 2 {
                RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: lp_cnt,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
        SplitOutcome::Quad1Lp {
            linear_roots,
            quad_u,
            quad_v_can,
            quad_sign,
        } => {
            if linear_roots[0] == linear_roots[1] {
                return RemTreeDecision::Rejected;
            }
            if fb.x_to_col[linear_roots[0] as usize] != u16::MAX
                && fb.x_to_col[linear_roots[1] as usize] != u16::MAX
            {
                RemTreeDecision::Quad1Lp {
                    fb_roots: linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct ScaledNttRemTreeRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_size_m: usize,
    pub ntt_primes_used: usize,
    pub candidates: usize,
    pub pellet_jacobi_neg1_or_zero: usize,
    pub count_0lp: usize,
    pub count_deg1_1lp: usize,
    pub count_deg1_2lp: usize,
    pub count_quad_1lp: usize,
    pub exact_100pct_4way_parity: bool,
    pub r4_harvey_cyclic_ntt_fpm_per_cand: f64,
    pub frozen_r3_ntt_fpm_per_cand: f64,
    pub frozen_r2_schoolbook_fpm_per_cand: f64,
    pub r4_l1a_pellet_addchain_fpm_per_cand: f64,
    pub speedup_vs_frozen_r2_schoolbook: f64,
    pub speedup_vs_frozen_r3_ntt: f64,
}

/// **Lead R4-L1b**: 4-way scaled crossover benchmark across `|B| in {1024, 2048, 4096}` and
/// `M in {256, 512, 1024}` comparing:
/// 1. `R4-L1b-HarveyCyclicNTT-RemTree` (`2s` cyclic Newton reciprocal + sibling-shared parent NTT),
/// 2. `Frozen-R3-NTT-RemTree` (`4s` padded Newton reciprocal, `PR #7588`),
/// 3. `Frozen-R2-Schoolbook-RemTree` (Karatsuba + schoolbook division), and
/// 4. `R4-L1a-PelletAddChain` (`subresultant_disc_monic` + zero-`fmul` `jacobi_symbol_u64` + addition-chain `x^p`),
///    asserting **`100%` 4-way classification parity** on genuinely Haar-mixed Cantor-reduced `Jac(C_4)(F_p)` divisors!
pub fn sweep_scaled_ntt_rem_tree_r4(
    curve: &Curve4,
    target_fb_size: usize,
    mod_count_override: Option<NttModulusCount>,
    seed: u64,
    num_candidates: usize,
    batch_sizes: &[usize],
) -> Vec<ScaledNttRemTreeRow> {
    let mut setup_ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    let fb = FactorBase::build(curve, &tables, target_fb_size, false, &mut setup_ops);
    let max_batch_deg = batch_sizes.iter().copied().max().unwrap_or(1024) * GENUS;
    let max_poly_deg = (fb.len().max(max_batch_deg) * 2 + 32)
        .next_power_of_two()
        .max(2048);
    let mod_count = mod_count_override
        .unwrap_or_else(|| ScaledNttEngine::select_modulus_count(curve.p(), max_poly_deg));
    let ntt = ScaledNttEngine::build(max_poly_deg * 2, mod_count, &mut setup_ops);

    let fb_tree_r4 = SubproductFbTree::build_ntt(&fb, &ntt, true, &curve.fp, &mut setup_ops);
    let fb_tree_r3 = SubproductFbTree::build_ntt(&fb, &ntt, false, &curve.fp, &mut setup_ops);
    let fb_tree_sb = SubproductFbTree::build_frozen_schoolbook(&fb, &curve.fp, &mut setup_ops);
    assert_eq!(fb_tree_r4.root_poly(), fb_tree_sb.root_poly());
    assert_eq!(fb_tree_r3.root_poly(), fb_tree_sb.root_poly());

    // Sample genuinely Haar-mixed Cantor-reduced degree-4 Jacobian divisors (64-bit random scalar
    // seed + Cantor group additions — ~4.17% `(1,1,1,1)`, ~25% `(1,1,2)`, ~50% Jacobi != +1!):
    let mut rng = Rng64::new(seed ^ 0x5234_4E54_5434_0001);
    let base_a = curve.random_divisor(&tables.sqrt, &mut rng, &mut setup_ops);
    let base_b = curve.random_divisor(&tables.sqrt, &mut rng, &mut setup_ops);
    let mut cur = curve.scalar_mul(&base_a, (rng.next_u64() as u128) | 1, &mut setup_ops);
    let step = curve.scalar_mul(&base_b, (rng.next_u64() as u128) | 1, &mut setup_ops);
    let mut cands = Vec::with_capacity(num_candidates);
    while cands.len() < num_candidates {
        cur = curve.add(&cur, &step, &mut setup_ops);
        if cur.deg as usize == GENUS {
            cands.push(curve.unpack(&cur));
        }
    }

    let mut jac_neg_or_zero = 0usize;
    let mut dummy_ops = OpCounter::default();
    for (u, _) in &cands {
        let d = subresultant_disc_monic(u, &curve.fp, &mut dummy_ops);
        if jacobi_symbol_u64(d, curve.p()) != 1 {
            jac_neg_or_zero += 1;
        }
    }

    let mut ops_l1a = OpCounter::default();
    let dec_l1a: Vec<RemTreeDecision> = cands
        .iter()
        .map(|(u, v)| classify_r4_l1a_pellet_addchain(&tables, &fb, u, v, &mut ops_l1a))
        .collect();

    let mut ops_frozen_ref = OpCounter::default();
    let dec_frozen_ref: Vec<RemTreeDecision> = cands
        .iter()
        .map(|(u, v)| {
            classify_frozen_reference_ferrari_quad1lp(&tables, &fb, u, v, &mut ops_frozen_ref)
        })
        .collect();
    let l1a_parity = dec_l1a == dec_frozen_ref;

    let (mut c0, mut c1, mut c2, mut cq) = (0usize, 0usize, 0usize, 0usize);
    for d in &dec_l1a {
        match d {
            RemTreeDecision::Rejected => {}
            RemTreeDecision::SmoothLinear { lp_count: 0, .. } => c0 += 1,
            RemTreeDecision::SmoothLinear { lp_count: 1, .. } => c1 += 1,
            RemTreeDecision::SmoothLinear { lp_count: 2, .. } => c2 += 1,
            RemTreeDecision::Quad1Lp { .. } => cq += 1,
            RemTreeDecision::SmoothLinear { .. } => {}
        }
    }
    let l1a_per = (ops_l1a.fpm() as f64) / (cands.len() as f64);

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut ops_r4 = OpCounter::default();
        let mut dec_r4 = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            dec_r4.extend(classify_batch_r4_harvey_cyclic_ntt_rem_tree(
                &tables,
                &fb,
                &fb_tree_r4,
                &ntt,
                chunk,
                true,
                &mut ops_r4,
            ));
        }

        let mut ops_r3 = OpCounter::default();
        let mut dec_r3 = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            dec_r3.extend(classify_batch_frozen_r3_ntt_rem_tree(
                &tables,
                &fb,
                &fb_tree_r3,
                &ntt,
                chunk,
                true,
                &mut ops_r3,
            ));
        }

        let mut ops_sb = OpCounter::default();
        let mut dec_sb = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            dec_sb.extend(classify_batch_frozen_r2_schoolbook_rem_tree(
                &tables,
                &fb,
                &fb_tree_sb,
                chunk,
                true,
                &mut ops_sb,
            ));
        }

        let parity =
            l1a_parity && (dec_r4 == dec_l1a) && (dec_r3 == dec_l1a) && (dec_sb == dec_l1a);
        let r4_per = (ops_r4.fpm() as f64) / (cands.len() as f64);
        let r3_per = (ops_r3.fpm() as f64) / (cands.len() as f64);
        let sb_per = (ops_sb.fpm() as f64) / (cands.len() as f64);

        rows.push(ScaledNttRemTreeRow {
            p: curve.p(),
            fb_size: fb.len(),
            batch_size_m: m,
            ntt_primes_used: ntt.num_primes,
            candidates: cands.len(),
            pellet_jacobi_neg1_or_zero: jac_neg_or_zero,
            count_0lp: c0,
            count_deg1_1lp: c1,
            count_deg1_2lp: c2,
            count_quad_1lp: cq,
            exact_100pct_4way_parity: parity,
            r4_harvey_cyclic_ntt_fpm_per_cand: r4_per,
            frozen_r3_ntt_fpm_per_cand: r3_per,
            frozen_r2_schoolbook_fpm_per_cand: sb_per,
            r4_l1a_pellet_addchain_fpm_per_cand: l1a_per,
            speedup_vs_frozen_r2_schoolbook: sb_per / r4_per.max(1e-9),
            speedup_vs_frozen_r3_ntt: r3_per / r4_per.max(1e-9),
        });
    }
    rows
}
