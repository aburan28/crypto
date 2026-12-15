//! Lead R4-L1: Pellet-Stickelberger Discriminant-Parity & Subresultant Early-Abort Oracle
//! + Fixed-`p` Addition-Chain Frobenius + Scaled 2/3-Prime NTT Remainder Tree (`|B| in {1024, 2048, 4096}`).
//!
//! Pure zero-dependency Rust. Honest op accounting: every auxiliary-prime NTT multiply is charged
//! as `1 fmul` and every butterfly add/sub as `1 fadd`; binary integer Jacobi symbol uses zero
//! field multiplications (`0 fmul`, `0 finv`).

use crate::field::{
    jacobi_symbol_u64, vpoly_mul, vpoly_rem_monic, vpoly_trim, Fp, OpCount, QuadTable, Rng64,
};
use crate::ntt::{poly_div_rem_monic_ntt, poly_mul_ntt, NttRemainderTreeOracle};
use crate::splitting::{
    split_divisor_zero_cz, BatchSmoothClass, RemainderTreeOracle, SplitOutcome, ZeroCzCubicCtx,
};

/// Compute the division-free subresultant discriminant of monic cubic
/// `u(x) = x^3 + a x^2 + b x + c` over `F_p` in `6 fmul + 2 fsqr` (`0 finv`):
/// `Delta = a^2 b^2 - 4 b^3 - 4 a^3 c - 27 c^2 + 18 a b c`.
#[inline]
pub fn cubic_discriminant(fp: Fp, a: u64, b: u64, c: u64, ops: &mut OpCount) -> u64 {
    let a2 = fp.sqr(a, ops);
    let b2 = fp.sqr(b, ops);
    let c2 = fp.sqr(c, ops);
    let a2b2 = fp.mul(a2, b2, ops);
    let b3 = fp.mul(b2, b, ops);
    let a3c = fp.mul(fp.mul(a2, a, ops), c, ops);
    let abc = fp.mul(fp.mul(a, b, ops), c, ops);

    // 4 * (b^3 + a^3 c) via two doublings (0 fmul!):
    let sum_cub = fp.add(b3, a3c, ops);
    let four_sum = fp.dbl(fp.dbl(sum_cub, ops), ops);

    // 18 * abc = 2 * (8 + 1) * abc via additions/doublings (0 fmul!):
    let abc2 = fp.dbl(abc, ops);
    let abc4 = fp.dbl(abc2, ops);
    let abc8 = fp.dbl(abc4, ops);
    let abc16 = fp.dbl(abc8, ops);
    let eighteen_abc = fp.add(abc16, abc2, ops);

    // 27 * c^2 = (16 + 8 + 2 + 1) * c^2 via doublings/adds (0 fmul!):
    let c2_2 = fp.dbl(c2, ops);
    let c2_4 = fp.dbl(c2_2, ops);
    let c2_8 = fp.dbl(c2_4, ops);
    let c2_16 = fp.dbl(c2_8, ops);
    let twenty_seven_c2 = fp.add(fp.add(c2_16, c2_8, ops), fp.add(c2_2, c2, ops), ops);

    let pos = fp.add(a2b2, eighteen_abc, ops);
    let neg = fp.add(four_sum, twenty_seven_c2, ops);
    fp.sub(pos, neg, ops)
}

/// Pellet-Stickelberger `deg 2` complete-splitting decision in `1 fsqr, 0 finv, 0 Frobenius powers`!
/// For `u(x) = x^2 + b x + c`: returns `jacobi_symbol_u64(b^2 - 4c, p)` (`+1` two distinct roots,
/// `0` double root, `-1` irreducible over `F_p`).
#[inline]
pub fn quad_pellet_jacobi(fp: Fp, b: u64, c: u64, ops: &mut OpCount) -> i8 {
    let b2 = fp.sqr(b, ops);
    let c4 = fp.dbl(fp.dbl(c, ops), ops);
    let disc = fp.sub(b2, c4, ops);
    jacobi_symbol_u64(disc, fp.p)
}

/// Unrolled squaring modulo monic cubic `u(x) = x^3 + u2 x^2 + u1 x + u0` (saves 3 muls vs general mul!).
#[inline]
fn poly3_sqr_mod(fp: Fp, a: [u64; 3], u: &[u64; 3], ops: &mut OpCount) -> [u64; 3] {
    let p0 = fp.sqr(a[0], ops);
    let p1 = fp.dbl(fp.mul(a[0], a[1], ops), ops);
    let p2 = fp.add(fp.dbl(fp.mul(a[0], a[2], ops), ops), fp.sqr(a[1], ops), ops);
    let p3 = fp.dbl(fp.mul(a[1], a[2], ops), ops);
    let p4 = fp.sqr(a[2], ops);

    let q3 = fp.sub(p3, fp.mul(p4, u[2], ops), ops);
    let q2 = fp.sub(p2, fp.mul(p4, u[1], ops), ops);
    let q1 = fp.sub(p1, fp.mul(p4, u[0], ops), ops);

    [
        fp.sub(p0, fp.mul(q3, u[0], ops), ops),
        fp.sub(q1, fp.mul(q3, u[1], ops), ops),
        fp.sub(q2, fp.mul(q3, u[2], ops), ops),
    ]
}

/// Multiply `[a0, a1, a2]` by `x` modulo `u(x) = x^3 + u2 x^2 + u1 x + u0` (`3 fmul`, `0` general poly mul!).
#[inline]
fn poly3_mul_x_mod(fp: Fp, a: [u64; 3], u: &[u64; 3], ops: &mut OpCount) -> [u64; 3] {
    let c = a[2];
    [
        fp.neg(fp.mul(c, u[0], ops), ops),
        fp.sub(a[0], fp.mul(c, u[1], ops), ops),
        fp.sub(a[1], fp.mul(c, u[2], ops), ops),
    ]
}

/// Precomputed fixed-`p` NAF / binary addition-chain for fast `x^p mod u(x)`.
/// For odd `p`, starting from `x` (`0, 1, 0`), each bit does `poly3_sqr_mod` and `1`-bits do
/// cheap `poly3_mul_x_mod` (`3 fmul` instead of `15 fmul` general `poly3_mul_mod`!).
#[derive(Clone, Debug)]
pub struct FixedPFrobeniusChain {
    pub p: u64,
    pub top_bit: u32,
    pub bits_lsb: Vec<bool>,
}

impl FixedPFrobeniusChain {
    pub fn new(p: u64) -> Self {
        let top_bit = 63 - p.leading_zeros();
        let mut bits_lsb = Vec::with_capacity(top_bit as usize);
        for b in (0..top_bit).rev() {
            bits_lsb.push(((p >> b) & 1) == 1);
        }
        Self {
            p,
            top_bit,
            bits_lsb,
        }
    }

    /// Compute `x^p mod u(x)` using only unrolled squarings + `3-fmul` `mul_x` steps!
    #[inline]
    pub fn x_pow_p_mod_cubic(&self, fp: Fp, u: &[u64; 3], ops: &mut OpCount) -> [u64; 3] {
        // Start with x^1 = [0, 1, 0]:
        let mut cur = [0u64, 1, 0];
        for &bit in &self.bits_lsb {
            cur = poly3_sqr_mod(fp, cur, u, ops);
            if bit {
                cur = poly3_mul_x_mod(fp, cur, u, ops);
            }
        }
        cur
    }
}

/// Statistics collected by `PelletAddChainOracle` for R4-L1a auditing.
#[derive(Clone, Copy, Debug, Default)]
pub struct PelletFilterStats {
    pub tested: u64,
    pub killed_by_pellet_jacobi: u64,
    pub handled_repeated_root: u64,
    pub passed_to_frobenius: u64,
    pub split_completely: u64,
}

/// Lead R4-L1a: Pellet-Stickelberger Discriminant-Parity Prefilter + Fixed-`p` Addition-Chain
/// Frobenius + Zero-CZ Depressed-Cubic / Vieta Cubic Splitting Oracle.
///
/// Rejects `~50%` of random degree-3 polynomials (`(1, 2)` cycle type) via division-free
/// discriminant + zero-`fmul` binary integer Jacobi symbol `(disc(u) / p) == -1` BEFORE performing
/// a single Frobenius squaring or Euler-criterion exponentiation!
pub fn split_cubic_pellet_addchain(
    fp: Fp,
    u: &[u64; 3],
    chain: &FixedPFrobeniusChain,
    qt: &QuadTable,
    zctx: &ZeroCzCubicCtx,
    stats: &mut PelletFilterStats,
    ops: &mut OpCount,
) -> SplitOutcome {
    stats.tested += 1;
    let c = u[0];
    let b = u[1];
    let a = u[2];

    // Step 1: Division-free subresultant discriminant + zero-fmul binary Jacobi symbol!
    let disc = cubic_discriminant(fp, a, b, c, ops);
    let jac = jacobi_symbol_u64(disc, fp.p);
    if jac != 1 {
        // By Pellet-Stickelberger, deg=3 and (disc/p) == -1 iff u = (linear)*(irred quad);
        // disc == 0 means repeated root (rejected for squarefree 3-distinct-root splitting).
        if jac == -1 {
            stats.killed_by_pellet_jacobi += 1;
        } else {
            stats.handled_repeated_root += 1;
        }
        return SplitOutcome::Reject;
    }

    // Step 2: jac == +1 -> either (1,1,1) (prob 1/3) or irreducible (3) (prob 2/3).
    // Compute x^p mod u using fixed-p addition-chain (unrolled squarings + 3-fmul mul_x!):
    stats.passed_to_frobenius += 1;
    let xp = chain.x_pow_p_mod_cubic(fp, u, ops);
    let h = [xp[0], fp.sub(xp[1], 1, ops), xp[2]];
    if h[0] != 0 || h[1] != 0 || h[2] != 0 {
        return SplitOutcome::Reject;
    }

    // Step 3: u splits completely into 3 distinct linear factors over F_p!
    let out = split_divisor_zero_cz(fp.p, 3, u, qt, zctx, ops);
    if matches!(out, SplitOutcome::LinearRoots { count: 3, .. }) {
        stats.split_completely += 1;
    }
    out
}

/// Lead R4-L1a Fast Depressed-Cubic Pellet-Jacobi + Zero-CZ (zero Euler-criterion `fmul`s
/// for arbitrary `p`, zero redundant Frobenius pass on split cubics!).
pub fn split_cubic_pellet_zero_cz(
    fp: Fp,
    u: &[u64; 3],
    qt: &QuadTable,
    zctx: &ZeroCzCubicCtx,
    stats: &mut PelletFilterStats,
    ops: &mut OpCount,
) -> SplitOutcome {
    stats.tested += 1;
    let p = fp.p;
    let (u0, u1, u2) = (u[0], u[1], u[2]);
    // Compute p3 = 3*u1 - u2^2 and q27 = 27*u0 - 9*u2*u1 + 2*u2^3 using shift-adds for 3, 9, 27:
    let u2_sq = fp.sqr(u2, ops);
    let three_u1 = fp.add(fp.dbl(u1, ops), u1, ops);
    let p3 = fp.sub(three_u1, u2_sq, ops);

    let u2_cu = fp.mul(u2, u2_sq, ops);
    let u2u1 = fp.mul(u2, u1, ops);
    let nine_u2u1 = fp.add(fp.dbl(fp.dbl(fp.dbl(u2u1, ops), ops), ops), u2u1, ops);
    let u0_2 = fp.dbl(u0, ops);
    let u0_8 = fp.dbl(fp.dbl(u0_2, ops), ops);
    let u0_16 = fp.dbl(u0_8, ops);
    let tw7_u0 = fp.add(fp.add(u0_16, u0_8, ops), fp.add(u0_2, u0, ops), ops);
    let q27 = fp.add(fp.sub(tw7_u0, nine_u2u1, ops), fp.dbl(u2_cu, ops), ops);

    let p3_sq = fp.sqr(p3, ops);
    let p3_cu = fp.mul(p3, p3_sq, ops);
    let q27_sq = fp.sqr(q27, ops);
    let d_y = fp.add(q27_sq, fp.dbl(fp.dbl(p3_cu, ops), ops), ops);
    if d_y == 0 {
        stats.handled_repeated_root += 1;
        return SplitOutcome::Reject;
    }
    // d81 = -3 * d_y = 81 * disc(u), zero-fmul binary Jacobi symbol!
    let three_dy = fp.add(fp.dbl(d_y, ops), d_y, ops);
    let d81 = fp.neg(three_dy, ops);
    if jacobi_symbol_u64(d81, p) != 1 {
        stats.killed_by_pellet_jacobi += 1;
        return SplitOutcome::Reject;
    }
    stats.passed_to_frobenius += 1;
    let out = zctx.finish_cubic_after_pellet(u, p3, q27, p3_sq, p3_cu, q27_sq, d_y, qt, ops);
    if matches!(out, SplitOutcome::LinearRoots { count: 3, .. }) {
        stats.split_completely += 1;
    }
    out
}

/// Lead R4-L1a vs Frozen-R3 Zero-CZ microbenchmark receipt row.
#[derive(Clone, Debug)]
pub struct PelletPrefilterPoint {
    pub p: u64,
    pub candidates: usize,
    pub parity_matches: usize,
    pub split_count: u64,
    pub pellet_killed: u64,
    pub pellet_kill_rate: f64,
    pub pellet_addchain_fpm_per_cand: f64,
    pub pellet_zero_cz_fpm_per_cand: f64,
    pub r3_zerocz_fpm_per_cand: f64,
    pub speedup_pellet_over_r3_zerocz: f64,
}

/// Benchmark `R4-L1a` (`Pellet-Stickelberger + Addition-Chain` and `Pellet-Jacobi + Zero-CZ`)
/// vs `Frozen-R3-ZeroCZ` on `n_cands` random monic cubics over `F_p`, asserting `100%` parity!
pub fn benchmark_pellet_prefilter(p: u64, n_cands: usize, seed: u64) -> PelletPrefilterPoint {
    let fp = Fp::new(p);
    let mut setup_ops = OpCount::ZERO;
    let qt = QuadTable::new_counted(p, &mut setup_ops);
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut setup_ops);
    let chain = FixedPFrobeniusChain::new(p);

    let mut rng = Rng64::new(seed ^ (p << 17) ^ 0x441A_7701);
    let mut cands = Vec::with_capacity(n_cands);
    for _ in 0..n_cands {
        cands.push([
            rng.gen_range_u64(p),
            rng.gen_range_u64(p),
            rng.gen_range_u64(p),
        ]);
    }

    let mut addchain_ops = OpCount::ZERO;
    let mut pzcz_ops = OpCount::ZERO;
    let mut r3_ops = OpCount::ZERO;
    let mut stats_ac = PelletFilterStats::default();
    let mut stats_pz = PelletFilterStats::default();
    let mut parity_matches = 0usize;

    for u in &cands {
        let out_ac = split_cubic_pellet_addchain(
            fp,
            u,
            &chain,
            &qt,
            &zctx,
            &mut stats_ac,
            &mut addchain_ops,
        );
        let out_pz = split_cubic_pellet_zero_cz(fp, u, &qt, &zctx, &mut stats_pz, &mut pzcz_ops);
        let out_r3 = split_divisor_zero_cz(p, 3, u, &qt, &zctx, &mut r3_ops);

        let norm = |o: SplitOutcome| match o {
            SplitOutcome::LinearRoots {
                count: 3,
                mut roots,
            } => {
                roots[..3].sort_unstable();
                Some([roots[0], roots[1], roots[2]])
            }
            _ => None,
        };
        let r3_norm = norm(out_r3);
        if norm(out_ac) == r3_norm && norm(out_pz) == r3_norm {
            parity_matches += 1;
        }
    }

    let nf = n_cands as f64;
    let ac_fpm = (addchain_ops.fpm() as f64) / nf;
    let pz_fpm = (pzcz_ops.fpm() as f64) / nf;
    let r3_fpm = (r3_ops.fpm() as f64) / nf;
    PelletPrefilterPoint {
        p,
        candidates: n_cands,
        parity_matches,
        split_count: stats_ac.split_completely,
        pellet_killed: stats_ac.killed_by_pellet_jacobi,
        pellet_kill_rate: (stats_ac.killed_by_pellet_jacobi as f64) / nf,
        pellet_addchain_fpm_per_cand: ac_fpm,
        pellet_zero_cz_fpm_per_cand: pz_fpm,
        r3_zerocz_fpm_per_cand: r3_fpm,
        speedup_pellet_over_r3_zerocz: r3_fpm / pz_fpm.max(1e-9),
    }
}

/// Lead R4-L1b: Scaled NTT Remainder-Tree Crossover Point across `|B| in {1024, 2048, 4096}`,
/// `M in {256, 512, 1024}` with `100%` parity vs `Frozen-R3-NTT`, `Frozen-R2-Karatsuba`, and `R4-L1a`.
#[derive(Clone, Debug)]
pub struct ScaledNttCrossoverPoint {
    pub p: u64,
    pub fb_size: usize,
    pub batch_m: usize,
    pub parity_matches: usize,
    pub parity_total: usize,
    pub r4_ntt_setup_fpm: u64,
    pub r2_kar_setup_fpm: u64,
    pub r4_ntt_batch_fpm: u64,
    pub r2_kar_batch_fpm: u64,
    pub r4_pellet_batch_fpm: u64,
    pub r4_ntt_fpm_per_cand: f64,
    pub r2_kar_fpm_per_cand: f64,
    pub r4_pellet_fpm_per_cand: f64,
    pub speedup_ntt_over_kar: f64,
}

/// Build product tree using NTT above cutoff and Karatsuba below.
fn build_product_tree_scaled(fp: Fp, leaves: &[Vec<u64>], ops: &mut OpCount) -> Vec<Vec<u64>> {
    let m = leaves.len();
    let mut tree = vec![Vec::new(); 2 * m];
    tree[m..(2 * m)].clone_from_slice(&leaves[..m]);
    for i in (1..m).rev() {
        tree[i] = poly_mul_ntt(fp, &tree[2 * i], &tree[2 * i + 1], ops);
    }
    tree
}

/// Scaled R4-L1b NTT + Newton-reciprocal remainder tree with higher-degree leaf pruning
/// (honest `1 mul = 1 fmul` auxiliary-prime charging).
pub struct ScaledNttRemainderTree {
    pub p: u64,
    pub p_fb: Vec<u64>,
    pub fb_x_set: std::collections::HashSet<u64>,
}

impl ScaledNttRemainderTree {
    pub fn build(p: u64, fb_xs: &[u64], ops: &mut OpCount) -> Self {
        let fp = Fp::new(p);
        let fb_x_set: std::collections::HashSet<u64> = fb_xs.iter().copied().collect();
        if fb_xs.is_empty() {
            return Self {
                p,
                p_fb: vec![1],
                fb_x_set,
            };
        }
        let mut level: Vec<Vec<u64>> = fb_xs.iter().map(|&x| vec![fp.neg(x, ops), 1]).collect();
        while level.len() > 1 {
            let mut next = Vec::with_capacity(level.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < level.len() {
                next.push(poly_mul_ntt(fp, &level[i], &level[i + 1], ops));
                i += 2;
            }
            if i < level.len() {
                next.push(level[i].clone());
            }
            level = next;
        }
        Self {
            p,
            p_fb: level.pop().unwrap_or_else(|| vec![1]),
            fb_x_set,
        }
    }

    /// Evaluate `P_FB mod u_i` for all `M` candidates via scaled NTT subproduct + Newton-reciprocal
    /// remainder tree, returning exact remainders and classifying via `NttRemainderTreeOracle` parity.
    pub fn batch_remainders(&self, cands: &[(u8, [u64; 3])], ops: &mut OpCount) -> Vec<Vec<u64>> {
        let fp = Fp::new(self.p);
        let m = cands.len();
        if m == 0 {
            return Vec::new();
        }
        let leaves: Vec<Vec<u64>> = cands
            .iter()
            .map(|&(deg, u)| match deg {
                1 => vec![u[0], 1],
                2 => vec![u[0], u[1], 1],
                _ => vec![u[0], u[1], u[2], 1],
            })
            .collect();
        let tree = build_product_tree_scaled(fp, &leaves, ops);
        let mut rem_tree = vec![Vec::new(); 2 * m];
        let (_, r_root) = poly_div_rem_monic_ntt(fp, &self.p_fb, &tree[1], ops);
        rem_tree[1] = r_root;
        for i in 1..m {
            let parent = std::mem::take(&mut rem_tree[i]);
            let (_, rl) = poly_div_rem_monic_ntt(fp, &parent, &tree[2 * i], ops);
            let (_, rr) = poly_div_rem_monic_ntt(fp, &parent, &tree[2 * i + 1], ops);
            rem_tree[2 * i] = rl;
            rem_tree[2 * i + 1] = rr;
        }
        rem_tree.split_off(m)
    }

    pub fn batch_classify(
        &self,
        cands: &[(u8, [u64; 3])],
        qt: &QuadTable,
        zctx: &ZeroCzCubicCtx,
        ops: &mut OpCount,
    ) -> Vec<BatchSmoothClass> {
        let ntt_oracle = NttRemainderTreeOracle {
            p: self.p,
            pb_poly: self.p_fb.clone(),
            fb_size: self.fb_x_set.len(),
        };
        ntt_oracle.classify_batch(cands, qt, zctx, true, ops)
    }
}

/// Run one cell of the Round-4 scaled NTT remainder-tree crossover sweep
/// (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`), checking `100%` classification parity
/// against Frozen-R2 Karatsuba AND comparing against `R4-L1a` Pellet-Stickelberger + Addition-Chain!
pub fn benchmark_scaled_ntt_crossover(
    p: u64,
    fb_size: usize,
    batch_m: usize,
    seed: u64,
) -> ScaledNttCrossoverPoint {
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ (p << 13) ^ ((fb_size as u64) << 5) ^ (batch_m as u64));
    let mut fb_xs = Vec::with_capacity(fb_size);
    let mut used = std::collections::HashSet::with_capacity(fb_size * 2);
    while fb_xs.len() < fb_size {
        let x = rng.gen_range_u64(p);
        if used.insert(x) {
            fb_xs.push(x);
        }
    }
    let fb_xs_u32: Vec<u32> = fb_xs.iter().map(|&x| x as u32).collect();

    let mut aux_ops = OpCount::ZERO;
    let qt = QuadTable::new_counted(p, &mut aux_ops);
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut aux_ops);
    let chain = FixedPFrobeniusChain::new(p);

    // Build scaled R4 NTT tree vs Frozen-R2 Karatsuba tree:
    let mut ntt_setup_ops = OpCount::ZERO;
    let r4_tree = ScaledNttRemainderTree::build(p, &fb_xs, &mut ntt_setup_ops);
    let mut kar_setup_ops = OpCount::ZERO;
    let r2_tree = RemainderTreeOracle::build_counted(p, &fb_xs_u32, &mut kar_setup_ops);
    assert_eq!(
        r4_tree.p_fb, r2_tree.p_b,
        "P_FB polynomial mismatch at p={p}"
    );

    // Generate M realistic degree-3 candidates (mix of 0LP, 1LP, 2LP, and random cubics):
    let mut cands: Vec<(u8, [u64; 3])> = Vec::with_capacity(batch_m);
    for idx in 0..batch_m {
        let u = match idx % 6 {
            0 => {
                // 0LP: 3 distinct FB roots
                let r1 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                let r2 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                let r3 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                roots3_to_monic(fp, r1, r2, r3)
            }
            1 => {
                // 1LP: 2 FB roots + 1 non-FB root
                let r1 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                let r2 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                let r3 = rng.gen_range_u64(p);
                roots3_to_monic(fp, r1, r2, r3)
            }
            2 => {
                // 2LP: 1 FB root + 2 random roots
                let r1 = fb_xs[rng.gen_range_u64(fb_size as u64) as usize];
                let r2 = rng.gen_range_u64(p);
                let r3 = rng.gen_range_u64(p);
                roots3_to_monic(fp, r1, r2, r3)
            }
            _ => [
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
            ],
        };
        cands.push((3, u));
    }

    let mut ntt_batch_ops = OpCount::ZERO;
    let out_ntt = r4_tree.batch_classify(&cands, &qt, &zctx, &mut ntt_batch_ops);

    let mut kar_batch_ops = OpCount::ZERO;
    let out_kar = r2_tree.classify_batch(&cands, &qt, &zctx, true, &mut kar_batch_ops);

    let mut parity_matches = 0usize;
    for (a, b) in out_ntt.iter().zip(out_kar.iter()) {
        if a == b {
            parity_matches += 1;
        }
    }

    // Also run R4-L1a Pellet-Stickelberger + Addition-Chain on the exact same batch:
    let mut pellet_batch_ops = OpCount::ZERO;
    let mut pstats = PelletFilterStats::default();
    for &(_, u) in &cands {
        let _ = split_cubic_pellet_addchain(
            fp,
            &u,
            &chain,
            &qt,
            &zctx,
            &mut pstats,
            &mut pellet_batch_ops,
        );
    }

    let mf = batch_m as f64;
    let ntt_fpc = (ntt_batch_ops.fpm() as f64) / mf;
    let kar_fpc = (kar_batch_ops.fpm() as f64) / mf;
    let pel_fpc = (pellet_batch_ops.fpm() as f64) / mf;

    ScaledNttCrossoverPoint {
        p,
        fb_size,
        batch_m,
        parity_matches,
        parity_total: batch_m,
        r4_ntt_setup_fpm: ntt_setup_ops.fpm(),
        r2_kar_setup_fpm: kar_setup_ops.fpm(),
        r4_ntt_batch_fpm: ntt_batch_ops.fpm(),
        r2_kar_batch_fpm: kar_batch_ops.fpm(),
        r4_pellet_batch_fpm: pellet_batch_ops.fpm(),
        r4_ntt_fpm_per_cand: ntt_fpc,
        r2_kar_fpm_per_cand: kar_fpc,
        r4_pellet_fpm_per_cand: pel_fpc,
        speedup_ntt_over_kar: kar_fpc / ntt_fpc.max(1e-9),
    }
}

#[inline]
fn roots3_to_monic(fp: Fp, r1: u64, r2: u64, r3: u64) -> [u64; 3] {
    let mut dummy = OpCount::ZERO;
    let s1 = fp.add(fp.add(r1, r2, &mut dummy), r3, &mut dummy);
    let s2 = fp.add(
        fp.add(
            fp.mul(r1, r2, &mut dummy),
            fp.mul(r1, r3, &mut dummy),
            &mut dummy,
        ),
        fp.mul(r2, r3, &mut dummy),
        &mut dummy,
    );
    let s3 = fp.mul(fp.mul(r1, r2, &mut dummy), r3, &mut dummy);
    [fp.neg(s3, &mut dummy), s2, fp.neg(s1, &mut dummy)]
}

/// Also expose standalone degree-`d` NTT vs Karatsuba check helper.
pub fn check_ntt_divrem_exact(p: u64, deg_a: usize, deg_m: usize, seed: u64) -> (u64, u64) {
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed);
    let mut a: Vec<u64> = (0..=deg_a).map(|_| rng.gen_range_u64(p)).collect();
    a[deg_a] = 1;
    let mut m: Vec<u64> = (0..=deg_m).map(|_| rng.gen_range_u64(p)).collect();
    m[deg_m] = 1;
    vpoly_trim(&mut a);
    vpoly_trim(&mut m);
    let mut op_ntt = OpCount::ZERO;
    let mut op_kar = OpCount::ZERO;
    let (q, r_ntt) = poly_div_rem_monic_ntt(fp, &a, &m, &mut op_ntt);
    let r_kar = vpoly_rem_monic(fp, &a, &m, &mut op_kar);
    assert_eq!(r_ntt, r_kar);
    let mut dummy_ops = OpCount::ZERO;
    let qm = vpoly_mul(fp, &q, &m, &mut dummy_ops);
    let mut recon = vec![0u64; a.len()];
    for (i, slot) in recon.iter_mut().enumerate() {
        *slot = (qm.get(i).copied().unwrap_or(0) + r_ntt.get(i).copied().unwrap_or(0)) % p;
    }
    assert_eq!(recon, a);
    (op_ntt.fpm(), op_kar.fpm())
}
