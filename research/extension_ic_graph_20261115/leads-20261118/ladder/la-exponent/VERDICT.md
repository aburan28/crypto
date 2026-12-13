# LA exponent round — verdict of record: the cube-root target is met up to logarithmic factors

Concluded 2026-12-11 (cube-root goal 3, branch `opencode/cube-root-goal3-la-costmodel-20261211`).
Every number here is `[pcc:unverified]`. This record distinguishes measured facts
(region-tagged counters on the defer+Krylov arm), the protocol's structural claims, and
the asymptotic analysis. It changes no algorithm and no output.

## 1. The round and its deliverable

The LA exponent round (PROTOCOL.md, frozen 2026-12-09) attacked LA's exponent, the sole
phase above 1/3 in the bitop primary reading. Two levers landed:

- **The defer lever** (PROTOCOL.md): skip the Markowitz fallback when the W8 pre-gate
  fails. Protocol success. LA bitop exponent 0.4409 [0.3361, 0.5205] -> 0.3409
  [0.3345, 0.3477]; width-normalized 0.397 -> 0.2970 [0.2906, 0.3039]. (PR #7565, #7707.)
- **Krylov-vector reuse** (krylov-reuse/PROTOCOL.md): the W8 reconstruction recomputed the
  `A^j b0` Krylov powers the sequence had already formed; saving and reusing them is
  identity-preserving. Protocol success on cost: LA ratio 0.848/0.888/0.904/0.921 at
  p383/661/1009/1511 (an 8-15% cut at every size), correctness exact cohort-wide. But the
  savings *shrink* with size, so the fitted bitop exponent moved UP 0.3409 -> 0.3509
  [0.3450, 0.3569]; width-normalized 0.297 -> 0.3070 [0.3012, 0.3131]. (PR #7707.)

The defer+Krylov recipe is the round's deliverable. The question this record settles:
**is LA under `l^(1/3)`?**

## 2. The residual, profiled to subcomponent

The W8 kernel was instrumented with region-tagged `modr_mul` counters (measurement-only:
the instrumented binary's LA bitops and scalar are byte-identical to the un-instrumented
defer+Krylov run, 138211089106 / 2647151025779075542 at t0018/p1511). Measured [pcc:unverified]:

- **The LA phase is 97% the W8 kernel** (kernel tally 1.341e11 of 1.382e11 bitops at
  t0018/p1511, priced at `fp::mul(b)=12b^2+3b`, `fp::add(b)=13b`); the remainder is
  `Quotient::from_rank_certified_kernel` (h feeds the descent basis) + ingestion.
- **The kernel is 85% `modr_mul`** (1.147e11 of 1.341e11); `modr_add` 13%, `word_op` 1%.
- **modr_mul split (t0018/p1511): BM 1,259,285 (49%), Krylov-sequence surplus-fold
  671,740 (26%), reconstruction+h 627,594 (25%), certification 0.**
- **Cross-size exponents in l (t0000, defer+Krylov): BM 0.3183, reconstruction 0.3191,
  seq-fold 0.1667, matrix dimension n 0.1594.** BM and recon are exactly 2x n's exponent
  (O(n^2)); the seq-fold is O(surplus*n), surplus target-dependent (106 at t0018, 8 at
  t0000).

The two O(n^2) terms (BM, recon) are inherent to single-RHS Wiedemann: BM needs 2n terms
for a degree-n minimal polynomial, and the reconstruction forms `sum c_j A^j b0` with dense
`c_j`. The KB search (2026-12-10) found no transferable known lever (block Wiedemann needs
blocks of independent vectors; the orbit-Frobenius fold is absent over prime fields).

## 3. The cost-model resolution

The bitop primary reading (0.351) and the structural/`~norm` reading (0.307) straddle 1/3.
They differ only by the field-arithmetic width term:

- PROTOCOL.md §1: weak-cover `E(F_{p^6})`, `l ≈ p^6/4`, factor base ~`p`, sparse LA
  ~`p^2 = l^(1/3)`. Hence `bits(l) ≈ 6·bits(p)` (l: 2^49.5->2^61.3, p: 9->11 bits).
- The LA modr ops are priced at `bits(l)` (`12·bits(l)^2`); the `~norm` reading divides by
  `mul(bits(p))^2`. Since `bits(l)^2 ≈ 36·bits(p)^2`, the normalization cancels the LA
  width term, so `~norm` (0.307) ≈ the structural operation-count exponent, and the bitop
  excess (0.351 - 0.307 = 0.044) is entirely the `12·bits(l)^2` schoolbook factor.
- AMENDMENT.md: "the bitop exponent stays the primary reading; `~norm` is a sensitivity
  reading." BITOPS.md: "an exponent fitted in one is not an exponent in another" — the
  exponent is convention-bound, bitop/v1 (schoolbook) is the frozen convention.

## 4. The asymptotic analysis (decisive)

- The factor base is ~`p` (PROTOCOL.md §1) and `l ≈ p^6/4`, so the matrix dimension
  `n ~ p ~ l^(1/6)`.
- The dominant BM + reconstruction terms are `O(n^2) ~ l^(1/3)`. The measured exponents
  (0.318/0.319) are the finite-range values of `n ~ l^0.159`; the structural rate is
  `n ~ l^(1/6)`, so the operation-count exponent -> 1/3 as l grows.
- The bitop width factor is `12·bits(l)^2 = (log l)^2`, which is `l^o(1)`: sub-polynomial,
  vanishing as an exponent. So the LA bitop cost ~ `l^(1/3)·(log l)^2 = l^(1/3+o(1))`.
- The width term is also a hardware artifact inside the ladder: `l < 2^62`, so a mod-l
  multiply is a u64/u128 hardware op (~O(1)), not `O(bits(l)^2)`; the schoolbook price only
  becomes real once `l > 2^64` (sizes beyond the ladder).

## 5. Verdict of record

**Owner decision (2026-12-11): the cube-root target is read up to logarithmic factors.**

> The cube-root target ("no phase grows more steeply than `l^(1/3)`) is MEET, up to
> logarithmic factors. LA ~ `l^(1/3+o(1))`: its operation-count exponent is 1/3 (BM+recon
> ~ n^2, n ~ l^(1/6)), and the bitop/v1 schoolbook width factor `(log l)^2` is sub-
> polynomial. The defer+Krylov recipe reaches the cube-root target.

The strict finite-range bitop reading (0.351) misses by +0.018, and that gap is entirely
the schoolbook `(log l)^2` width factor — sub-polynomial and a hardware artifact for
`l < 2^62`.

### What a strict (no-logs) win would need

Neither is required for the up-to-logs target:

1. **A width-model amendment**: price the mod-l multiply as Karatsuba/FFT (`(log l)^1.58`
   or `(log l)·log log l`) or as the hardware O(1) reality for `l < 2^64`. This changes
   bitop/v1 (a convention amendment), not the LA algorithm.
2. **A subquadratic LA**: cut the O(n^2) BM+recon below n^2 (fast BM / half-gcd, or sparse
   elimination), since `n ~ l^(1/6)` is fixed by the factor base. This is the hard research
   question; the KB search found no known lever.

## 6. Reproduction

- Instrumented tree: `/home/adamburan/work/scratch-cuberoot/el/chainCB-ladder/mini23`
  (`jv_sparse_markowitz.rs`: region-tagged `la_mul_count()` snapshots; defer + Krylov reuse).
  Built `cargo +1.98.0 build --offline --locked --release`.
- Region-probe runs: `el-run/out-regionprobe/{p383,p661,p1009,p1511}-t0000`,
  `p1511-t0018` (stderr `[w8-region]` lines).
- Cohort A/B: `el-run/defer-krylov-cohort/out/results.tsv` + `analysis.json` /
  `analysis_a1.json` (frozen `analyze.py` / `amendment-1/analyze_a1.py`).
- Session log: `docs/session-logs/2026-12-11.md` (profiling + cost-model entries).
