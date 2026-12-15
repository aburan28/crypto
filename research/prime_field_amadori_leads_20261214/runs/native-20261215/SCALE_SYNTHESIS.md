# APS at scale — synthesis (native execution, 2026-12-15)

**Purpose.** Owner request 2026-12-14: extend the Amadori (APS) technique for
prime-field ECDLP and make it actually usable at scale. This synthesis sits
beside the run records in this directory and states, with measured numbers,
where the technique stands and what the path to scale is. Every number is
`[pcc:unverified]` until its claim gates run; extrapolations are labelled as
such. Provenance: source commit `8030a9fc01180a0b83275a28f9065bf7708dbf9d`,
protocol/manifest hashes and exact commands in the run records appended to
`experiments/EXP-AMO-L2-PROTOCOL.md` and `experiments/EXP-AMO-L4-PROTOCOL.md`;
record hashes in `RECORDS.sha256`.

## 1. What the extension is

Two frozen-dossier protocols (PR #8298), executed natively in the root crate
(PR #8311), complementing the standalone runs of PR #8319:

- **L4 — split-`S_3` pair-root hash join** (`src/cryptanalysis/aps_pair_root_join.rs`):
  the exact non-F4 relation finder `S_4 = Res_Y(S_3(x1,x2,Y), S_3(x3,x4,Y))`
  via quadratic roots over `F_p`/`F_{p²}` and a hash join. Removes the 22-bit
  F4 wall that stopped the original APS experiments.
- **L2 — Riemann–Roch `L(4O)` divisor APS** (`src/cryptanalysis/aps_rr_divisor.rs`):
  replaces the partitioned four-coordinate summation system with the degree-4
  norm divisor `N_f = q² − (X³+aX+b)`, `q = αX²+σX+τ`, whose roots are the
  four abscissae; membership `N_f | F_V` becomes four elementary-symmetric
  link equations in three chart parameters plus domain constraints. This
  recovers the `m^m/m!` partition loss and drops one solver variable — the
  algebraic extension of the Amadori single-relation idea.

## 2. Measured state (this run)

**L4 exactness — met.** Toy parity 9/9 PARITY: join == exhaustive affine
oracle, and — for the first time natively — the Split4- and Expanded4-verified
sets equal the oracle too (PR #8319's standalone run had not executed these
comparators). All boundary cases classified; the resultant control passes on
all 256 cross tuples (genuine quadratics; same-x degenerates recorded). The
nine toy base cells reproduce PR #8319's committed bases exactly (unit test
`base_draw_matches_amadori_exp_8319_record`).

**L4 ladder — 18/18 complete, loses to matched rho everywhere as predicted.**
Charged group-ops ratio L4/rho spans 1.35×–117.09× (every cell ≥ 1.0×; the
kill rule never fires). Independent replay 18/18 PASS (recovered scalar ==
custody scalar, `[A]G+[B]Q=O`, `[d]G=Q`, from the fixtures alone). Slopes
(per-replicate log-log OLS across the three rungs, descriptive): balanced
0.595±0.129 (field mul+sq) / 0.552±0.127 (group ops); unequal 0.458±0.191 /
0.417±0.190; rho group ops 0.378±0.041. The ≥0.50 slope expectation is
consistent within the wide three-point uncertainty for both profiles (unequal
point estimates sit below 0.50 but their intervals contain it; PR #8319's
standalone slopes on the same rungs bracket the native ones).

**L2 — exact, but a clean cost negative; lead stopped.** Whole-V parity 9/9
PARITY against the exhaustive C(16,4) oracle (T101: 141/159/146 zero-sum
quadruples; T211: 62/57/62; T1009: 24/11/13), and the per-part verified set
equals both native comparators in all 9 cells. Charged cost vs the better
native arm: 104.3×–111.7× in 9/9 consecutive cells — the predeclared
clean-negative condition (≥1.10× on three consecutive cells) is met, and the
lead's protocol stops here. 99.8% of C_L2 is the F4 row-reduction stage
(75,173 F4 runs at solving degree 10 vs degree 5 for the per-part arms).

## 3. Cost structure and the scale gap

- Fixed-m APS search is Θ(√r) like rho: the MITM/materialization bound (G1)
  is not escaped by fixed arity. Measured L4 ratios confirm the predicted
  loss direction on every cell.
- The dominant practical cost is the **retry factor** — bases drawn per
  verified success. Measured: attempts per success span 1–50 across the 18
  ladder cells and dominate the cold-cost spread (T16 rep1 balanced recovers
  on attempt 1 at 3.05× rho; T16 rep2 unequal needs 50 at 65.46×).
- **L2's lever, measured:** the unordered RR-divisor formulation searches all
  C(s,4)-style subsets instead of one-per-part — on the T101 rep0 cell it
  recovers 141 relations vs the per-part arms' 16 (~8.8× supply, the
  `m^m/m!` partition loss). But the whole-V F4 solve costs ~106× the per-part
  arm, so per relation L2 is ~12× *more* expensive than Split4. The algebraic
  extension is verified exact; the F4 solver is what makes it lose. The draft
  expectation that a ≤1.05× solve would turn the retry reduction into a ~10×
  cold-cost cut is **falsified by measurement** (104–112×), not adjusted.
- **Beyond fixed m:** the theory frontier (aps-prime-field-goals G27–G30)
  gives r^o(1) and r^{1/(m−2)} uniform results, but conditional on the OpenAI
  Boolean-tensor contraction with constants that put the crossover beyond any
  writable input (Dias–Lima: certified time exceeds 2^n unless log₂(n+m) > 10⁹).
  The practical branch is fixed m with native solvers.

## 4. The path to "actually usable at scale" (labelled extrapolation)

1. **Native L2 solver without F4** (the key unlock, now measured as the
   binding constraint): the RR-divisor system needs a decomposition solver
   competitive with the join — the prime-split-graph lane's qq-horner
   pseudogcd machinery is the candidate. Acceptance (corrected by the
   2026-12-15 closure/readback audit, PR #8311 comment): raw-support
   break-even requires the new solver's total charged cost below
   `C_Split4 · N_whole/N_part` — per-relation cost parity with Split4
   (T101 rep0 strict ceiling 27,021,002 recorded units; the looser "within
   ~1.5x Split4 per relation" screen would still be a 50% per-relation
   loss). The audit further shows the per-part L2 F4 row-reduction
   multiplications alone are 48–52x the entire Split4 counter on all nine
   cells, so scope expansion alone cannot make the current F4 engine
   competitive, and deduplicating the recovery checks is not a meaningful
   rescue. Measure at 31–48 bits.
2. **Batched inversion / batched sqrt** in the pair-root join (sqrt is ~half
   the pair-table cost); the ladder ledger's field_inv and sq counts price
   the opportunity per cell.
3. **Retry reduction:** the unequal 4:2:1:1 profile trades pair work against
   yield; the frozen panel measures both profiles at every rung. Cutting the
   retry factor (better relation density per base, or fewer re-draws) attacks
   the dominant measured cost directly.
4. **Crossover hunt:** with the retry factor cut and native solving, APS m=4
   could approach rho at 32–64 bits. The ladder run prices the starting
   point (1.35×–117× rho, median ~20×); the extrapolation to crossover is
   marked as such, not measured.

## 5. Honest limits

- No deployed-curve attack; public toy/synthetic fixtures only.
- No exponent or sub-rho claim from toy cells; the slope fits are three-point
  descriptive fits with wide uncertainty.
- The repo rho reference exposes group-op counters only, so the both-sided
  ratio class is group ops; L4 field work is one-sided and rho field work is
  `null` in the records (declared gap, no cross-class conversion).
- Wall times are diagnostics on a shared, contended host; operation counts
  are the metric.
- The r^o(1) frontier is conditional; nothing here re-proves it.
- No PCC claim, leaderboard row or speed claim is made by this run.