# NO_GO — classical cube-root ECDLP over prime fields

Date: 2026-12-03. Branch (B) of the campaign goal: a consolidated,
machine-checked negative result. Scope: prime-field short-Weierstrass curves,
general curves (not special embedding degree), classical algorithms,
toy/self-generated instances.

## Result

No classical algorithm with expected time `r^{1/3+o(1)}` was found for the
general prime-field ECDLP. Every technique class attempted is closed by a
machine-checked core, a measurement, or both; the only surviving `r^{1/3}` is
a time-advice tradeoff (`r^{1/3}` time with `r^{2/3}` advice), which is not an
algorithm.

The frontier is explicit. Index calculus with `|FB| = r^{1/m}` and
relation-finding time `T(m)` has total `r^{1/m} T(m)`, so a cube-root total
needs `T(m) = r^{1/3-1/m}`. The fixed-target treewidth technique caps at
`b/4`, so the budget and the cap meet only at `m ≥ 12`, and at `m = 12` the
required `T` is exactly `r^{1/4}`. Every constructed relation network measures
`~1.94b`–`2.25b` (`T ≈ r^{1.94}`–`r^{2.25}`), a gap of roughly 1.7–2.0 in the
exponent. This is a barrier to every known technique, not a proof that no
algorithm exists.

## 1. Accounting

- **Index calculus.** `total = r^{1/m} · T(m)`; cube-root needs
  `T(m) = r^{1/3-1/m}` (`m=4: r^{1/12}`, `m=6: r^{1/6}`, `m=12: r^{1/4}`).
- **Multi-target.** With `N = r^{1/3}` constructed targets the shared table is
  `√(N r) = r^{2/3}` and the per-target walk is `r^{1/3}`; the time to a first
  solution is the table build `r^{2/3}`. Target–target collisions give only
  `t_i - t_j`, known by construction.
- **Advice.** Without advice, a table of `S` known-dlog points plus a walk
  costs `S + r/S ≥ 2√r`; with `r^{2/3}` advice the walk is `r^{1/3}`. The
  `r^{1/3}` is a time–advice tradeoff, not an algorithm.

Lean: `NoGo.ic_split`, `NoGo.window`, `NoGo.door2_shift`,
`NoGo.advice_amgm`, `NoGo.advice_bound`.

## 2. Technique coverage

| # | technique class | closure | machine-checked core | measurement / evidence |
|---|---|---|---|---|
| 1 | index calculus, m-fold | chained S3/S4/S5 width ~2.2b for every m; the true `S_m` degree `2^{m-1}` per variable makes the direct form impractical | `ic_split`, `window` | chained lower 24/25/26 at b=8, 33/34/35 at b=12; S3 direct 21/29; the e3-formula "direct S4" is not S4 (M31 counterexample, `REVIEW_CORRECTION.md`) |
| 2 | treewidth / relation encodings | fixed-target fooling-set cap `b/4`; universal (target-free) rank bound `b/3`; every measured encoding ≥1.94b | `min_le_half`, `fooling_witness`, `support_witness`, `support_combine`, `rectangle_core`, `rank_cap` | xonly-smallx lower 20/27/35/43/51 at b=8/12/16/20/24 (1.94/bit); one b-bit product ≥1.25b+6; exact tw intervals |
| 3 | multi-target walk | constructed targets are affine shifts; collisions give known `t_i - t_j`; no absolute anchor | `door2_shift` | table `r^{2/3}`, walk `r^{1/3}`, first solution `r^{2/3}` |
| 4 | advice-free tradeoff | `S + r/S ≥ 2√r` | `advice_amgm`, `advice_bound` | `r^{1/3}` only with `r^{2/3}` advice |
| 5 | k-tree / birthday | a prime-order group has no nontrivial smaller quotient | `no_small_quotient` | low-bits filter additive only at the random rate (0.244 vs 0.25; 0.069 vs 0.0625) |
| 6 | 3-torsion / 3-isogeny / ℓ-descent | no rational 3-torsion (`3 ∤ r`); ℓ-descent vacuous for `ℓ ∤ r`; rational 3-isogeny injective on `E(F_p)`, preserves `r` | `torsion3_trivial`, `injective_of_ker_pow_three`, `descent_no_digit`, `descent_no_digit_zmod` | Sage b=8/12/16; b=12 p=2053, r=1993, one rational 3-isogeny, order preserved, same k |
| 7 | p-adic / formal group | kernel of reduction has order `p`; a point of prime order `r ≠ p` is not in it | `not_mem_kernel_of_prime_order` | Smart requires `r = p`; xedni closed (Kiltz–Schoof); anomalous curves excluded |
| 8 | theta / trilinear | per-variable degree 2 is Möbius-invariant; total degree is not; the b-bit product remains | `b/4` cap (`min_le_half`) + labelled informal degree reduction | Möbius check 5/5; partial collinearity determinant 20/26 (repeated-point cases excluded; not a complete S3 encoding, `REVIEW_CORRECTION.md`); internal `EXP-028` theta per-variable degree 2 |
| 9 | covers / Prym | transfer-negative search, independent of the time budget | none (search) | prior PRs #3558/#3560/#3561 |
| 10 | MOV / small characteristic | special curves only (embedding degree 3 / small characteristic) | none (scope exclusion) | not applicable to general prime fields |
| 11 | quantum BHT | `r^{1/3}` quantum only | none (scope exclusion) | the goal is classical |
| 12 | prior campaign (factor base, m-fold law, generic identities, SAT/CDCL, digital-box, gadget attribution, all multiplier layouts) | every measured family ≥1.25b; best 1.94b; no uniformity or relation family below `b/3` | treewidth-solver measurements (no Lean formalization) | `subsqrt-oracle-campaign-20261130/IDEAS.md`, barriers appendices A–J |

## 3. What `b/4` is, precisely

The `b/4` is a **fixed-target technique cap**, not a universal lower bound:

- The fooling-set/protocol argument: a treewidth-`t` network gives a protocol
  with at most `2t+2` bits; the fooling set forces `D ≥ min(|I_A|,|I_B|) - 1`,
  so `2t+2 ≥ min(|I_A|,|I_B|)`. The input split gives
  `min(|I_A|,|I_B|) ≤ b/2`, so the best bound this technique yields is
  `t ≥ b/4 - 1/2`. The balanced split achieves `b/4`; the technique does not
  certify `b/4` for an arbitrary split.
- The universal (target-free) relation has the stronger separator-rank bound
  `3t ≥ b` (`rank_cap`), i.e. `t ≥ b/3`. The fixed-target relation is sparse
  (one solution), so the rank/support techniques are vacuous or capped there;
  the fooling set gives `b/4`.
- A cube-root algorithm needs a **construction** with `t ≤ b/4` (time
  `2^{b/4}`), not a lower bound. The measured constructions are `~1.94b`–
  `2.25b`. The gap is the barrier; a proof of impossibility would require a
  stronger lower-bound technique (e.g. the open group-separation lemma for
  `tw ≥ b/2`), which this campaign did not obtain.

## 4. Machine-checked core

`NoGo.lean` (self-contained, Mathlib) has 17 theorems:

| block | theorems |
|---|---|
| index calculus | `ic_split`, `window` |
| treewidth arithmetic | `min_le_half`, `fooling_witness`, `support_witness`, `support_combine`, `rectangle_core`, `rank_cap` |
| multi-target | `door2_shift` |
| advice | `advice_amgm`, `advice_bound` |
| no quotient | `no_small_quotient` |
| 3-torsion / descent / isogeny | `torsion3_trivial`, `injective_of_ker_pow_three`, `descent_no_digit`, `descent_no_digit_zmod` |
| p-adic | `not_mem_kernel_of_prime_order` |

Axiom audit (`nogo_audit.log`): every theorem depends only on
`[propext, Classical.choice, Quot.sound]` (and `door2_shift` only on
`[propext]`); no `sorryAx`.

**Honest boundary.** The Lean theorems formalize the arithmetic and group-
theoretic cores; the treewidth-to-protocol step, the geometric identification
of the reduction kernel, the theta degree reduction, and the search negatives
are prose (clearly labelled), not formalized. The measurements are empirical,
at b ≤ 24, with slopes extrapolated. No claim of impossibility is made.

## 5. What would reopen the door

1. A relation construction at the `b/4` frontier (closing a ~1.7–2.0 exponent
   gap), e.g. a fundamentally narrower m-fold relation for `m ≥ 12`.
2. An advice-free absolute anchor beating `S + r/S`, or a multi-target walk
   whose collisions yield absolute rather than relative logs.
3. A non-degree-2 structure that avoids b-bit products — but the group law is
   nonlinear in every coordinate system, and per-variable degree 2 is
   Möbius-invariant, so this would require a genuinely new representation
   principle.
4. For an impossibility proof: the open group-separation lemma
   (`|I_S| = 0`), which would upgrade the separator-rank bound to `tw ≥ b/2`.

## 6. Reproduction

```
# Lean
cd /Volumes/SSD990-2/companion-repos/crypto-lean
lake env lean <this-dir>/NoGo.lean
cat NoGo.lean nogo_audit_checks.lean > /tmp/nogo_audit.lean
lake env lean /tmp/nogo_audit.lean

# measurements (from the crypto worktree root)
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin tensor-treewidth -- --bits 8,12 \
  --relations chained-s3-smallx,chained-s4-smallx,chained-s5-smallx \
  --multipliers schoolbook --minfill-max-bits 12 --validate-max-bits 0 \
  --out results/chained_sweep.json
cargo run --release --bin semantic-control
```

The `semantic-control` binary is the Rust S4/collinearity control. The theta
and 3-torsion checks are historical Sage/Python sanity outputs (see
`RUST_PIPELINE.md`); the closures are theorem-level arguments and the active
pipeline does not call them.

## 7. Artifacts

This directory: `BARRIER.md`, `DOORS.md`, `TORSION3.md`, `THETA.md`,
`CLOSURES.md`, `NO_GO.md`, `NoGo.lean`, `CubeRootBarrier.lean`,
`nogo_audit.log`, `semantic_control_rust.log`, `RUST_PIPELINE.md`,
historical `torsion3_check.sage/.log`, `theta_mobius_check.py/.log`,
`results/` at the worktree root (census, chained sweep, direct e3-formula,
partial collinearity). Prior campaign:
`research/barriers_20261201/` (appendices A–J, `Obstruction.lean`,
`RectangleLemma.lean`). Committed and pushed on
`research/technique-caps-20261202`; PR #6690 (`isogeny-labs/crypto`).
