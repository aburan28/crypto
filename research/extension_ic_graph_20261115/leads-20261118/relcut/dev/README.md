# relcut: an identity-preserving cut in relation collection (dev, not frozen)

Status: **dev, not frozen**. Dev record, 2026-12-04 (cube-root item 3). Every number here is
[pcc:unverified]. There is no protocol, nonce or frozen build. A forked agent produced it in scratch
and committed only this record, the patch, the build/run scripts and a small `compare.json`.

## Outcome in one paragraph

The relation-collection candidate loop inverts one `F_{p^2}` element per peeled small point, to form
`y = -a(x)/c(x)` for the ordinate check `y == +-b.y`. Because `c(x) != 0` is already asserted, the
same decision is `-a(x) == +-b.y*c(x)` by one cross-multiplication and no inverse. This is the exact
no-inverse form that `check_equation` already uses to re-bind the same point (`a(x)+den*y == 0`). The
prototype (`CROSSMUL=1`) removes the inversion. On two p1009 targets (l1c1-cost frozen inputs, t0000
and t0001) the counted relations-phase bitops drop by 1.40% and 1.56% respectively (R_relations
0.986, 0.984; mean 0.985), and the result is identity-preserving: the accepted relation set, the
factor base, `D_exact` and the whole `dexact.jsonl` are byte-identical to the frozen qsplit baseline,
which arm A reproduces exactly. This is a measured, modest reduction over the current baseline, not a
relabelling [pcc:unverified]. It does not approach the 0.93–0.94 of a full merged round; it is a small
component saving that stacks on them.

## 0. Baseline, blockers, method

- **Baseline.** The current merged relation-collection chain is
  `relroots -> frobsplit -> invtab -> fdsq -> lasmall -> divlead -> quadtab -> fqkara -> qsplit`
  (SUMMARY.md rounds 9–15 and the qsplit/fqkara lanes), not the raw l1c1-cost source. Each stage is a
  runtime-gated patch over the assembled l1c1-cost mini23 tree; the baseline is all ten flags on
  (`RELROOTS FROBSPLIT INVTAB FDSQ LASMALL DIVLEAD QUADTAB FQKARA QSPLIT DEGSKIP`). `build.sh` applies
  the chain, then `crossmul.py`, and builds one `l1c1_cost` binary; with `CROSSMUL` unset it reproduces
  the frozen qsplit relations-phase bitops to the byte (`compare.json`, `A_equals_frozen_qsplit`).
- **Blockers.** research-kb and the lead atlas are unreachable from this runtime: `scripts/research-kb`
  finds no executable and the atlas tool is not present. No `source_id` was recorded. Novelty is based
  only on SUMMARY.md and this lane. The repository search found no prior cross-multiplication cut of the
  candidate ordinate check; `invtab` (round 11) removed a different inversion, the line sieve's batched
  `1/(2a)`, not the per-candidate peeling inverse.
- **Method.** `prepare PUBLIC CS DIR` runs Run50's deferred-pairs collection and emits per-phase
  `diagnostic_priced_bitops` (bitop/v1). Relations-phase counts are produced regardless of the `counted`
  cargo feature, so a frozen-config build suffices. The structural sub-stage profile below reuses a
  prior profiling instrument found in session scratch (`prof5`, a divlead-baseline run on t0000); its
  stage totals are divlead, pre-quadtab/fqkara/qsplit, and are labelled as such.

## 1. Where the 69% sits (op breakdown)

Relation collection is 62% of the qsplit end-to-end lower bound (qsplit run README). The `prepare`
pipeline splits into three mul-dominated centres plus the rank check. From the `prof5` profile
(divlead baseline, t0000; stage totals in bitop/v1), the top level is:

| Stage | bitops (divlead t0000) | share | what it is |
|---|---:|---:|---|
| candidate | 4.20e11 | 33% | per-candidate check: norm/setup, peel, screen, split, check_equation |
| lines_for_b | 4.04e11 | 31% | line enumeration: `Im(B^2 h)`, factor `G` (DDF/Frobenius) |
| sieve | 3.07e11 | 24% | per-line hit finding (forward-difference tables) |
| rank_check | 1.05e11 | 8% | incremental kernel rank |
| b+hints, shared_for_b | 5.2e10 | 4% | per-`b` setup |

Within **candidate** (divlead t0000):

| Sub-stage | bitops | what it is |
|---|---:|---|
| c2_split (quartic Frobenius) | 1.56e11 | `x^p`, `x^{p^2}`, EDF `r^{(p^2-1)/2}` mod the quartic |
| c3_check (check_equation) | 1.52e11 | norm identity `a^2 - c^2 h`, support factorisation, Mumford remainders |
| c1_roots (peel + ordinate) | 8.05e10 | per small point: divrem peel, `eval(c)`, **one `F_{p^2}` inverse**, sign |
| c0_norm_setup | 1.34e10 | `line_poly`, sqrt-table, build `a`, `c` |
| c4_replay | 1.7e9 | full-row group replay |

Within **lines_for_b** the factoring step `L1_factor` (3.47e11) dominates, and inside it `F2_frob`
(2.40e11) is the Frobenius `x^{p^q} mod G`; `quadtab` (round 15) already cut this by pre-factoring the
degree-2 part, so at the qsplit baseline this centre is much smaller than the divlead figure. `fqkara`
cut every `F_{p^2}` multiply to three `F_p` multiplies, and `qsplit` cut `c2_split`; the shares above
therefore move at qsplit, but the control flow and every refusal decision are unchanged, because all
ten stages are identity-preserving.

## 2. The ~70% refused, and what they cost

The refusal partition is identical at every round (it is identity-preserving) and matches the current
qsplit counts to the unit (t0000: 287,467 candidates, 199,776 refused = 69.5%):

| Outcome | count (t0000) | pays, in order |
|---|---:|---|
| refused: discriminant screen | 161,817 | c0 + c1 + the screen (one resultant + one Legendre symbol) |
| refused: norm support not 9/7/5 | 35,874 | c0 + c1, then the degree match rejects |
| refused: other (zero denom, split cap, shape) | ~2,085 | c0 + c1 (+ split for `quartic split refused`, 1,368) |
| accepted (full/one-class/two-class) | 212 / 7,546 / 79,933 | c0 + c1 + c2 (screen+split) + c3 (check) + c4 |

The screen (`jv_quartic_discriminant.rs`) is already a cheap necessary-condition gate placed before the
quartic Frobenius, so refused candidates never reach `split_quartic` or `check_equation`. The 69%
refused therefore pay only c0 + c1 (and, for the 56% screen-refused, the cheap screen). c0 + c1 are
about 9.4e10 of the 4.20e11 candidate cost at divlead; pro-rated, the 69% refused are roughly 16% of
the candidate stage, about 5% of relations. The expensive two thirds of the candidate stage
(c2_split + c3_check) are paid only by the 31% accepted. So "make the refused cost less" has a bounded
upside here; the one cost the refused and the accepted share is c1's inverse, which this cut removes
for all of them [pcc:unverified].

## 3. Candidate cuts considered (identity-preserving)

bitop/v1 prices one `field_inv` at `2*bits(p)` field multiplies (bitops.rs), about 20x a multiply at
p1009, so inversions are the cheapest large target to remove. Ranked:

1. **crossmul (prototyped).** Remove the `F_{p^2}` inverse in c1's ordinate check by cross-multiplying,
   as in section 0. Mechanism: `y == +-b.y` becomes `-a(x) == +-b.y*c(x)`. Claim: identical `sign` and
   `terms`, so byte-identical output; the only removed work is the inverse (the one multiply it replaces
   cancels the one it adds). Predicted R_relations about 0.97–0.98 from the c1 inverse share; measured
   0.985 (section 4). Cheapest discriminating test: run arm A (unset) against the frozen qsplit det and
   arm B (`CROSSMUL=1`) on the same inputs; require byte-identical `dexact.jsonl` and summary, and
   R_relations below 1.
2. **Batch-invert the split gcds (c2_split).** `split_quartic` runs several polynomial gcds, each
   normalising to monic with one inverse; Montgomery-batching the monic inverses within one quartic
   would trade inverses for multiplies. Accepted-candidates only (31%), and the gcd count varies per
   candidate, so the saving is smaller and data-dependent. Not prototyped. Test: same A/B identity gate
   on the split factors and RNG state.
3. **Reuse the split product in check_equation (c3's K5).** `split_quartic` already checks
   `factors[0]*factors[1] == quartic`; `check_equation` recomputes `tail` and re-checks the product.
   Passing that already-checked product through skips one multiply chain. Small (about 1.6e10 at divlead) and it
   drops a defence-in-depth re-derivation, so it is an owner decision under "sabotage assumed"; flagged,
   not prototyped.
4. **Earlier shape refusal.** The 35,874 "norm support not 9/7/5" refusals pay full c0 + c1 before the
   degree test; the sieve's `G`-factor shape is known earlier and could gate them sooner. The mapping
   from the `G` shape to the norm's small-point support changes what is computed and risks a reuse/
   accounting change, which is an owner decision; flagged, not prototyped.

## 4. Measured (p1009, l1c1-cost frozen inputs; `compare.json`)

All numbers [pcc:unverified]. Arm A = qsplit baseline (ten flags on), arm B = arm A + `CROSSMUL=1`.

| Target | relations A (= frozen qsplit) | relations B | R_relations | saved | identity |
|---|---:|---:|---:|---:|---|
| t0000 | 958,288,317,754 | 944,884,483,134 | 0.98601 | 1.340e10 | dexact + quotient + all summary keys identical; d_exact 18,633 |
| t0001 | 839,035,246,198 | 825,991,433,158 | 0.98445 | 1.304e10 | dexact + quotient + all summary keys identical; d_exact 18,058 |

- **Mean R_relations 0.985.** The saving per target is stable at about 1.3e10, consistent with a fixed
  inverse count; the one multiply the cut adds exactly cancels the one it removes, so the whole delta is
  the removed inversions. This is algorithmic (fewer inversions executed), not a relabelling.
- **PC0 identity.** Arm A's relations-phase bitops equal the frozen qsplit run's to the byte on both
  targets (`A_equals_frozen_qsplit: true`), so the baseline path is unchanged and the ratio is sound.
- **Candidate and refusal counts** are identical between arms (287,467 / 199,776 and 278,986 / 193,013),
  as required for an identity-preserving cut.
- **End to end.** Relations is 62% of the qsplit end-to-end lower bound, so a 1.5% relations reduction is
  about 0.9% end to end. The distance to rho moves by the same small fraction; the null-count gaps and
  the §5a band are unchanged, so no ranking against rho is made here.

## 5. What a frozen protocol would need

- **Build.** The l1c1-cost tree assembled from committed sources, the ten-flag chain, and `crossmul.py`,
  built once. Arm A leaves `CROSSMUL` unset (must reproduce the frozen qsplit counted det); arm B sets
  `CROSSMUL=1`. Same binary.
- **Targets.** Cold, public, fresh p1009 targets, at least the round cohort (128) plus the ladder primes,
  pre-registered.
- **Gates.** IDENTITY (every output byte-identical outside phases/rank/wall), PC0 (arm A equals the
  frozen qsplit det, costs included), and R_relations as the primary endpoint with a paired bootstrap CI.
- **Leaderboard.** If it holds, it is a relation-collection component saving; record its distance to rho
  through the end-to-end composition, as the rounds do, outside tables A–C.

## 6. Files

| File | Contents |
|---|---|
| `README.md` | this record |
| `patches/crossmul.py` | the cut, as a patch over `src/run50/jv_extension_deferred_pair_dlp.rs` |
| `build.sh` | assemble the ten-flag qsplit baseline + crossmul, one build (flock, 700 MB guard) |
| `run.sh` | arm A / arm B on l1c1-cost frozen p1009 inputs |
| `compare.json` | the two-target measurement |
| `build.sha256` | patched-source and binary hashes of the dev build |

The cargo target and binary stay in session scratch (`relcut-dev/`, deleted after review); the per-run
`prepare` outputs (summaries, `dexact.jsonl`, quotient) remain there and are regenerated by `run.sh`.
