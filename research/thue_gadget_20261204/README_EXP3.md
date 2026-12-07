# X3 exp 3 — the signed Thue gadget: 1.25b, semantics validated

> **Erratum (2026-12-05 UTC).** The `thue-s3-step` / `thue-chain-3/4` rows
> below were measured on circuits that encoded a different relation
> (a `signed_sum` bug) and are void; the step-width prediction is refuted
> by the corrected rows. See the last section.

Date: 2026-12-04/05. Lead D (salvaged: the subagent hit the account usage
limit; relations `ThueSigned` / `ThueS3Step` / `ThueChain3` / `ThueChain4`
were implemented, the signed gadget measured and validated, and the
skeleton/baseline re-runs completed; the full S3 step and chains were
mid-debug and remain WIP — see the honest status below. README and commit
by the orchestrating session from the agent's artifacts.)

## Signed gadget (`thue-signed`; two's-complement mod-2^N bookkeeping of
a1·b1·c2 − a2·b2·c1 = q·p, half-width operands, schoolbook, 10 restarts)

| b | 8 | 12 | 16 | 20 | 24 |
|---|---|---|---|---|---|
| lower bound | 21 | 26 | 31 | 36 | 41 |
| upper (min-fill/lazy) | 69 | 94 | 127 | 198 | 247 |

Validation PASSED at b = 8 and 12 (2507 / 2318 evaluations). Fitted
lower-bound slope **1.250/bit** — the unsigned skeleton measured 1.225
(X3 exp 2), so the sign bookkeeping adds only narrow ripple structure, as
predicted. The a2 prediction band 1.0–1.3b contains both; the kill (≥ 1.7)
is far away. The Thue family's verdict — constant-factor width gain
(~0.65x vs the chained family), never the cube-root budget — now stands on
both the unsigned and signed encodings.

## Honest WIP status (superseded: see the erratum)

`thue-s3-step` (one full Thue-relayed S3 step: z, z' as Thue pairs, x
small, curve normalised with a' small) and `thue-chain-3` / `thue-chain-4`
build but FAIL their semantic validation at b = 8 (`t8b`–`t8e.json`:
lower ~49–50, validation false) — the ε/Thue-pair witness bookkeeping was
mid-debug when the agent died. The relations and drivers are committed as
WIP; the skeleton + signed gadget measurements above are the verdict on
the Thue family's width question, and the step/chain build is only a
constant-refinement of that verdict (predicted within ±0.15 of the
skeleton).

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations thue-signed --multipliers schoolbook --restarts 10 \
      --minfill-max-bits 16 --validate-max-bits 12
    # skeleton + chained baseline re-runs: skel_rows.json, baseline.log

## Erratum (2026-12-05 UTC): the chain rows are void; the step width claim corrected

**The circuit was wrong.** `signed_sum`
(`crates/hashed-ecdl-tensor/src/relations.rs`) enters a negated addend as
its bitwise complement and carries the `+1` in `offset`, except for an
all-constant addend, which used `mask - value`, i.e. `-value - 1 (mod
2^N)`. Every identity holding a negated non-zero constant addend checked
a sum off by -1. Fixed by negating in two's complement.

**Where it bites.** Only the first step of a `Small`-start chain. There
`z = (x_1, 1)`, so `v = v^2 = 1` are constants and `N_B = (u + xv)(ux +
a'v) beta2 + v^2 * 2 beta1` folds its second product to constant addends:
the circuit computed `N_B - 1` and enforced `(N_B - 1) B2 = v^2 beta2 B1
+ q p`, i.e. `B` replaced by `B - 1/beta2`, a polynomial that is not
`S3(z, x, .)`. It rejected every honest chain: 152 of 159 feeds at b = 8
for `thue-chain-3`, all honest. [pcc:unverified]

**Blast radius.** The helper is called only by `thue_signed_gadget` and
`thue_step`, and the signed gadget has no negated constant addend.
Measured, on this branch's crate with the validation arm already
corrected: pre-fix and post-fix binaries over all 29 relations at b = 8
and 12 (58 rows; min-fill skipped, so the rows carry structure and
validation only) differ structurally only in the four `thue-chain-3/4`
rows (`erratum_prefix_postfix.txt`, from `erratum_rows_prefix.json` and
`erratum_rows_postfix.json` with `compare_rows.py`). The pre-fix chain
rows fail validation with 101 to 151 mismatches each; the post-fix rows
all pass, 689,202 feeds. [pcc:unverified]

**What was wrong above.**

1. The chain rows of `t8b.json`, `t8c.json`, `t8e.json` (lower 48 at
   b = 8, validation false) were measured on circuits for a different
   relation. They are void as `thue-chain` rows.
2. "the eps/Thue-pair witness bookkeeping was mid-debug" was the wrong
   diagnosis of the dominant failure. The validation arm did have four
   defects, each found by sweeping seeds: perturbed witnesses were
   expected to be accepted; the `x_1` perturbation did not move step 0's
   `z`; a denominator change under a zero numerator (`(0, T2')`) preserves
   the represented value and is rightly accepted; the perturbed-`x` feed
   carried the unperturbed `x` word. The builder also refused a fixed
   `z'` of abscissa 0 (the pair `(0, v)`).
3. `thue-s3-step` never had the circuit bug (`v` is free there); it
   passes once the arm is corrected.
4. "the step/chain build is only a constant-refinement of that verdict
   (predicted within ±0.15 of the skeleton)" is refuted: see below.

**Corrected rows** (`erratum_rows.json`: this branch, schoolbook, 2
restarts, validation up to b = 12; cells are lower bound / min-fill-lazy
upper bound; both are the best of the restarts, so they move between
runs: the upper bound is a greedy heuristic and moved by up to about 15 %,
the lower bound is a certificate and moved by at most 1). All ten rows
validate with 0 mismatches, 28,372 feeds in total. [pcc:unverified]

| relation | b = 8 lower / upper | b = 8 validation | b = 12 lower / upper | b = 12 validation | lower-bound secant, b = 8..12 |
|---|---|---|---|---|---|---|
| `thue-skel` (unsigned skeleton) | 19 / 64 | pass, 4000 feeds | 25 / 92 | pass, 4000 feeds | 1.50 |
| `thue-signed` (signed gadget) | 21 / 77 | pass, 2561 feeds | 26 / 103 | pass, 2255 feeds | 1.25 |
| `thue-s3-step` (one full step) | 49 / 236 | pass, 6872 feeds | 60 / 277 | pass, 8144 feeds | 2.75 |
| `thue-chain-3` (2 steps) | 47 / 229 | pass, 57 feeds | 60 / 277 | pass, 159 feeds | 3.25 |
| `thue-chain-4` (3 steps) | 47 / 261 | pass, 162 feeds | 59 / 330 | pass, 162 feeds | 3.00 |

**Reading.** At b = 8 and 12 the full step's certified lower bound is
2.3 times the signed gadget's at both bit sizes (49 against 21, 60
against 26), and the chains' (47 and 59 to 60) about the same; the
two-point secants are 2.75 (step) and 3.0 to 3.25 (chains) per bit
against 1.25 for the gadget, above the 1.7 kill line this experiment
pre-registered. Two bit sizes only: the skeleton's own b = 8..12 secant
(1.50) overstates its five-point slope (1.225), so the long-run slope of
the step is not claimed. [pcc:unverified]

**A third bit size** (`erratum_rows_b16.json`: b = 16, 1 restart, min-fill
analysis only, no validation at that size). Lower bounds: skeleton 29,
signed gadget 31, full step 73, `thue-chain-3` 74, `thue-chain-4` 73.
The gadget is exactly linear (21, 26, 31: 1.25 per bit); the step runs
49, 60, 73, which is 3.0 per bit over b = 8..16, and its lead over the
gadget widens: 28, 34, 42. The chains keep pace with the step (47, 59 to
60, 73 to 74). [pcc:unverified]

**What does not change.** The signed gadget table and its 1.250/bit slope:
the `thue-signed` rows are identical pre- and post-fix and reproduce here
(lower bounds 21 and 26). The skeleton. The campaign's conclusion: the
Thue relay does not narrow the network at the step level in this harness,
so this door is more firmly closed, not less. "Constant-factor 0.65x" is
a statement about the half-width product gadget.

**Seed robustness.** A `restarts = 2` run of `thue-s3-step` passed while
a `restarts = 1` run of the same circuit showed 34 and 98 mismatches: the
arm's defects fire only on some random streams. On the final binary, the
three step/chain relations validate with 0 mismatches on 138 rows over
23 seeds (1 to 20, 99, 2026, 20261111) at b = 8 and 12, 342,358 feeds
(`erratum_seed_sweep.json`); the same holds for all 29 relations at b = 8
and 12 in the post-fix rows above. [pcc:unverified]

**Regression tests.** `signed_sum_negates_constant_terms_in_two_s_complement`,
`small_start_first_step_computes_the_b_identity`,
`thue_chain_accepts_a_zero_target_numerator`. Each fails on the old code.

**Reproduction.**

    cargo test --release -p hashed-ecdl-tensor --lib
    ./target/release/tensor-treewidth --bits 8,12 \
      --relations thue-skel,thue-signed,thue-s3-step,thue-chain-3,thue-chain-4 \
      --multipliers schoolbook --restarts 2 --validate-max-bits 12 \
      --out research/thue_gadget_20261204/erratum_rows.json
