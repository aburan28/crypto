# Protocol: learnability control for the variable to guess

Frozen 2026-12-15 (UTC) before any measurement. Seed manifest: `seed-manifest.json`
(SHA-256 `925b561ee3381fcf73203f130594b6ee567e973e819b0069797da795269c3efd`).
Results are the author's own and are labelled `[pcc:unverified]`.

## What the lead asks, and what this control is

`LEAD-EXO-ml-learned-models` (crypto-autoresearcher,
`knowledge/leads/ecdlp/exotic/LEAD-EXO-ml-learned-models.yaml`) defines its
learnability control as: *train a model to predict a log bit from coordinates,
with a planted-structure positive control and a random-relabelling null*. Its
`next_action` names log-bit prediction, not guessing.

This study keeps the control's **shape** (planted positive control, relabelling
null, held-out evaluation) and applies it to the question the spawning task
asked: *can a learned model pick a good variable to guess?* It is therefore a
control for the guessing step, not the lead's log-bit control, which remains
unrun.

The earlier learned-branching negative (16,097 conflicts against 3,092) is
recorded in `cryptanalysis/experiments/ideas_learning_20261018/REPORT.md`
(per the lead's evidence list; that checkout is not present on this machine, so
its training setup was not read). `ml-cryptanalysis` is not present on this
machine either. Both are gaps; nothing below depends on them.

## System

The chained S₃ decomposition system with m = 4 summands at (n, ℓ) = (11, 5):
42 variables in blocks `x₁` 0–4, `x₂` 5–9, `x₃` 10–14, `x₄` 15–19, `e₁`
20–30, `e₂` 31–41, and 33 equations (`build_decomposition_system`). It is the
cell of `research/dreg_m4_link_guess_d3_20261106` and the frozen draws of
`research/dreg_closure_driver_20261016/draws/m4-11-5.jsonl`.

Draws come from the frozen generator (`examples/dreg_ladder`, seed 20261017,
see the manifest). Only unsatisfiable draws (exact solution count 0) are used.
The committed file holds 4; the rest are drawn from the continuation of the
same stream (index ≥ 144). Replay check before use: regenerating draws 0–143
must equal the committed `v_basis`, `x_r`, `solutions` and `outcome`.

- **Training set:** the first 12 unsatisfiable draws in stream order.
- **Held-out set:** the next 8. The model never sees their costs.

## Ground truth: the cost of a guess

For a draw `d` and a candidate `c`, fix the guess and run the degree-3
MutantXL closure (`closure_refutation_scan`, degree 3 only, as in the
degree-3 study above), for **both** values of the guessed bit. The cost is

    cost(d, c) = sum over the two branches of closure_word_ops
                 (word operations charged until refutation or saturation).

Every run carries the 4,096-point exactness check of the specialisation; a
failed check aborts the study. A branch that neither refutes nor saturates at
degree 3 aborts the study (unmeasured, not zero).

This is the solver's measured work after the guess. It is not a refutation
count: one guess is not expected to refute at degree 3 (the earlier study
needed ten guesses on about a fifth of the branches).

## Candidates (fixed before any run)

Twelve single variables `x_K := b`: K ∈ {4, 2, 0, 9, 14, 19, 20, 25, 30, 31,
36, 41} — three coordinates of `x₁`, the top coordinate of `x₂`, `x₃`, `x₄`,
and the top, middle and bottom coordinates of `e₁` and `e₂`. Plus the linear
form `S`: `x₉ := x₄ + b`, coordinate 4 of the pair sum `x₁ + x₂` (the
laboratory's hand-made rule), and `none` (no guess).

Solver calls: 20 draws × (12 × 2 + 2 + 1) = **540**, one thread each.

## Arms (scored on the 8 held-out draws, paired by draw)

- **Learned (L):** ridge linear regression of `ln cost` on eight structural
  features of the variable computed from the unspecialised equations
  (equations containing it, share of monomials, quadratic and cubic shares,
  maximum degree, number of partner variables, block, position from the top
  of its block). Fitted by least squares (Gaussian elimination) on the 12
  training draws, 144 rows; standardised features, λ = 10⁻⁶. The arm guesses
  the predicted-cheapest of the twelve. Implemented in Rust in
  `examples/dreg_guess_learn.rs`; no framework.
- **Hand-made (H):** the form `S`.
- **Raw top (X):** `x₄`, the raw coordinate that `S` replaced in the
  laboratory's m = 3 finding (descriptive).
- **Random (R):** the exact mean cost over the twelve candidates.
- **Oracle (O):** the cheapest of the twelve (reference only).

## Controls

- **P (planted positive control).** Halve the cost of `x₄` in the training
  and the held-out targets. The pipeline must then pick `x₄` on at least 7 of
  the 8 held-out draws (P(Bin(8, 1/12) ≥ 7) ≤ 0.05). If it does not, the
  training setup cannot express a rule that is plainly there, and a negative
  result says nothing about learnability.
- **N (label-shuffled null).** Permute the twelve costs within each training
  draw (seeded stream in the manifest), refit, and pick on the held-out
  draws. The picks must **not** beat random at p ≤ 0.05. If they do, the
  test's false-positive rate is too high to trust a positive.

## Statistics

Paired by held-out draw; a draw is discordant when the two arms' costs
differ. One-sided exact sign test on the discordant draws. With 8 draws the
smallest reachable p is 1/256 (8 of 8) and 7 of 8 gives 0.035.

## What each outcome means (fixed in advance)

- **Learnable at this scale:** P passes, N passes, L beats R at p ≤ 0.05
  **and** L beats H at p ≤ 0.05.
- **Learnable, but not beyond the hand-made rule:** P and N pass, L beats R
  at p ≤ 0.05, and L does not beat H at p ≤ 0.05 (tie or loss).
- **Not learnable at this scale:** P and N pass, and L does not beat R at
  p ≤ 0.05. With this feature set, training set and cell, there is no
  detected learnable signal for the guess. This is a statement about this
  setup, not about learned guessing in general.
- **Inconclusive:** P or N fails. Reported as such; no verdict on learnability.
- **No choice to learn:** if the oracle does not beat random at p ≤ 0.05 on
  the held-out draws, the twelve candidates do not differ in cost enough to
  matter at this cell, and the question is not testable here. Reported
  before any arm verdict.

Nothing here is extrapolated beyond m = 4, (11, 5), degree 3, one guess and
this twelve-variable pool.

## Resources

Build and runs through `exp build` / `exp compute`, one thread per solver
run, at most four concurrent runs, never on CPUs 0–3 or 32–35.

## Sources checked (KB)

`kb_status`: revision `d47bbc48…`, `last_refresh` 2026-11-20, `ready`, `hybrid_current=false`.
Queries: "LEAD-EXO-ml-learned-models learnability control";
"learned branching policy SAT variable ordering WDSat training conflicts";
"guessing sum of two coordinates Gröbner descent degree binary system";
"machine learning variable branching Gröbner basis learning negative result";
"ideas_learning_20261018 branching policy training evaluation" (repo cryptanalysis).

- `source:2cffedd7c7893ca2a34c6c7a2e7cc132` —
  `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-ml-learned-models.yaml`.
  Gave the lead's definition of the control (planted positive, relabelling
  null) and the pointer to the learned-branching negative. Changed the plan:
  the two controls were made mandatory.
- `source:1a710d0234717d515b6a4faaa4d09b2e` — `crypto:docs/ml-dataset/training-protocol-20261101.md`.
  "An observed choice is not optimal; exact replay of every proposed action
  and held-out charged cost". Kept as: every arm's pick is solved, never
  inferred, and the split is by draw.
- `source:72db1756617b5e3b0042cdc29efb81eb` — `cryptanalysis:docs/crypto-ml-v1.md`.
  Split by independent unit, label-shuffle negative controls, classical
  baselines. Followed: split by draw, N control, linear baseline.
- Repository notes read: `research/notes/ecc2k130/RESEARCH_ECC2K130_DESCENT_DEGREE.md`
  §9–§12 and the invariant-guess sections; `research/dreg_invariant_guess_more_20261029/PREREGISTRATION.md`;
  `research/dreg_m4_link_guess_d3_20261106/run.sh`.

No paper on learned variable selection for Gröbner-basis solving was found in
the KB (305 paper documents indexed); the search does not show that none exists.
