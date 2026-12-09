# Bounded-treewidth multiplier synthesis

Status: one-bit controls and the 16-model width-two enumeration are complete.
Semantic normalization disproves model 14's apparent width advantage. The
seven-gate carry alias does not recur at width three, and the exact guarded
high-carry factorization adds two operations at equal width. A global binary
panel now finds one exact XOR association that reduces the disclosed
width-three table work from 6,482 to 6,268 at unchanged width. Under the deeper
4,096-restart audit, the same semantic-role transfer advances more narrowly:
the pooled exact champion improves from 5,986 to 5,964 operations at width 8,
and every registered exact resource is nonregressing. On the untouched
width-four holdout, exact structural work improves much more strongly
(72,542→57,640 at width 12), but peak live payload regresses
(4,680→6,143 bits). The frozen componentwise gate therefore stops the transfer
before width five. The committed 8,192-order histograms prove that no other
registered order can rescue the stop; a post-hoc, finite single-relocation
schedule search then exhausts all 27,889 unique moves. None of 22,551
structurally eligible orders meets the payload ceiling; the closest reaches
5,823 bits versus 4,680. A complete 16,381-order distance-two suffix census
then finds eight non-rank survivors, but every one has exact best-balanced
rank 3 against the unchanged ceiling of 2. The next frozen protocol and its
source-only implementation target the one local topology omitted by the
earlier panel: a SAT+DRAT and independent-native census of full-adder DAGs
whose sum and carry share intermediates. Its two receipt-bound calls stopped
deterministically at the first `K=1` proof control: the CNF is UNSAT by unit
propagation, so `drat-trim` correctly accepts an empty proof while the frozen
control required rejection. Attempt 1 is therefore `INVALID_CONTROL`; no
census count or candidate score is admitted, and this is not evidence against
the SAT lead. A separate outcome-free repair protocol now distinguishes
self-certifying CNFs from proof-dependent CNFs while requiring the old w1/k1
rejected/accepted prefix sentinel independently. Larger-width scaling and
family behavior remain unclaimed.
`[pcc:unverified]`

This study tests SAT as a one-time **representation synthesizer** for the
Boolean multiplier inside prime-field tensor index calculus.  It does not use
SAT as the per-target relation oracle.  The candidate is a deterministic,
uniquely witnessed circuit; the existing encoder then lowers it to the strict
Boolean tensor-network format with ordinary edges and degree-three equality
trees.

The experiment keeps two graph quantities separate:

- the shared-signal primal width constrained by SAT, which is only a search
  restriction; and
- the width of the strict canonical BTN after equality-tree lowering, which is
  the admission quantity.

An UNSAT proof closes only one finite cell of the frozen circuit grammar.  A
SAT circuit is useful only after exhaustive semantic replay, independent graph
reconstruction, explicit elimination-order verification, held-out scaling and
eventual composition into the complete relation network. The admitted one-bit
controls establish exact shared width 2 only. The completed width-two sample
contains a strict-width improvement and reduces exact table work from 1,002 to
826, but the frozen `w=2,k=2` timeout still blocks `w=3` and held-out `w=4`.
The normalization control removes the registered control's own constant-arity
artifacts, reducing it to strict width 4; normalized model 14 ties that width
and costs slightly more. Models 5 and 7 expose a seven-gate core with 10.3943%
less exact table work at the same width, but exact whole-function aliasing finds
no corresponding width-three gate. No family, scaling, index-calculus or
performance claim exists. The separate final-column factorization is exact but
scores worse at width three, so the tested local carry-rewrite lane is closed.
The 163-network binary panel finds 19 finite operation improvements; the unique
best associates partial and incoming carry first and saves 3.30145%. No tested
binary-MAJ template improves. This is a finite discovery only; width four is
now a disclosed failed holdout and width five remains unopened.
`[pcc:unverified]`

Files:

- [`PROTOCOL.md`](PROTOCOL.md) — frozen hypotheses, cells, controls and stop
  rules.
- [`IMPLEMENTATION.md`](IMPLEMENTATION.md) — pre-solver binding of identifiers,
  initial vectors, CNF semantics and strict lowering.
- [`normalization/PROTOCOL.md`](normalization/PROTOCOL.md) — frozen successor
  test for semantic identity-buffer artifacts in the terminal finite best.
- [`carry_alias/PROTOCOL.md`](carry_alias/PROTOCOL.md) — sequential exact
  whole-function test of whether the seven-gate carry alias recurs at width
  three before any held-out larger control is opened.
- [`high_carry_factorization/RESULTS.md`](high_carry_factorization/RESULTS.md)
  — guarded final-column factorization, exhaustive controls and strict-cost
  regression stop.
- [`binary_factorization_panel/PROTOCOL.md`](binary_factorization_panel/PROTOCOL.md)
  — frozen 163-configuration global XOR3/MAJ3 binary-topology panel with
  elimination-order search and held-out promotion gate.
- [`binary_factorization_panel/IMPLEMENTATION.md`](binary_factorization_panel/IMPLEMENTATION.md)
  — source-only deterministic generator, controls and artifact contract; no
  panel outcome is computed before runner binding.
- [`binary_factorization_panel/PRECALL.json`](binary_factorization_panel/PRECALL.json)
  — pre-outcome binding of protocol, source commit, release runner, independent
  replay runner and the two allowed invocations.
- [`binary_factorization_panel/ATTEMPT1_FAILURE.md`](binary_factorization_panel/ATTEMPT1_FAILURE.md)
  — implementation-invalid baseline-order stop before enumeration or scoring,
  with a frozen one-defect repair protocol.
- [`binary_factorization_panel/REPAIR1_IMPLEMENTATION.md`](binary_factorization_panel/REPAIR1_IMPLEMENTATION.md)
  — source-only shared-order repair and configuration-0 byte regression; the
  attempt-1 runner remains retired.
- [`binary_factorization_panel/REPAIR1_PRECALL.json`](binary_factorization_panel/REPAIR1_PRECALL.json)
  — new repair source/runner binding and frozen `repair1-first`/repeat calls.
- [`binary_factorization_panel/RESULTS.md`](binary_factorization_panel/RESULTS.md)
  — reproducible 163-network panel result, unique XOR-association winner and
  held-out promotion boundary.
- [`binary_factor_role_transfer/PROTOCOL.md`](binary_factor_role_transfer/PROTOCOL.md)
  — outcome-free semantic `(row=1,column=1)` transfer to sequential w4/w5
  holdouts, with 4,096-restart order robustness, exact separator-factor ranks,
  coefficient growth and logical peak-memory gates.
- [`binary_factor_role_transfer/IMPLEMENTATION.md`](binary_factor_role_transfer/IMPLEMENTATION.md)
  — source-only semantic builder, deterministic deep-order census and exact
  BigUint contraction/rank instrumentation; no transfer command outcome.
- [`binary_factor_role_transfer/payload_relocation/PROTOCOL.md`](binary_factor_role_transfer/payload_relocation/PROTOCOL.md)
  — outcome-free post-hoc width-four test of all 27,889 unique single-edge
  relocations around the failed structural champion, with immutable baseline
  resource ceilings and full certification of survivors.
- [`binary_factor_role_transfer/payload_relocation/IMPLEMENTATION.md`](binary_factor_role_transfer/payload_relocation/IMPLEMENTATION.md)
  — source-only exhaustive relocation generator, frozen-anchor replay, exact
  rank-off screen/full-rank certification engine and mutation controls; the
  registered rescue command has not been invoked.
- [`binary_factor_role_transfer/payload_relocation/PRECALL.json`](binary_factor_role_transfer/payload_relocation/PRECALL.json)
  — pre-outcome binding of the merged source, byte-identical release rebuild,
  preserved replay runners and exactly two fresh local output paths.
- [`binary_factor_role_transfer/payload_relocation/RESULTS.md`](binary_factor_role_transfer/payload_relocation/RESULTS.md)
  — complete 27,889-order result, deterministic repeat, universal payload
  failure and closest 5,823-bit miss.
- [`binary_factor_role_transfer/payload_relocation/SUMMARY.json`](binary_factor_role_transfer/payload_relocation/SUMMARY.json)
  — compact machine-readable census, controls, resource distributions,
  closest miss and artifact hashes.
- [`binary_factor_role_transfer/payload_relocation/suffix_two_relocation/PROTOCOL.md`](binary_factor_role_transfer/payload_relocation/suffix_two_relocation/PROTOCOL.md)
  — outcome-free exact-distance-two search over 16,381 new permutations of
  the 15-edge suffix beginning immediately before the frozen payload peak.
- [`binary_factor_role_transfer/payload_relocation/suffix_two_relocation/IMPLEMENTATION.md`](binary_factor_role_transfer/payload_relocation/suffix_two_relocation/IMPLEMENTATION.md)
  — source-only deterministic corpus generator, predecessor-artifact replay,
  exact scoring/certification path and mutation controls; no new command run.
- [`binary_factor_role_transfer/payload_relocation/suffix_two_relocation/PRECALL.json`](binary_factor_role_transfer/payload_relocation/suffix_two_relocation/PRECALL.json)
  — pre-outcome binding of merged source, predecessor evidence, two
  byte-identical clean release builds and exactly two fresh local calls.
- [`binary_factor_role_transfer/payload_relocation/suffix_two_relocation/RESULTS.md`](binary_factor_role_transfer/payload_relocation/suffix_two_relocation/RESULTS.md)
  — complete 16,381-order result, eight non-rank survivors and exact rank-3
  stop under the unchanged balanced-rank ceiling of two.
- [`binary_factor_role_transfer/payload_relocation/suffix_two_relocation/SUMMARY.json`](binary_factor_role_transfer/payload_relocation/suffix_two_relocation/SUMMARY.json)
  — compact machine-readable corpus, resource/rank distributions, closest
  rank miss, controls and artifact hashes.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/PROTOCOL.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/PROTOCOL.md)
  — outcome-free exhaustive `K<=5` shared two-output full-adder census with
  SAT+DRAT completeness, an independent native canonical enumeration, and
  unchanged w3/w4 structural, exact-resource and separator-rank gates.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/IMPLEMENTATION.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/IMPLEMENTATION.md)
  — source-only strict CNF/native census, semantic gadget insertion,
  deterministic two-stage scoring and Git artifact contract; the complete
  command has not been invoked.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/PRECALL.json`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/PRECALL.json)
  — pre-outcome binding of merged source, exact SAT/proof toolchain, immutable
  predecessor evidence, two byte-identical clean release builds and exactly
  two fresh local calls.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/ATTEMPT1_FAILURE.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/ATTEMPT1_FAILURE.md)
  — deterministic two-call `INVALID_CONTROL` stop at the self-certifying
  `K=1` CNF, with exact scope and a narrow separate-repair boundary.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/ATTEMPT1_SUMMARY.json`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/ATTEMPT1_SUMMARY.json)
  — machine-readable call custody, hashes, checker outcomes and non-claim
  boundary for the exhausted attempt-1 runner.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_PROTOCOL.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_PROTOCOL.md)
  — outcome-free proof-control-only repair separating self-certifying inputs
  from proof-dependent inputs under an independent frozen prefix sentinel.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_IMPLEMENTATION.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_IMPLEMENTATION.md)
  — source-only two-mode proof classifier, exact marker parser, immutable
  182/183 sentinel gate and report-before-admission ordering; not run.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_PRECALL.json`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_PRECALL.json)
  — repaired proof-control runner, immutable sentinel and exact first/repeat
  call binding, frozen before either call.
- [`binary_factor_role_transfer/joint_full_adder_rank_rewrite/repair1_result/README.md`](binary_factor_role_transfer/joint_full_adder_rank_rewrite/repair1_result/README.md)
  — deterministic `ORDER_GADGET_CORPUS_EXHAUSTED` result, compact summary and
  lossless two-call Git archive.
- [`SEEDS.json`](SEEDS.json) — pre-outcome deterministic stream custody.
- [`toolchain/`](toolchain/) — pre-call source/build receipt, exact solver and
  proof-checker executables, hashes, rebuild script and licenses.
- [`results/RESULTS.md`](results/RESULTS.md) — admitted one-bit SAT/UNSAT
  controls, width-two endpoints and bounded enumeration, failed verifier and
  infrastructure attempts, and raw Git artifacts.
- [`synthesis-flow.svg`](synthesis-flow.svg) — editable decision flow source.
- [`synthesis-flow.png`](synthesis-flow.png) — rendered decision flow used by
  the Markdown and PDF reports.
- `PROTOCOL.pdf` — rendered copy of the protocol (generated from the files
  above).

The user requested Git-only custody for this lane.  No object-storage call is
part of the protocol.
