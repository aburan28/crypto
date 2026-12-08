# AMENDMENT 2 — C2 (W8) round of the lineage-map composition protocol (pre-data)

Frozen with this amendment before any C2 measurement exists. It changes no
endpoint, gate intent, target, input, flag set, decision rule or prediction
of PROTOCOL.md; it operationalizes the C2-specific gates (W8-STRUCTURE,
RANK) for the arm that replaces the lanczos checkpoint, records the design
decisions taken while wiring the port from source, and discloses the
development measurement that preceded the run (A1).

The C1 verdict of record (PR #7199, `runs/frozen-20261207/analysis.json`):
`R_relations 0.932477 [0.931611, 0.933384] -> REDUCES` (frozen band
0.93–0.98; `[pcc:unverified]`). C2 stacks on that recipe: the control arm is
the C recipe (`STICK=1`, no W8) and the candidate arm is the C recipe with
`W8=1`.

## A1. W8-STRUCTURE operationalization + the large-prime question

PROTOCOL.md §3 (W8-STRUCTURE) requires: every relation row reaching the LA
phase checked to be in original sparse form; the share of entries with
`|coef| <= 8` or `l - coef <= 8` recorded; the arm proceeds only at
`>= 0.99`; the exact-orthogonality certificate `M·h == 0 mod l` required on
every target. The protocol's preliminary static read asked whether the
large-prime descent entries (`(l - b) % l`, `jv_sieve.rs:2536`) reach the
tracker.

Resolution, all recorded before any C2 measurement:

- **The large-prime entries do not reach the tracker, structurally.** The
  rows fed to the rank stage are the `projections` built by `project()`
  (`run50/jv_extension_deferred_pair_dlp.rs`), which returns
  `Err("nonzero integer cofactor incidence")` whenever any large-prime column
  carries a nonzero integer sum: the homogeneous relation matrix has no
  large-prime columns by construction. The `(l - b) % l` entries live in the
  descent/target rows used after the kernel is consumed (the affine stage),
  which W8 never ingests. The gate therefore distinguishes the relation
  matrix (W8's input) from the descent/target rows as the protocol required.
- **Gate statistics.** At the first LA check the driver computes, over every
  entry of every row reaching the LA phase: the ±1/±2 share (entries with
  value 1, l−1, 2 or l−2 mod l), the ≤8 share (entries with value ≤ 8 or
  ≥ l−8 mod l — the bound of A's `accum_small_coef_mod_l` AddChain fast
  path, entries above it falling back to a charged `mul_mod_l` inside W8),
  and the maximum canonical absolute coefficient. **The proceed criterion is
  the frozen numeric clause: ≤8 share >= 0.99.** The ±1/±2 share is
  recorded as the form statistic (the rows are witness sums of ±1
  certificate terms, so ±1/±2 is the design expectation, not a hard
  per-entry requirement — the frozen numeric clause is what governs).
  A `< 0.99` reading refuses the target (PROTOCOL.md §6: any gate failure on
  any target: STOP, no verdict, record which gate).
- **Orthogonality certificate.** W8 verifies `M·h == 0 mod l` over every raw
  row internally before it sets its kernel (frozen source,
  `jv_sparse_markowitz.rs`). On top of that, the driver recounts the
  certificate independently at the consumption site (producer-independent
  check; the recount sits outside the phases tally, which is taken before
  kernel consumption — it is a gate check, not algorithm cost) and requires
  `ok` on every target, for whichever kernel is consumed (W8's when
  certified, the lanczos kernel otherwise; the lanczos path carries its own
  `rank_certificate == columns - 1` check before its kernel is admitted).
  W8 failing to certify on a target while the lanczos fallback certifies is
  a recorded phenomenon (`w8.certified = false`), not a gate failure: the
  certificate requirement is on the consumed kernel, and the target still
  completes with a certified one. Its LA cost then carries the W8 overhead
  plus the lanczos run — an honest measured loss on that target.
- **Development measurement (disclosed, precedes the run).** Reconstruction
  of the frozen t0101 B-arm `dexact.jsonl.gz` record (246,829 entries over
  19,952 witness rows, the witness sums recombined exactly as `project()`
  does): ±1/±2 share 0.7721; ≤8 share 0.99917 (204 entries with |coef| >= 9,
  maximum 18); mean row weight 12.4. The frozen record's B arm certifies at
  exactly one lanczos checkpoint (budget end, 506 rows x 492 columns,
  `rank_certificate 491`). These are expectations for the gate, not gate
  passes; the runtime gate on the actual rows is the operative one. The
  reconstruction is `[pcc:unverified]`.

## A2. RANK gate, C2 variant

The frozen RANK gate (PROTOCOL.md §3: `rank_checks` equal in full,
wall-stripped) applies to comparisons where both arms run the same LA
algorithm (it is how C1's IDENTITY/RANK gates were checked, and C1's
`R_linear_algebra = 1.000000` confirms STICK does not touch the LA phase).
The C2 candidate arm deliberately replaces the lanczos checkpoint with the
W8 certification, so the `rank_checks` checkpoint structure differs by
design (the candidate's lanczos checkpoint list is shorter or empty). The
C2 RANK comparison is therefore:

1. **certified rank value equal**: `counts.rank` equal between arms (the
   candidate's certified lower bound is the max of the Tracker's and W8's
   rank lower bounds — A6);
2. **kernel identity**: `quotient.json` byte-identical between arms. This is
   structural, not assumed: W8's kernel is normalized `h[columns-1] = 1`
   (`jv_sparse_markowitz.rs` docstring and construction), the same canonical
   convention `from_rank_certified_kernel` requires
   (`kernel.last() == Some(&1)`, `rank + 1 == kernel.len()`), and a certified
   codimension-one kernel is unique — when both arms certify, they emit the
   same vector. The byte comparison is the empirical check on that argument;
3. **scalar identity**: the existing `[d]G == Q` gate (summary `verified`
   field) on every target of both arms.

Checkpoint-structure equality (`rankeq`) is not required for C2 and its
difference is recorded.

## A3. Summary surfaces and the non-cost gate

The candidate arm's `pipeline.summary.json` carries one extra key, `w8`:
`{enabled, certified, rank_lb, columns, structure (the A1 statistics),
orthogonality_recount_ok}` — emitted only when `W8=1` (the flag-off path of
the patched tree leaves the collection json without the key). The C2
non-cost gate compares summaries excluding `phases`, `rank_checks`,
`pipeline_wall_ns_practicality_only` and `w8` (the control arm's summary has
no `w8` key; the frozen summary schema of the control arm is unchanged).
The `stop` string stays identical between arms ("sparse homogeneous rank
certified at complete batch") so the non-cost comparison is unaffected by
the certification source; the certification source is recorded in the `w8`
block.

## A4. Build, binaries and frozen parameters

- **Control binary**: the frozen `arm_bc_prepare` (`5d24a54d…`, hash-verified
  at run start against the committed `runs/frozen-20261207/build_record.json`
  value) — the bit-identical binary of the C1 record, running the C recipe.
  The control arm must reproduce the frozen C rows' counted values on every
  target (REPRODUCE gate; wall excluded — counted values are deterministic,
  the C1 A/A run established bit-identical rebuilds on this host).
- **Candidate binary**: `arm_c2w8_prepare` = the frozen chainB tree
  (integrity-verified: `jv_sieve.rs` hash equal to the committed build
  record's `chainB_jv_sieve.rs`) + `build/patch_w8.py`, which adds
  `jv_sparse_markowitz.rs` (copied from the repository, hash recorded),
  registers it in `cryptanalysis/mod.rs`, wires the driver, and copies
  `l1c1_cost.rs` into the tree with a one-line summary extension
  (`"w8": coll["w8"]`) — the frozen l1c1-cost lane source is not modified
  and its `SOURCES.sha256` keeps verifying.
- **W8 parameters, frozen from A's wiring, not tuned**
  (`jv_extension_anchored_dlp.rs`): surplus 4, failed_stride 8,
  `max_checkpoints = options.sparse_rank.max_checkpoints.max(32)`, seed
  `^ 0x5749_4544_454D_414E`, columns = `base.len()`, modulus = `spec.l`.

## A5. Checkpoint synchronization (design decision, recorded)

W8 is fed at the Tracker's own `due` checkpoints — one call site, identical
row sets in both arms — rather than on W8's independent schedule. This makes
the comparison a paired algorithm comparison on identical inputs: at each
checkpoint the candidate arm attempts W8 first (charged inside the same
`Phase::LinearAlgebra` scope); the lanczos checkpoint runs only when W8 has
not certified (the saving), and W8's failed attempts are charged overhead on
top of it (the honest loss case). W8's own `due`/stride parameters are
frozen (A4) but its schedule is dominated by the Tracker's, because B's
projection count crosses the due threshold only near the budget end in the
frozen record (one checkpoint per target).

## A6. Rank lower-bound semantics under suppression

With the lanczos stage suppressed, the Tracker's `rank_lower_bound()` stays
0; the certified rank lower bound known at a checkpoint is the max of the
Tracker's and W8's. The checkpoint-push site and `counts.rank` take that
max, so the summary's rank fields equal the control arm's certified value
(`columns - 1`) when W8 certifies. With the flag off, `max(x, 0) = x`: the
control path is unchanged. Intermediate per-checkpoint rank values (full
collection json only, not summary-compared) may carry W8's partial Berlekamp-
Massey degree on failed attempts; the summary compares `checkpoints_len`
(a count) and `last_checkpoint` (the certified value).

## A7. C2 endpoints and decision rule

Primary (frozen, PROTOCOL.md §4): **`R_linear_algebra`** = Σ LA(candidate) /
Σ LA(control), counted bitop/v1 with F-acc charged on both sides (inherited
from the chainB base), paired cluster bootstrap 95% interval, 20,000
resamples, seed frozen in `run_c2.sh` before the run (20261223). Verdict
rule unchanged: MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else
INCREASES if L > 1.0; else INCONCLUSIVE. The protocol's C2 prediction
(gate passes: `R_linear_algebra` ∈ [0.3, 1.0]) stands; the verdict comes
from the rule, not the prediction.

Built-in control: W8 does not touch the relations phase, so
`R_relations = Σ rel(candidate) / Σ rel(control)` must equal 1.0 exactly on
every target; any deviation means the patch leaked into collection and the
run is invalid (recorded, not patched around). Secondary: `R_front`,
`R_pipeline` (front + descent; identical between arms by the IDENTITY gate),
`E2E_with_l1c1_descent` (front + descent + LA + run 1's counted `C_l1c1`),
`CPU_prepare_indicative` (indicative only, non-isolated host). Distance-to-
rho is not recomputed (the §5a null-count gaps stay open; no ranking).

## A8. Stop conditions

PROTOCOL.md §6 unchanged, with the C2 specifics: any gate failure on any
target (REPRODUCE, W8-STRUCTURE < 0.99, IDENTITY, RANK-amended, W8-CERT
recount, R_relations ≠ 1.0): STOP, no verdict, record which gate. W8
non-certification with a certified lanczos fallback is not a stop (A1); it
is recorded per target and enters the primary ratio as measured.