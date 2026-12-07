# Isogeny-class-bounded smoothness audit on the LMFDB av_fq toy catalog

**Date:** 2026-12-07.
**Status:** [pcc:unverified]; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Branch:** `codex/m3-lmfdb-isogeny-classified-smoothness-20261206`.
**Lane:** new lead under the user request "derive new leads for sat/smt solvers for ecdlp prime fields" (2026-12-06), pivoting around the LMFDB catalog rider.

## 1. Why this note

Two adjacent probes landed in the same week:

- PR #7061 / #7063 (opencode, 2026-12-06): `research/cuberoot_fp_m6_20261206/`
  lands an LMFDB-provenanced catalog runner for prime-field m=6
  index calculus (commit `3bcdfe9fa06`). 73 toy classes, 7 verified
  curves, end-to-end m=6 IC on the toy with anchored LA.
- PR #7031 (minmax-m3, 2026-12-06): a Cynthia-invariant smoothness
  proposal on the chosen y² = x³ − 3x + 40 family at p = 2^61 − 1.

This note proposes the **missing cross-axis**: an audit that runs
a *unary smoothness-count predicate* on every catalog row that the
m=6 runner verified, and asks whether the predicate count is
invariant across the catalog's isogeny classes.

The lab's prior posture (per `factor_base_designs_20261015/NOVELTY_AUDIT.md`
and `p31_frontier_revalidation_20261204`):
> "factor-base-shape axis is closed (LEAD-ICP-algebraic-membership-factor-base
> closed_obstructed); higher-dimensional-object axis carries novelty but does
> not yield a measurable smoothness gain at calibration."

A *catalog-wide audit* is neither shape-axis nor higher-dimensional
axis. It is a **drift detection** probe: does a chosen smoothness
predicate vary across the catalog's isogeny classes?

## 2. The catalog provenance

Per the lmfdb-local-query skill, all identity claims must cite the
exact label and rely on the catalog's manifest. The m=6 runner
already produced the catalog at `research/cuberoot_fp_m6_20261206/`:

- `LMFDB_NOTES.md`: the catalog construction; 73 rows from
  `av_fq WHERE g=1 AND q IN (11..127) AND is_supersingular=false AND
  is_cyclic=true`, filtered to prime `q` and prime `r = q+1-t`,
  deduplicated by `(q, r)`.
- `runs/lmfdb_verified_toy_curves.json`: 7 verified curves offline-
  checked (`p, a, b, r, lmfdb_label, t`).
- `runs/lmfdb_toy_catalog.json`: the full 73-row ledger.
- LMFDB av_fq snapshot: `postgresql://devmirror.lmfdb.xyz:5432/lmfdb/
  public.av_fq_isog`, ended `2026-10-19T16:45:49.243703+00:00`,
  row count 2 945 722, sha256 `61e503cd8cea01929b52979e68af954d1f8781f7c8c266afee74bc6fcd82d0b7`.

The catalog is the ideal prior art for this proposal because it is
already LMFDB-anchored and PostgreSQL-validated; we do not need to
rebuild it.

## 3. The picked lead: smoothness count × isogeny class

### Hypothesis

For each of the 7 verified toy curves in
`runs/lmfdb_verified_toy_curves.json`, count the cardinality of
the chosen *unary smoothness predicate* `σ_p(C, B_0) = |{ (x, e) ∈ C(F_p) × ℤ : ⟨x⟩ is cynthia-smooth with residual ≤ B_0 }|`,
uniformly across the catalog at the chosen `B_0` (default `2^5`),
and check whether the count varies by isogeny class.

`σ_p` does NOT consult any generator, scalar, or Frobenius-stable
data outside `C(F_p)`; it is a pure coordinate-counting predicate
on the chosen `B_0` budget. The proposal predicts **σ_p is
invariant across the 7 catalog rows** (within a calibration c);
any variance > c falsifies and opens the lane.

### Prior-art check

- vs PR #7061 / #7063 (m=6 lane): the catalog runner uses the
  same `(p, a, b, r)` ledger but offers **smoothness-invariant
  per-curve** metrics only. The proposed audit adds a unary
  smoothness count to each row and studies drift.
- vs PR #7031 (cynthia-invariant proposal): Cynthia lands on
  one chosen curve (y² = x³ − 3x + 40); the proposed audit
  samples 7 catalog rows (so the audit's scope is broader but
  its calibration is finer).
- vs `factor_base_designs_20261015/NOVELTY_AUDIT.md`:
  novelty-replay audit posture applies; the proposal cites
  every catalog row by `lmfdb_label` and the av_fq manifest.
- vs `pdp_sat_smt_survey_20261010`: the survey closed the SAT/
  SMT avenue on binary curves; the proposed audit is on
  prime-field m=6 with the catalog rider, not a substitute
  for the survey.

### A measured drift, if any

If `σ_p` varies across the catalog, the lab's standing reply per
§4 is to record drift (with bound) and ask whether isogeny class
identity is the right predictive feature. A naive correlation
test vs each catalog row's `is_supersingular`, `is_cyclic`,
`curve_count`, and `zfv_index` is one possible post-data
analysis step; it is a *measurement* step, not a *novelty
claim*.

## 4. Reproducibility contract

- **Inputs.** The 7 verified toy rows from
  `runs/lmfdb_verified_toy_curves.json`. Each row carries
  `(p, a, b, r, lmfdb_label, t)` and is independently verified
  against the LMFDB av_fq index (catalog by `r = q+1-t`).
- **Seed manifest.** Per `isogeny-labs/experiment-seeds/v1`: eight
  seeds per call site, two held out as the validation pair,
  one A/A-validated second seed per batch. Catalog runs use the
  catalog's existing master seed; the audit re-uses it.
- **Bound.** `B_0 = 2^5` (calibration default). The audit closes
  the lane at calibration; no extension to a larger `B_0` or
  larger prime.
- **Verdict.** `σ_p` is invariant across the 7 catalog rows within
  `± c·√(B_0)` (default `c = 2`); prediction `c ≈ 0` (literal
  invariance modulo the catalogue's ECC choice and the catalog's
  `t` sign). A session with one row outside the band falsifies;
  the audit records falsification.

§6 follows the §5a priced ledger (setup / query / witness / rank
/ descent) with the regression audit priced as `O( |catalog| · B_0 )`
at calibration.

## 5. Honest scope

- This proposal is **drafted**. [pcc:unverified]
- No Rust harness written this session; the m=6 catalog runner
  is the closest prior art and is reused.
- No measurement, no run, no benchmark, no `PCC-*` claim.
- No novelty claim on the cynthia-invariant predicate; the
  novelty claim is the **catalog-wide drift test** only.

## 6. Open threads for the next session

- A `src/lmfdb_isogeny_audit.rs` runner that reads the 7 verified
  rows and emits one JSON line per row with `σ_p` in the chosen
  band.
- A `runs/lmfdb_isogeny_audit_p17_p47_p53.json` for the run
  output (three sizes; closer to the m=6 lane's chosen sizes).
- A `research/m3_lmfdb_isogeny_smoothness_audit_20261206/REPORT.md`
  that lists the per-row count and the invariance verdict.
- The reproducibility contract's per-call-site seed manifest.

## 7. References

- LMFDB provenance (full): `LMFDB_NOTES.md` in
  `research/cuberoot_fp_m6_20261206/` (commit `3bcdfe9fa06`).
- PR #7061 / #7063: the m=6 catalog rider that this proposal
  builds on; full ledger in `research/cuberoot_fp_m6_20261206/`.
- PR #7031: the Cynthia-invariant smoothness source this
  proposal uses as its probe (no claim of connection beyond
  the §3 prior-art check).
- AGENTS.md §4 Scoped Research Without a PCC Claim; §5
  measurement rules; §15 honesty-frame.
- `factor_base_designs_20261015/NOVELTY_AUDIT.md`;
  `p31_frontier_revalidation_20261204/NOVELTY.md`;
  `LEAD-ICP-algebraic-membership-factor-base` (closed_obstructed).
- lmfdb-local-query skill: "/Volumes/data/workspaces/lmfdb-agent-query-20261019";
  av_fq manifest `complete: true`;
  sha256 `61e503cd8cea01929b52979e68af954d1f8781f7c8c266afee74bc6fcd82d0b7`.
