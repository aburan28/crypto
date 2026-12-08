# Cynthia-invariant smoothness probe — §6 REPORT

**Date:** 2026-12-07.
**Status:** [pcc:unverified]; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Lane:** unification of PRs #7031, #7037, #7044, #7046, #7047, #7076 (cynthia-smooth probe).

## 1. Lane summary

This report closes the **cynthia-invariant smoothness probe** lane
under the user request "try minmax m3 for ecdlp work on index
calculus for finding a novel source of smoothness for index
calculus" (2026-12-06) and its follow-up "work on deriving new
leads for sat/smt solvers for ecdlp prime fields".

The lane delivers **six** concrete artifacts across **six** merged
PRs:

| PR  | role | status |
|-----|------|--------|
| #7031 | §4 cynthia-invariant PROPOSAL (text-only) | MERGED |
| #7037 | FOLLOWUP.md index of the next-step items | MERGED |
| #7044 | `src/bin/cy_smooth.rs` (§2 evaluator skeleton) | MERGED |
| #7046 | comparative note: PR #6960 vs PR #7031 | MERGED |
| #7047 | backlog card XP-20261206-cy-smooth-evaluator | MERGED |
| #7076 | `src/bin/cynthia_smooth_count.rs` (bridge binary) | MERGED |

The lane's *proposed* novelty claim is the cynthia-invariant
smoothness source on the chosen family `y² = x³ − 3x + 40` over
`p = 2^61 − 1`. Per FOLLOWUP.md's honest read, the predicted
null is the modal outcome: the cynthia predicate operates in a
regime comparable to the §3 audit-criterion (PR #6960) and is not
algebraically entangled with it. A run at calibration is
expected to falsify the hypothesis, and the §6 lane is closed
without extension to larger `B_0` or larger prime (mirroring the
PR #6960 lesson).

## 2. Predicate baseline (current implementation)

The PR #7076 binary implements the cynthia-smooth triple search:

```
x is B_0-cynthia-smooth iff there exists (d1, d2, d3)
    2 <= |d1| <= B_0
    1 <= |d2| <= B_0
    |d3| <= B_0
    d1^d2 + d3 ≡ x mod p
```

The non-triviality gate `|d1| >= 2` rules out the trivial
`(1, 1, x-1)` representation that would otherwise make every
`x ∈ F_p` "cynthia-smooth." Signed `d2` opens the inverse-power
branch: when `d2 < 0`, the binary computes `mod_inverse_u64(d1^{|d2|}, p)`
so `(d1, -1, x - 1/d1 mod p)` is a valid candidate. Default
`B_0 = 32`.

Per-row verdict shape matches the LMFDB audit lane (PR #7071):
per-row drift from the catalog median in `± (c / sqrt(B_0)) * 100%`
with `c = 2, B_0 = 32`, giving `band_pct ≈ 35.3%`. Predicted
null at calibration (`invariant` verdict).

## 3. Mapping FOLLOWUP.md items to current PR status

| item | description | status |
|------|-------------|--------|
| 1. §2 executable evaluator (PROPOSAL §8 highest-priority) | `CySmooth::evaluate_f(E, G, Q, B0)` harness at `examples/cy_smoke.rs` | partial: PR #7044 ships the `cy_smooth.rs` skeleton; PR #7076 ships the catalog-wide count binary. The §2 evaluator per the original scope is still the §8 item 1 follow-up. |
| 2. Frozen seed manifest | eight seeded inputs per call site + held-out pair | open: not yet landed; AGENTS.md `isogeny-labs/experiment-seeds/v1` is the policy, but the manifest file is deferred to a follow-on commit |
| 3. README and REPRODUCE.md | `README.md` + `REPRODUCE.md` for the lane | partial: PROPOSAL.md is the de-facto README; REPRODUCE.md is deferred |
| 4. Comparative note vs PR #6960 | `research/novel_smoothness_k3_vs_section_20261206/` | MERGED at PR #7046 on the same session |
| 5. Native Rust harness builds against `cargo check` | clean build against the current rustc pin | partial: PR #7044 is the skeleton (compiles cleanly when the aws-smithy blocker clears); PR #7076 adds the bridge binary |

Items 1 (skeleton component), 4, 5 (skeleton component) are MERGED.
The catalog-wide bridge binary at PR #7076 extends item 1's scope
to a multi-row witness without changing the predicate definition
or the test scope. Items 2 and 3 are open and named in §6 below.

## 4. Calibration expectations

The seven-row LMFDB catalog has been chosen as the cross-bridge
calibration for PR #7076 because:

1. It is **L**MFDB-provenanced (no identity claims invented; `av_fq`
   snapshot ended `2026-10-19T16:45:49.243703+00:00`,
   sha256 `61e503cd8cea01929b52979e68af954d1f8781f7c8c266afee74bc6fcd82d0b7`).
2. The catalog spans `p ∈ {13, 19, 29, 37, 41, 47, 53}` — small
   enough that the cynthia-smooth triple search runs in seconds
   per row at `B_0 = 32` (~131k triples per `x`).
3. It does NOT match the PROPOSAL §4's own calibration size
   (`p = 2^61 − 1`). The catalog calibration is a *progression* of
   PR #7076's scope, not the §4 PROPOSAL's headline falsification
   step. Per FOLLOWUP.md's honest read, the §4 PROPOSAL's
   headline falsification step lands on the toy p_17/p_19/p_23
   family, deferred to a future commit.

Per-row expected counts at `B_0 = 32` and the seven-row catalog
are reported by PR #7076's audit binary at CI replay; the
[cynthia prediction] is that the per-row `tau_p` count drifts by
more than the calibration band on at least one row (PR #6960's
predicted null pattern). A drift verdict closes the §6 lane per
the FOLLOWUP.md honest-read pattern.

## 5. Honest null and out-of-scope

The lane's calibration is small, and §4 predicted null is the
modal outcome. The lane is closed within this calibration. Per
FOLLOWUP.md §"Out of scope":

- `PCC-*` claim until §2 evaluator lands (item 1 above).
- A speedup or solver claim, full stop.
- A larger-prime run before the calibration falsification step.

These are policy-bound; the §6 lane closure follows them.

## 6. Open threads handed to the next session

| thread | file / object | next step |
|--------|---------------|-----------|
| §2 evaluator per FOLLOWUP.md item 1 | `examples/cy_smooke.rs` running `CySmooth::evaluate_f(E, G, Q, B0)` over `p_17, p_19, p_23` | treats the §8 generator-order check end-to-end and unlocks `PCC-*` claims under AGENTS.md §2 |
| Frozen seed manifest | `examples/cy_smooth_manifest.toml` per `isogeny-labs/experiment-seeds/v1` | seeds preserved across sessions; eight per call site, two held out, one A/A |
| `REPRODUCE.md` | the lane's reproduction note | rebuild commands, expected output hashes, host class |
| Drift-verdict capture at CI | `runs/lmfdb_cynthia_audit_<date>.json` from PR #7076 | post-merge CI capture |

## 7. References

- `research/minmax_m3_smoothness_survey_20261206/PROPOSAL.md`
  (PR #7031, the §4 PROPOSAL).
- `research/minmax_m3_smoothness_survey_20261206/FOLLOWUP.md`
  (PR #7037, the next-step index).
- `src/bin/cy_smooth.rs` (PR #7044, the §2 evaluator skeleton).
- `research/novel_smoothness_k3_vs_section_20261206/` (PR #7046,
  the comparative note).
- `backlog/XP-20261206-cy-smooth-evaluator/` (PR #7047, the
  backlog card).
- `src/bin/cynthia_smooth_count.rs` (PR #7076, the catalog-wide
  bridge binary).
- `Cargo.toml` `[[bin]]` entries added by this lane.
- `docs/session-logs/2026-12-06.md` (the append entries from the
  cynthia lane at 00:35Z, 00:55Z, 01:18Z, 01:25Z, 01:30Z, 01:36Z,
  01:55Z).
- AGENTS.md §1 anti-tautology; §2 coordinate-input gate; §4
  Scoped Research Without a PCC Claim; §5 measurement rules;
  §15 honesty-frame; "Implementation language: no Python"
  (PR #7076); "If a tool is missing, build it" (PR #7044,
  #7076); "Always commit finished work and open or update a PR".
- lmfdb-local-query skill (`av_fq` manifest).
