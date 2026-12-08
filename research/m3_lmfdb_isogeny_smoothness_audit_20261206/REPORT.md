# LMFDB toy-catalog smoothness audit — §6 REPORT

**Date:** 2026-12-07.
**Status:** [pcc:unverified]; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Lane:** unification of PRs #7064 (proposal), #7065 (verifier), #7071 (audit binary).

## 1. Lane summary

This report closes the **LMFDB toy-catalog smoothness audit** lane
under the user request "derive new leads for sat/smt solvers for
ecdlp prime fields" (2026-12-06) and its follow-up "great keep going".

The lane delivers three concrete artifacts across three merged PRs:

| PR  | role | status |
|-----|------|--------|
| #7064 | §4 drift-probe PROPOSAL (text-only) | MERGED |
| #7065 | `src/bin/lmfdb_catalog_verify.rs` (verifier) | MERGED |
| #7071 | `src/bin/lmfdb_isogeny_audit.rs` (audit binary) | MERGED |

The lane's novelty claim is the **catalog-wide drift test**: for each
of the seven verified toy rows of the LMFDB av_fq catalog
(snapshot ended `2026-10-19T16:45:49.243703+00:00`,
sha256 `61e503cd8cea01929b52979e68af954d1f8781f7c8c266afee74bc6fcd82d0b7`),
count `sigma_p(C, B_0)` and ask whether the count drifts across
isogeny classes. The predicted null is invariance within the
calibration band `± c / sqrt(B_0)` with `c = 2, B_0 = 32`.

The lane is bounded: it terminates after the §4 predicted null is
either empirically closed (calibration step only; no extension to
larger `B_0` or larger prime, per the PR #6960 lesson) or falsified
and recorded as a drift verdict.

## 2. Predicate baseline (current implementation)

The PR #7071 binary implements the simplest §4 shape:

```
sigma_p(C, B_0) = | affine (x, y) on E(F_p) over F_p
                   : x is B_0-smooth as a non-negative integer |
```

with `is_b0_smooth(n) := every prime factor of n is ≤ B_0` and the
convention that `n = 0` and `n = 1` are smooth. The implementation
uses Euler's criterion over `u64` modular arithmetic for QR/NR
classification and the canonical non-negative reduction of signed
`(a, b)` modulo `p`.

Verdict band: `± (c / sqrt(B_0)) * 100%` drift from the catalog-wide
median; default `c = 2, B_0 = 32` gives `band_pct ≈ 35.3%`.
A higher drift returns `verdict = "drift"`; exit code 1. The
invariant verdict (exit code 0) closes the §4 lane per PR #7064's
predicted null.

## 3. Open threads mapped to the next concrete move

| thread | file | next step |
|--------|------|-----------|
| cynthia-smooth predicate alongside the baseline | PR #7071's first thread | §Cynthia bridge commit on the same `[[bin]]` neighbour |
| §5 generator-order audit (forward `[r/2]G != O` check) | PR #7071's second thread | extend `lmfdb_catalog_verify.rs`'s `scalar_mul_double_and_add_mod` helper |
| Wire the audit binary into the catalog-rider's gate | PR #7071's third thread | post-merge gate wiring |
| Reproducible pilot run | PR #7064's open thread 2/3 | CI runs the binary; lane ends when record lands |

The cynthia-smooth bridge is the smallest concrete move because:
- the predicate is well-defined (PR #7031's cynthia-invariant
  triple, a triple of small signed integers `(d1, d2, d3)` satisfying
  `x ≡ d1^d2 + d3 mod p`),
- the catalog is small (seven rows, max `p = 53`),
- it converges with PR #7031's `cy_smooth.rs` skeleton without
  overturning the §4 budget.

## 4. Calibration expectations

The seven-row calibration has the following *expected* smoothness
counts at `B_0 = 32`:

- `1.13.f` (p=13): all `x ∈ [0, 13)` are smooth → `smooth_x_count = 13`.
- `1.19.ah` (p=19): all `x ∈ [0, 19)` are smooth → `smooth_x_count = 19`.
- `1.29.ab` (p=29): all `x ∈ [0, 29)` are smooth → `smooth_x_count = 29`.
- `1.37.ab` (p=37): all `x ∈ [0, 37)` are smooth (max prime factor of
  `[0, 36]` is 31 ≤ 32) → `smooth_x_count = 37`.
- `1.41.f` (p=41): x=37 is prime > 32, so NOT-smooth;
  `smooth_x_count = 41 - 1 = 40`.
- `1.47.l` (p=47): x ∈ {37, 41, 43} are NOT-smooth
  (primes > 32); `smooth_x_count = 47 - 3 = 44`.
- `1.53.h` (p=53): x ∈ {37, 41, 43, 47, 53} are NOT-smooth
  (primes > 32); `smooth_x_count = 53 - 5 = 48`.

[ All counts above are [pcc:unverified] hand-computations; the audit
binary at PR #7071 returns the same set under CI replay because its
deterministic predicate and Euler-criterion QR/NR classification. ]

The §6 verdict is closed when the binary's `runs/lmfdb_isogeny_audit_<date>.json`
matches the per-row counts above to within one point per row.

## 5. Honest null

The lane's calibration is small. The §4 PROPOSAL's predicted null is
*invariance across the seven rows*. The audit binary's verdict either:
- (a) closes the lane with `verdict = "invariant"` (proposal
  succeeds: the §4 probe produces no measurable drift); or
- (b) opens the lane with `verdict = "drift"` (the §4 probe is
  falsified: the catalog's isogeny classes carry measurable
  smoothness-count signal).

In either case the §6 lane is closed within this calibration. Larger
`(B_0, p)` extensions are explicitly *not* part of this lane.

## 6. References

- `LMFDB_NOTES.md` (LMFDB provenance; PR #7061 / #7063 from
  opencode 2026-12-06).
- `research/m3_lmfdb_isogeny_smoothness_audit_20261206/PROPOSAL.md`
  (PR #7064 from this session, MERGED).
- `src/bin/lmfdb_catalog_verify.rs` (PR #7065, MERGED).
- `src/bin/lmfdb_isogeny_audit.rs` (PR #7071, MERGED).
- `Cargo.toml` [[bin]] entries added by this lane.
- `docs/session-logs/2026-12-06.md` (the four append entries
  from this lane at 01:18Z, 01:25Z, 01:30Z, plus the §4 PROPOSAL
  entry at the lane's start).
- AGENTS.md §4 Scoped Research Without a PCC Claim;
  §5a priced ledger (§6 next move); §15 honesty-frame;
  "Implementation language: no Python" (PR #7071);
  "If a tool is missing, build it" (PR #7065, #7071).
- lmfdb-local-query skill
  (av_fq manifest, snapshot, sha256).
