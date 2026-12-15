# RESULTS — bounded experiment on the PR #7867 native crate

Date: 2026-12-14T22:21Z (from `date -u`). Subagent run; every number below is
`[pcc:unverified]` and toy-scope. Read-only w.r.t. all repos; nothing committed/pushed.

## What was run

Candidate: the native crate from isogeny-labs/crypto branch
`origin/research/prime-field-cube-root-leads-20261211` (PR #7867, "Prime-field
cube-root ECDLP: new decomposition-oracle leads"), head commit
`9b2a0ab65437b92fa8f3a1de4efa776d02cdaa8c` (2026-12-11). Extracted with
`git archive` into `/Volumes/SSD990-2/amadori-runs/CUBEROOT/extract/` (no checkout over
the live worktree). Zero crate dependencies → fully offline build.

Environment: macOS (darwin), rustc/cargo 1.93.1 (Homebrew),
`CARGO_TARGET_DIR=/Volumes/SSD990-2/amadori-runs/CUBEROOT/target`,
`TMPDIR=/Volumes/SSD990-2/llm/tmp/opencode/tmp`. Source sha256 manifest:
`logs/source-hashes-sha256.txt`.

Commands and raw logs (stdout+stderr+exit preserved):

| Command | Log | Exit |
|---|---|---|
| `cargo test --release` | `logs/cargo-test-release.log` | 0 |
| `cargo run --release` (README-literal) | `logs/cargo-run-release.log` (first attempt, see §3) | 101 |
| `cargo run --release --bin prime-field-cube-root-leads` | `logs/cargo-run-release.log` | 0 |
| `cargo run --release --quiet --bin lexleast -- 101 3 7 3 2 18` | `logs/lexleast-cli-smoke.log` | 0 |

## 1. Test suite — claim "10/10" checked

`cargo test --release`: **10 passed; 0 failed** (0.30s), exit 0. Includes
`tests::mirror_encoding_vectors` (the eight pinned external-mirror vectors),
`tests::end_to_end_recovers_scalar`, `tests::general_chain_matches_specialized_and_references`,
`tests::semaev_m2/m3_matches_dp_and_brute`, `tests::quadratic_cache_preserves_counts`,
`tests::lexleast_matches_brute_minimum`, `tests::greedy_walk_finds_valid_decomposition_when_one_exists`,
`tests::s3_quadratic_matches_direct`, `tests::sqrt_and_group_law`.

## 2. Demo run — "all hard checks pass" checked

`cargo run --release --bin prime-field-cube-root-leads`: **HARD CHECKS: PASS**, exit 0,
~1.0 s wall. `runs/raw-result.json` (schema `prime-field-cube-root-leads/v1`, tier
`toy`, `hard_ok: true`) written fresh.

Independent checks of the run's own claims (vs `committed-runs-backup/`, the artifacts
committed on the branch):

- **Determinism**: fresh `raw-result.json` and `run-output-20261211.txt` are
  **byte-identical** to the committed ones (sha256 `ff0fb55e…` and `e7830067…` match).
- **Panel**: JSON `panel` has exactly **129 cases** (PR claim "129/129"); aggregate
  counters match REPORT §3.2 exactly (e.g. p=4093,m=3: sem_quad 494, sem roots 6,882,
  sem_adds 5,890, dp_adds 54,922, dp_trans 55,354; brute not run for p≥1019 → explicit
  nulls).
- **Fits**: match REPORT §3.2 to all printed digits (m=2: 0.0947 / 1.2347 / 0.4685 /
  1.1542; m=3: 1.6055 / 2.1557 / 0.6691 / 1.5187).
- **End-to-end**: JSON `end_to_end` has **9 rows, all ok**, including the cube-root
  arity: `p=37 n=31 m=6: true (rank 4/4, attempts 5, relation-logs==control true,
  recovered true)`; also m=2/3 at p=37/101/251/1019 (ranks 8/8, 4/4, 20/20, 12/12,
  32/32, 10/10, 52/52, 16/16).
- **General panel**: 50 rows, all `OK` (count == DP), m=2..6 on the five fixtures;
  several m=4/m=6 cells legitimately count 0 (no generic decomposition in the tiny
  boxes) — retained, not hidden.
- **Search panel** (Lead F, negative): 30 rows present as claimed.
- **Cache panel** (Lead C): 6 rows present as claimed.

### Fixture-curve independence check (my own verification, not the crate's)

The e2e curves come from `prime_order_curve(p)` (scan a∈0..11, b∈1..11, singular and
anomalous excluded, prime order required), i.e. they are **not** the panel fixtures
(37,2,5) etc. I re-derived them independently in Python:
p=37→(a,b)=(2,8), #E=31 (prime, ≠p); p=101→(6,9), #E=83; p=251→(1,4), #E=271;
p=1019→(11,6), #E=997. All prime-order and non-anomalous, matching the run's n values.
The m=6 recovery therefore really sits on a prime-order non-anomalous toy curve.

### lexLeast CLI spot check

`lexleast 101 3 7 3 2 18` (R=(2,18) on y²=x³+3x+7 mod 101) prints
`lexLeast string (12 bits): 010001100111`, decomposition `[(2,18),(3,12),(3,89)]`,
`checked: sum == R: true, generic: true` — **identical to pinned mirror vector #7** in
`runs/external-mirror-crosscheck.txt` (which itself shows all eight vectors matching the
compiled Kaarelson-mirror binary `engine_lexleast.rs`). Note the decomposition is
"trivial" (R + (P, −P)); the tool reports it as found, which is correct lexLeast
behavior for this target.

## 3. Failures / omissions / drift found (honest list)

1. **README command drift**: the literal `cargo run --release` from README.md/REPORT.md
   fails on cargo 1.93.1 with exit 101 — "could not determine which binary to run"
   (two `[[bin]]` targets, no `default-run` key). Needs `--bin
   prime-field-cube-root-leads`. Minor doc/environment drift, not a correctness issue.
2. **CLI ergonomics**: the `lexleast` binary panics with a bare `assert!` ("R is not on
   the curve") on off-curve input instead of a clean error. Cosmetic.
3. **Scope limits already admitted by the crate itself** (checked consistent, not
   contradictions): the m=6 fixture is confined to the smallest curve (p=37); the
   general chain still enumerates B^{m−1} candidates; counters are unpriced mixed units;
   brute force not run at p≥1019 (explicit JSON nulls); no wall-time, rho, or asymptotic
   claim; "not a cube-root solution" (REPORT §4).
4. **Not re-checked here**: the external mirror binary was not recompiled in this run
   (crosscheck relies on the committed vectors + the pinned `mirror_encoding_vectors`
   test, which passes); the Lean proofs of upstream fast-ecdlp were not rebuilt (needs
   Mathlib + ~10 GB per the repo's own notes); no cold-cost or matched-rho comparison
   was attempted (none is claimed by the crate).

## 4. Fallback experiment

Not triggered: the preferred candidate built and ran offline, so the standalone
Bernstein–Lange toy (precompute ~l^{2/3}, table ~l^{1/3}, online ~l^{1/3} vs rho/BSGS
~l^{1/2}) was not needed. It remains available as a follow-up if interpretation 2 of
AUDIT.md (Bernstein–Lange as the intended referent) is confirmed by the user.

## 5. Relation to the "frized" question

This crate is the repo's most relevant *executable* cube-root candidate regardless of
which reading of "frized" is intended (AUDIT.md): it is the newest leads PR on the
prime-field cube-root ECDLP lane, built on the Kaarelson mirror, and its m=6 recovery is
the campaign's cube-root-arity correctness milestone. Its own verdict stands: component
success at toy scope, general cube-root algorithm still open.

## Artifacts

```
/Volumes/SSD990-2/amadori-runs/CUBEROOT/
  AUDIT.md                      ← Part A (referent identification)
  RESULTS.md                    ← this file
  logs/cargo-test-release.log   ← raw stdout/stderr/exit
  logs/cargo-run-release.log    ← raw stdout/stderr/exit (both attempts)
  logs/lexleast-cli-smoke.log   ← CLI spot check
  logs/source-hashes-sha256.txt ← sha256 of every extracted source file
  extract/research/prime_field_cube_root_leads_20261211/  ← git-archive @ 9b2a0ab6
  committed-runs-backup/        ← branch-committed runs/ artifacts (pre-rerun copies)
  target/                       ← CARGO_TARGET_DIR build output
```
