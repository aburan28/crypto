# Iteration 7 — independent reproduction of the upstream Kaarelson finite checks

**Date:** 2026-12-09, this host (64 cores, numpy 2.3.5, Linux x86_64).
**Source tree:** the vendored upstream in
`crypto:research/prime_cube_threshold_20261207/upstream_fast_ecdlp/`
(git tree of the crypto repo; scripts pinned by SHA-256 below). The upstream
README states the scripts recompute the paper's non-Lean claims and "can
fail"; none needs network access.

## Runs on this host

| script | SHA-256 | result | wall |
|---|---|---|---:|
| `scripts/network/check_network.py` | `1c9d9540326ff4fb849a4ecc88349b99582c2e66a28a1a59c259ce5e91de6a34` | **PASS** (168 instances exact counts; Definition 2; `U <= c*m*L` trend; `gP <= c'*m*L` for g in {1,4,16}) | 26 s |
| `scripts/size_bounds/run_exact_clean.py` | `373b5d6e683d627d02c36c21e2ee4ecdf7601c855300c16d5dd215a430837684` | **EXACT-PART PASS** (172 instances; clean-par exact parts; `factorization mismatches=0`) | 22 s |

Recorded upstream times on a 16-core Mac (Oct 31, 2026): 39 s and 142 s; this
host's 26 s / 22 s are same-or-faster, and both final lines match the
expected `PASS` / `EXACT-PART PASS` recorded in the upstream folders.

## What this verifies, and what it does not

- Verifies: the finite numerical claims behind the non-Lean parts of
  *A Fast Algorithm for Elliptic-Curve Discrete Logarithms* (Kaarelson 2026)
  reproduce independently on a second host: value-equals-count at 168 and 172
  instances, Definition 2, the two trend bounds, and the clean-par exact
  parts with zero factorization mismatches.
- Does not verify: the asymptotic theorem (`p^{2/m+o(1)}` with its hidden
  constants), the crossover sizes (`log2 log2 p >= 5e11` v1 / `6.292e7` v2 -
  astronomically beyond any field in use), the Lean engine build (the lab's
  separate audit lives at
  `crypto:research/prime_cube_threshold_20261207/`, including
  `V2_COUNTING_STATEMENT_AUDIT.md` and the Lean guards), or the separate
  Liu-Zhang-Ren / Sulmone-Jarvis claims (see iteration 6's scope check,
  `research/prime_ic_scope_20261209/`).
- The decomposition-step bound in the Lean statement (`C_k * 2^{L/k}`) was
  not re-measured here; running the engine itself is a separate experiment
  (next candidate), and the upstream `index_calculus/` toy scripts are the
  entry point.

## Loop status

With iteration 6's scope check (LZR recursion vacuous at every feasible size)
and this reproduction (Kaarelson's finite checks reproduce on a second host),
the external-claim track of the loop has: one scope refutation, one finite
reproduction, and the lab's existing Lean/counting audit; the remaining
strongest-sense candidates are the L1 A4/H_T gap closure and a finite-step
measurement of the Kaarelson decomposition engine itself.
