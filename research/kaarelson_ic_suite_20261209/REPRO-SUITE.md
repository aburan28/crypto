# Iteration 8 — upstream index-calculus suite reproduced on a second host

**Date:** 2026-12-09, this host (64 cores, numpy 2.3.5, Linux x86_64).
**Source tree:** the vendored upstream in
`crypto:research/prime_cube_threshold_20261207/upstream_fast_ecdlp/scripts/index_calculus/`
(crypto repo at origin/main `9e0d7c79b2`; the two scripts whose SHA-256 were
pinned in iteration 7's note are unchanged here). Every run below was executed
from inside its own folder, as the upstream README requires.

## Results (final line per command, compared with the recorded expectation)

| folder | command | this host | recorded expectation |
|---|---|---|---|
| every_order_toy | `python3 toy_ic.py 1000 3000 4747` | `SUMMARY: 28/28 instances recovered d correctly` / `PASS toy_ic` | `PASS toy_ic` (26/26 recorded run; args unrecorded) |
| theorem5 | `python3 run30.py 20261031 12` | `SUMMARY 48/48 recovered d correctly; 3s` / `PASS` | `PASS` (48/48) |
| theorem5 | `python3 run_hard.py` | `SUMMARY hard noncyclic n2>=3: 12/12` | `SUMMARY ...: 12/12` |
| theorem5 | `python3 stress.py` | `stress(1): ok=10 none=0 WRONG=0` | same |
| theorem5 | `python3 lemma3.py 31 120` | `297/297 ... generate K_l; non-generating: []` / `of which l=2: 76/76` | `of which l=2: 76/76` |
| theorem5 | `python3 uniformity.py 3 40000` | `UNIFORMITY_EXPERIMENT consistent with Lemma 2` | same |
| theorem5 | `python3 test_linalg.py` | `linalg unit tests: 517 cases, failures 0 PASS` | `517 cases, failures 0 PASS` |
| theorem6 | `python3 s1_test.py` | `PASS s1_test` | same |
| theorem6 | `python3 s2_test.py` | `PASS s2_test (z - sigma(Ay) exactly uniform ...)` | same |
| theorem6 | `python3 toy66.py 66 12 uniform` | `PASS toy66` | `PASS toy66` (72/72) |
| theorem6 | `python3 toy66.py 66 8 uniform noph` | `FAIL toy66` | `FAIL toy66` (by design, 35/48) |
| theorem6_kernel_sampling | `python3 run_toy.py 1000 5000 4747 20` | `PASS toy_l62` | same (144/144) |
| theorem6_kernel_sampling | `python3 run_tests.py` | `PASS tests` | same |
| theorem1_planted/impl_a | `python3 toy_l97.py 97 40` | `PASS toy_l97` | same (231/240) |
| theorem1_planted/impl_a | `python3 run_adv.py 80` | `PASS run_adv` | same (20/20) |
| theorem1_planted/impl_a | `python3 run_adv.py 100` | `PASS run_adv` | same |
| theorem1_planted/impl_a | `python3 wied_dixon.py` | `PASS wied_dixon` | same |
| theorem1_planted/impl_b | `python3 run_pipe.py cyc 67 200 1 first 4 30` | `RESULT cyc l=67 policy=first f=4 m=30: rounds=200 ok=191 singular_B=9 ... howell_fail=0 wrong=0` | `RESULT ... wrong=0` |
| theorem1_planted/impl_b | `python3 p1_test.py` | `M=1000003: accept rate 0.8831  chi2 ... z=-0.08 ...` | `M=1000003: accept rate ...` |
| theorem1_planted/impl_b | `python3 wied.py` | `PASS wied` | same |

All 20 commands reproduce their recorded final lines on this host, including
the by-design negative control (`FAIL toy66` without Pohlig-Hellman). The
`run_pipe.py` seed was not recorded upstream; a different seed gives different
counts with the same verdict, per the upstream README - the verdict line, not
the counts, is the reproduction target.

## What this verifies, and the one thing it cannot

- Verifies: the finite numerical claims behind the index-calculus layer of
  *A Fast Algorithm for Elliptic-Curve Discrete Logarithms* (Kaarelson 2026) -
  recovery counts across group structures, Lemma 3 generation, Lemma 2
  uniformity (with a biased negative control), linear-algebra unit tests,
  Theorems 5/6 toy recoveries with and without Pohlig-Hellman, kernel
  sampling, and both planted-diagonal implementations (impl_a and impl_b) -
  reproduce independently on a second host. Together with iteration 7
  (`research/kaarelson_repro_20261209/REPRO.md`: network value-equals-count
  and size-bounds exact parts) the non-Lean numerical layer of the paper is
  now reproduced on two hosts.
- **Cannot verify here:** the decomposition engine's step counts against the
  Lean-stated bound `C_k * 2^{L/k}`. Every toy script above replaces the
  engine with a **brute-force decomposition oracle** ("Brute-force
  decomposition oracle in place of the engine", `toy_ic.py` header), so no
  engine step counts exist in these scripts to measure. The bound remains a
  formal-verification object (the lab's Lean audit at
  `crypto:research/prime_cube_threshold_20261207/`, incl. `V2_COUNTING_STATEMENT_AUDIT.md`);
  a finite engine run is still unmeasured and is the next candidate on this
  track (it needs the engine itself, not the toys).
- Not verified: the asymptotic theorem and its hidden constants, crossover
  sizes, or the separate Liu-Zhang-Ren / Sulmone-Jarvis claims (iteration 6
  scoped LZR; this note is about Kaarelson).
