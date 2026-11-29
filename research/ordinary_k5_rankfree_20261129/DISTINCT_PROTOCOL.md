# Frozen distinct-point successor arm

Frozen on 2026-11-29 after the original arm's independently verified duplicate-query outcome, before implementation or execution of this arm. The original `PROTOCOL.md`, `run.py`, `result.json`, and `transcript.jsonl` remain the reference arm and are not rerun or rewritten.

Use the same public p101/order-83 fixture, exact `m=5` signed factor base, generic tuple rule, lexicographically least exhaustive oracle, SplitMix64 seed, 10,000-query/30-second caps, target-tagged row reduction, cold accounting, and independent replay as in `PROTOCOL.md`.

The only producer change is to remember every nonidentity sampled group point `R`, whether or not it decomposes. Count every sample as a query but skip all subsequent occurrences of the same `R` before table lookup or row admission. A recovery may be reported only if its dependency certificate has nonzero coefficients on relations for at least two **distinct** group points. If this does not occur before the cap, report null.

The independent verifier must rebuild the same cyclic group/table without importing producer code, replay the full query stream, enforce the distinct-point filter, check every row and the dependency certificate, and verify `dG=Q`. Preserve the original arm's earlier verifier failure and the successor's own failures. This is still an `O(B^5)` exhaustive toy oracle; no matched-rho or asymptotic speedup is claimed.
