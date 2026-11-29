# Coordinate-input prime-field index calculus integration

Frozen before functional runs on 2026-11-29. Source: `examples/primefield_ic_e2e.rs`; independent replay: `verify.py`. The fixture contains coordinates, curve parameters, subgroup order, support, and query seed, but never the target scalar. The program samples `R=aG+bQ`, enumerates Semaev four-summand x witnesses with `first`, `multi:K`, or `all`, tries all sign lifts, checks the group equation, admits only rows with at least two factor-base entries, and performs large-prime-first modular elimination. A target pivot yields `d`; it must satisfy `dG=Q`. A failed or capped run reports null.

## Frozen development fixtures

- `toy.json`: first lexicographic non-singular `(a,b)` with prime group order above 20 for `p=101`, searching `a,b=1..9`. This is `(6,9)`, order 83. The generator is the first lexicographic affine point `(0,3)`; the target is `37G`. Support is the first 20 distinct x coordinates, taking the smaller y representative, with the first 10 as FB and rest LP. This is an ordinary prime-field functional fixture, not a performance instance.
- `b677.json`: reuses the 677-point support and public synthetic curve/target coordinates of the earlier Semaev B677 panel. Its target scalar is withheld from input. SplitMix64 seed is `7033315f6d340101`. Cap: 100,000 queries or 120,000 ms. The independent verifier will check the returned scalar using only points.

Development sequence: run toy `first`, `multi:4`, and `all` with their independent transcripts; then B677 `all`. Preserve failures. Record source hash, fixture and support hashes, transcript hash, ranks, and cold times. These development times are local diagnostic measurements only. A performance comparison requires a separately frozen EKS Spot protocol and an admitted shared-host run of both this program and the latest native graph control; no gain is claimed from these local runs.

## Limitations

The u32-sized field check and quadratic point-primality validator bound this implementation to research-sized ordinary prime fields. The dense pair table scales quadratically in support size. The explicit signed-couple graph control can expose more witnesses than one-per-root Semaev enumeration, so the new program is an independently replayable integration path rather than evidence for a faster asymptotic algorithm. Projective F4 and pair-lift remain gated by their own uncensored full-cost evidence.
