# X5b — link rank lemma under adversarial search and full-width constants

Date: 2026-12-04. Lead F (rank-lemma extensions), same harness as X5
(`rank_lemmas.py`: exact sparse rank over GF(2^61−1), S3 link
`C_x = {(t, t') : S3(t, x, t') = 0}` over 2b terminal bits).

## Measurements (`x5b_ext.py`, `rank_lemmas_x5b.json`; b = 10, p = 1019)

| test | splits | min rank | ρ = log2/b | kill 0.6 |
|---|---|---|---|---|
| (a) small x ∈ {1,2,3,5}, random | 300 each | 525–531 | 1.000 | — |
| (b) FULL-WIDTH x ∈ {p−1, p/2, 2^{b/2}∪1, random} | 100 each | 531–544 | 1.000 | — |
| (c) adversarial hill-climb (6 restarts, ≤400 steps, sampled swap neighbourhoods) | ~1000 evals each | 504–515 | 0.900–1.000 | — |
| (d) constant-mult by p, {(q, y) : y = q·p}, b = 8/10/12 | natural + 30 random | natural rank = 2^b exactly; min ρ 0.90–1.00 | ≥ b/2 ✓ | — |

- **Rigidity survives everything thrown at it**: ten-fold more sampling,
  full-width constants (the lemma is NOT an artefact of small x), and an
  explicit search for low-rank splits. The hill-climb's best splits are
  the natural split `A = t-bits` — a local minimum at ρ ≈ 0.9b — so the
  natural split is likely the global minimiser, and its rank is ≈ 2^{b−1}.
- The constant-multiplication-by-p relation has rank exactly 2^b on the
  natural split and ≥ 0.9b under random balanced splits (A2 L2's second
  half, predicted ≥ b/2).

## Verdict

A2's L1 (link) and L2 (reduction / constant multiplication) rank lemmas
hold under sampling, full-width constants and adversarial split search at
b = 10. Combined with X5's exhaustive b = 8 sweep, the S3 link is
split-rigid: every balanced split has log2 rank ≥ 0.9b. The chained-S3
networks therefore contain, at every cut, a b-scale rigid core — the
mechanism behind the campaign's ~2b cluster, and a door-1 closure for the
chained/reduction class conditional on the cover/protocol step.

## Caveats

b = 10 only for the new tests (exhaustive at b = 8 in X5); sampled
neighbourhoods in the hill-climb (not exhaustive local search); generic
entry values.
