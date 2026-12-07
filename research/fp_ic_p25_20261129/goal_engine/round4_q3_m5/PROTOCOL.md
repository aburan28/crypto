# Frozen protocol: Q3 integer structure at m = 5

Date frozen: 2026-11-30. Task branch:
`codex/decomp-q3-m5-structure-20261130`. Result draft PR #5894. Every
experimental number produced under this protocol is `[pcc:unverified]`.

## 1. Question and bounded claim

The pinned target needs an m = 5 decomposition query in time `B`, where the
factor base has size `B = r^(1/5)`. A reusable generic triple table still scans
`Theta(B^2)` base pairs per residual. This study asks whether the small integer
x-coordinates of the Q3 minimal model give a held-out filter that keeps at least
99.9% of five-point decompositions while retaining at most about `4/B` of those
pair probes.

The study can advance one of the frozen label or height filters to a separate
implementation study. It cannot establish an ECDLP solver, an asymptotic
speedup, or a PCC claim. A null result is bounded to the labels, thresholds,
curve pair, base ladder, and decision gates below.

## 2. Sources checked before choosing the test

The repository-mandated research-KB status, search, theorem, source, and context
tools were absent from this runtime. The fallback search used the following
repository evidence and primary sources.

- `../Q3-integer-structure.md` gives the minimal weighted-height model, the m =
  4 residue tests, and the unrun m = 5 follow-up.
- `../../leads/d_engine/P1-structured-base.md`,
  `../../leads/d_engine/P3-coordinate-algebra.md`, and
  `../../sweep/R10-kaarelson-and-primefield-ic-e2e.md` identify the missing
  per-residual filter and the relevant finite-size limitations.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, ePrint 2004/031, defines bounded modular decomposition through the
  summation polynomials: <https://eprint.iacr.org/2004/031.pdf>.
- Jacobson, Koblitz, Silverman, Stein, and Teske, *Analysis of the Xedni Calculus
  Attack*, Designs, Codes and Cryptography 20 (2000), explains why rational
  lifting alone almost surely fails asymptotically:
  <https://pages.cpsc.ucalgary.ca/~jacobs/PDF/xedni.pdf>.
- Kaarelson, *A Fast Algorithm for Elliptic-Curve Discrete Logarithms*, version
  2, supplies a counting-engine decomposition oracle and explicitly places its
  proven finite crossover far outside executable sizes:
  <https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf>.
- The current automated multivariate Coppersmith framework retains the
  zero-dimensional-ideal heuristic for more than one unknown. It does not turn
  the Q3 residue observation into a filter:
  <https://opencryptology.org/2025/2075/versions/20251113T020902Z.pdf>.

These sources motivate a direct held-out filter test. They do not supply the
filter tested here, and no novelty claim is made.

## 3. Frozen public fixture

All arithmetic is over `p = 100000007`, a public synthetic prime. The matched
isomorphic models are

```
E_random:  y^2 = x^3 + 58331705 x + 12739402
E_minimal: y^2 = x^3 - 500 x - 35622
u^2 = 72529561, u = 62713829
```

The map from `E_random` to `E_minimal` is
`(x,y) -> (u^2 x, u^3 y)`. The checker must verify the coefficient identities,
nonsingularity, and every mapped residual.

The fixture is the first output of the existing Q3 minimal-model search seeded
by the first 64 big-endian bits of
`SHA256("fp_ic_p25:q3_m5:fixture:v1")`. It was selected before any m = 5
relation was enumerated.

For each model and `X in {128,192,288,432}`, the signed factor base contains
both points `(x, y)` and `(x, -y)` for every integer `1 <= x <= X` with a
nonzero square right-hand side. A relation may use at most one point above each
x-coordinate.

## 4. Frozen residuals and controls

There are 16 matched residuals. Residual `i` is obtained on `E_random` by
hash-to-curve with the stream named
`fp_ic_p25:q3_m5:residual:v1:<i>`. Candidate x-values come from SplitMix64
seeded by the first 64 big-endian SHA-256 bits of that string. The first
quadratic-residue right-hand side is used with the smaller square root. Its
image under the frozen isomorphism is the `E_minimal` residual.

- Residuals 0 through 7 are discovery data.
- Residuals 8 through 15 are confirmation data.
- No label, modulus, height threshold, or decision gate may change after the
  producer observes either half.

Eight random-hash label streams are frozen by
`fp_ic_p25:q3_m5:random_label:v1:<stream>`. The value on a group point is
SplitMix64 of its canonical encoded coordinates and the stream seed, reduced
modulo the requested modulus. These controls undergo the same discovery and
confirmation selection as the integer labels.

The relation-label diagnostic uses 128 Fisher-Yates permutations of the unique
base x-labels. Their streams are named
`fp_ic_p25:q3_m5:permutation:v1:<model>:<X>:<j>`. A permutation is fixed across
all residuals in its cell, so discovery selection cannot exploit a new
permutation on confirmation data.

## 5. Exact m = 5 enumeration

For every model, X, and residual R, enumerate every unordered five-point tuple
with distinct x-coordinates and sum R.

1. Materialize and sort every allowed unordered triple by its full group sum.
2. Enumerate every allowed unordered pair W and look up `R - W` in the triple
   table.
3. Reject overlap in x-coordinates, replay the five-point sum, canonicalize the
   five signed point IDs, and deduplicate the ten pair/triple partitions.
4. Retain every unique relation tuple. No sampling of positive relations is
   allowed.

The producer and checker must be separate programs. They may use the same
frozen fixture and streams, but must independently regenerate factor bases,
residuals, triple tables, relation sets, costs, and result statistics.

## 6. Primary filter panel

For each pair probe let `W = P_i + P_j` and `T = R - W`. A point at infinity
has label zero. For an affine point, freeze four integer labels:

- `x`: the least nonnegative x-coordinate.
- `num` and `den`: the canonical shortest nonzero lattice vector `(n,d)` with
  `n = x d (mod p)`, normalized by positive d and lexicographic tie breaking.
- `num_plus_den`: `n + d`.

For each label and `M in {32,128,512}`, compute

`delta = h(W) + h(T) - h(R) (mod M)`.

For each model, X, label, and M, discovery data choose a set S of defect bins
by deterministic greedy set cover. At each step choose the lowest bin that
recovers the most still-unrecovered discovery relations through at least one of
their ten pair partitions. Stop at 99.9% pooled discovery recall. If discovery
has fewer than 100 relations, that cell is diagnostic only.

Apply the unchanged S to confirmation residuals. Record, for every residual,
relation recall and the fraction of all pair probes whose defect lies in S.
The eight random-hash controls use the identical procedure.

### Primary advance gate

An integer label and modulus advances only if all conditions hold at both
`X = 288` and `X = 432` on `E_minimal`:

1. Pooled confirmation recall is at least 0.999. Every confirmation residual
   with at least 100 relations has recall at least 0.99.
2. Median confirmation keep fraction is at most `4/N`, where N is the signed
   factor-base size.
3. Its keep fraction is at most half the matched `E_random` keep fraction at
   the same label and modulus.
4. Its keep fraction is at most half the best of the eight random-hash controls
   that reaches the same recall.
5. The complete charged query work, including label evaluation and all failed
   probes, is below the unfiltered pair-probe count. Operation counts are
   primary. Process wall is diagnostic.

The constants give a fourfold slack over the required factor-N reduction. A
cell that only reduces retained matches after all pair probes have already been
read does not pass.

## 7. Height-filter panel

For every pair sum W, compute
`height(W) = log_p(sqrt(n^2+d^2))` from the same canonical shortest vector.
Freeze thresholds `{0.25,0.30,0.35,0.40,0.45}`.

Discovery chooses the smallest threshold that recovers at least 99.9% of
relations through at least one of their ten pair partitions. Confirmation uses
the unchanged threshold. It advances only under the five primary advance
conditions above, replacing defect-bin keep fraction by the fraction of base
pairs below the threshold.

A positive control generates 40,000 residues `n/d mod p` with independent
`1 <= n,d < p^0.3`. It must have mean height below 0.30 and at least 99% of
samples below 0.40.

## 8. Secondary residue diagnostic

For every retained relation, compute the elementary symmetric functions
`e1,...,e5` of its five integer x-labels modulo each prime in
`{3,5,7,11,13}`. Compare the actual histogram with the 128 frozen label
permutations.

A diagnostic repeats only if the same `(e_k,q)` has a Pearson statistic above
all 128 permutation controls in at least six of eight discovery residuals and
at least seven of eight confirmation residuals at X = 432, and the median
minimal-model statistic is at least twice the matched random-model statistic.
This panel rechecks the unexplained m = 4 `sum` statistic. Passing it does not
pass the primary filter gate because a fixed small modulus can give only a
constant-factor filter.

An injected control that retains only relations with `e1 = 0 (mod 3)` must
exceed every permutation statistic in every cell with at least 100 relations.

## 9. Cost ledger and scaling outputs

Retain exact counts for factor-base points, allowed pairs, allowed triples,
group additions, inversions, sorted records, pair probes, binary-search calls,
candidate matches, overlap rejects, replay rejects, unique relations, label
evaluations, and bytes of the peak triple table.

Fit ordinary least squares slopes against signed factor-base size for

- triple setup records, expected slope 3,
- unfiltered pair probes per residual, expected slope 2,
- the best passing filter's kept probes, if one exists.

The target slope for per-residual probes is at most 1. A fixed-size wall ratio
or a reduction in emitted matches is not an exponent improvement.

## 10. Evidence and fail-closed rules

The committed evidence must contain the seed manifest and its SHA-256, source
commit, exact commands, isolated-run conditions, raw relation and histogram
data, producer metadata, checker report, result summary, and SHA-256 bindings.
Compressed raw evidence is permitted. The checker must reject any mutation to
the manifest, raw data, metadata, or retained result.

Abort rather than reinterpret if a fixture identity fails, either program
disagrees on a factor base, residual, cost count, relation set, statistic, or
gate, a positive control fails, memory exceeds 2 GiB, or a cell exceeds 20
minutes. A failed or censored cell stays in the result and cannot be replaced
by a larger budget after outcomes are known.
