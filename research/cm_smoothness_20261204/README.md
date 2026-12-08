# CM-smoothness on E(F_p): measured coset laws, and why the structure gives no relations

Research record, OpenCode session of 2026-12-04/05, PR #6900. Toy curves
(seeded random prime-order curves at 2^13, 2^16, 2^19, 2^22) and one public
benchmark curve (`y² = x³ − 3x + 21` mod 2147483647). The result is a
negative one for one specific structure. There is no `PCC-*` claim, no
leaderboard or benchmark row, and no performance claim.

## Question

The folklore this note replaces, as recorded from Akshima et al. (v1.0,
section 1.3): for finite fields, relations come from integer or polynomial
factorization and smoothness testing, "for elliptic curves, there is no
analogous notion of smoothness", so index calculus does not transfer.

The lab's knowledge base already holds the correction as an undeveloped
claim, `IDEA-20260815-3dc025`: an order with a norm does sit behind E(F_p),
and the missing ingredient is an effective coordinate, not the structure.
This PR asks two things about that structure. Does it have usable
smoothness statistics? And does it yield relations?

## Setup (definitions)

Throughout, `E/F_p` has `N = #E(F_p)` prime, `t = p + 1 − N` and
`Δ = t² − 4p < 0`. The identities below are elementary; they are recorded
here as definitions, not as results.

- `O = Z[pi] = Z[X]/(X² − tX + p)`; an element `(a, b)` means `a + b·pi`.
- Norm `N(a + b·pi) = a² + tab + pb²`, which is `|a + b·pi|²` in `C`.
- `nu(a + b·pi) = (a + b) mod N` (evaluation at `pi = 1`). Its kernel is
  `(pi − 1)O`: in the basis `{1, pi}` that ideal is spanned by `(−1, 1)`
  and `(−p, t − 1)`, of determinant `N`.
- Class `C_m = nu⁻¹(m)`: a translate of the lattice `(pi − 1)O`.
- The point `[k]G` (`G` a generator) is **CM-smooth** for `(B, X)` when
  `C_k` contains an element of norm at most `X` whose prime factors are all
  at most `B`.

Two consequences used below, both one-line: every `beta` in `O` acts on
`E(F_p)` as the integer `nu(beta)`, because `pi` fixes the rational points;
and `nu` is constant on each class, so `nu` reads the class index off any
representative.

## What was measured

Script `cm_smooth.py`, seed 20261204, rows in `cm_smooth_results.json`.
The committed rows come from a rerun of the committed script; two
consecutive runs produced byte-identical JSON (sha256
`7626b0a4813770901c0ad602fa878b119a299c9497787360f3ba77539959373c`).

### Instances

| id | p | t | N | Δ |
|---|---|---|---|---|
| p13 | 8017 | 25 | 7993 | −31443 |
| p16 | 37967 | 157 | 37811 | −127219 |
| p19 | 450557 | −853 | 451411 | −1074619 |
| p22 | 3495731 | −2011 | 3497743 | −9938803 |
| p31 | 2147483647 | −3989 | 2147487637 | −8574022467 |

### E1: ring and lattice checks

On every instance: `nu` is a ring homomorphism on 500 random pairs, the
class index is invariant over 2500 random representatives, the determinant
of `(pi − 1)O` is `N`, and the Gauss-reduced basis of `(pi − 1)O` has first
vector `(−1, 1)`, that is `pi − 1` itself.

| id | sqrt(N) | abs first basis vector | abs second basis vector | covolume N·sqrt(abs Δ)/2 |
|---|---|---|---|---|
| p13 | 89.4 | 89.4 | 7926.7 | 7.087e5 |
| p16 | 194.5 | 194.5 | 34678.2 | 6.743e6 |
| p19 | 671.9 | 671.9 | 348243.9 | 2.340e8 |
| p22 | 1870.2 | 1870.2 | 2948024.0 | 5.513e9 |
| p31 | 46341.0 | 46341.0 | 2145495703.2 | 9.942e13 |

The lattice is very skew: its shortest vector has length `sqrt(N)` and its
second basis vector has length of order `p`.

### E2: how many representatives a class has

For random classes `C_m`, the elements of norm at most `X = 16p²`, found by
enumerating the box that covers that disc. The count law compared against
is the lattice-point estimate `2·pi·X / (N·sqrt(abs Δ))`.

| id | classes | min-norm median / p² | min / p² | max / p² | measured count, median | estimate |
|---|---|---|---|---|---|---|
| p13 | 256 | 0.068 | 0.0000 | 0.243 | 4573 | 4558.8 |
| p16 | 256 | 0.060 | 0.0000 | 0.208 | 10793 | 10745.3 |
| p19 | 256 | 0.035 | 0.0000 | 0.148 | 43511 | 43611.4 |
| p22 | 128 | 0.045 | 0.0000 | 0.176 | 110541 | 111409.2 |

The estimate is within 0.5% at 2^13 to 2^19 and 0.8% at 2^22. The smallest
representative of a random class sits at a norm of order `p²`, with a wide
spread (the minimum over the sample is far below the median).

### E3: calibration against a random-integer model

For each class, its 512 smallest representatives. The model treats each
norm as a random integer of its size, so the class is B-smooth with
probability `1 − prod(1 − rho(u))`, `u = ln(norm)/ln(B)` (Dickman). The
table gives the measured fraction of smooth classes and the model's mean.

| id | B = p^0.25 | B = p^0.30 | B = p^0.35 | B = p^0.45 | B = p^0.55 |
|---|---|---|---|---|---|
| p13 | 0.102 / 0.012 | 0.211 / 0.023 | 0.387 / 0.092 | 0.746 / 0.751 | 0.961 / 1.000 |
| p16 | 0.059 / 0.008 | 0.172 / 0.020 | 0.395 / 0.109 | 0.879 / 0.842 | 0.996 / 1.000 |
| p19 | 0.039 / 0.009 | 0.133 / 0.028 | 0.383 / 0.164 | 0.996 / 0.923 | 1.000 / 1.000 |
| p22 | 0.008 / 0.009 | 0.039 / 0.026 | 0.148 / 0.156 | 0.820 / 0.909 | 1.000 / 1.000 |

Measured over model: at `B = p^0.25` and `p^0.30` the measured rate is 7 to
9 times the model at 2^13 and 2^16, 4.3 to 4.7 times at 2^19, and 0.9 to 1.5
times at 2^22. At `B ≥ p^0.45` the ratio is between 0.90 and 1.08 on every
instance. The excess shrinks as `B` grows, which fits a small-prime effect:
values of the form `a² + tab + pb²` are never divisible by inert primes and
are divisible by small split primes more often than random integers are.
The model was not refined to account for that; the raw ratio is reported.

### E4: two queries with a secret calibration

A class-exposure routine is modelled as returning `gamma·log_G(R) mod N`
for a secret random `gamma`. In 25 trials per instance it was asked for
two points, `P = G` and `Q = [xi]G`, and `xi` was computed as the quotient
of the two answers. Separately, the logarithm of a third point was read off
a random representative of its class, with no smoothness condition.

| id | two-query recovery | any-representative read-off | representatives not 2^20-smooth |
|---|---|---|---|
| p13 | 25 / 25 | 25 / 25 | 24 / 25 |
| p16 | 25 / 25 | 25 / 25 | 25 / 25 |
| p19 | 25 / 25 | 25 / 25 | 24 / 25 |
| p22 | 25 / 25 | 25 / 25 | 25 / 25 |
| p31 | 25 / 25 | 25 / 25 | 25 / 25 |

The representatives in the third column were factored afterwards; all but
two have a prime factor above 2^20. The scalars were chosen by the script,
so this is a demonstration of the arithmetic, not a solver run, and it
carries no `PCC-*` claim.

### E5: collisions without per-class access

On p16: 1500 elements of norm at most `16p²` with all prime factors at
most 512, sampled from the whole plane, against 1000 known-log targets and
1000 unknown-log targets.

| quantity | measured | expected |
|---|---|---|
| smooth elements found (of 178466 sampled) | 1500 | n/a |
| class indices hitting a known-log target | 44 | 39.7 |
| class indices hitting an unknown-log target | 50 | 39.7 |
| pairs with equal quotient `nu(alpha)/u` | 29763328 | 29753227 |
| of which pairs of two genuine hits | 946 | n/a |

The expected counts are `S·T/N` and `(S·T)²/(2N)`.

## Reading

The following is the session's interpretation of the tables above. It is
an unverified assertion, not a proof-carrying claim. [pcc:unverified]

- **The statistics are those of a smoothness notion.** The count law holds
  to within 1%, and the smoothness rate follows the shape of the Dickman
  curve, with a small-prime excess that fades as `B` grows.
- **Exposure inverts the method.** Any routine that returns a point's class
  index, under any fixed calibration, gives the discrete logarithm in two
  queries (E4). The representative need not be smooth. So a class oracle
  is not a cheaper first step that a relation search could build on: it is
  the answer. The factor base, the relations and the linear algebra of
  classical index calculus have nothing left to do once the class is
  known. [pcc:unverified]
- **Without exposure, the structure does not concentrate.** Elements
  collected without knowing which class a target lies in hit known-log and
  unknown-log targets alike at the rate `S·T/N` (E5), and the quotient
  pairs that were meant to isolate the calibration are 99.997% false.
- **What this does not show.** There is no lower-bound statement: E5 is a
  measurement at one toy instance, and the general claim that every access
  pattern pays a smoothness penalty is a heuristic. Nothing here bears on
  other candidate structures (coordinates, heights and lifts, isogenies).

## A screening rule for future structures

Classical index calculus on a cyclic group needs two things at once: an
exposure that can be computed cheaply and carries a factorization
structure, and an exposure that does not reveal the logarithm. `F_p*` has
both, because the integer `g^k` factors but does not give `k`.

| structure on E(F_p) | exposure with structure | does not reveal the logarithm |
|---|---|---|
| coset classes (this note) | yes, measured above | no: `nu` reads it off any representative |
| coordinates | no known factorization compatible with the group law | yes |
| heights and lifts (G31-002) | ordering only | yes |
| hashed factor bases (Akshima et al.) | none | yes |
| isogeny-side notions (G32-002) | untested | untested |

A proposal should name its exposure and show that the exposure does not
compute logarithms, before any relation search is staffed on it.

## Open threads

- A class-exposure routine that answers only on smooth classes, and whether
  it can be had without the logarithm.
- A formal statement of the E5 penalty in the generic-group advice model.
- The isogeny-side and height-side candidates against the screening rule.
- The small-prime excess in E3: a model over the split primes only.

## Sources checked (knowledge base)

- `IDEA-20260815-3dc025`: KB record
  `sha256:719841eabb00236186f89335d26690b9195eef0d2a044170fcd1c734f86e9ec1`,
  novelty-screen chunk
  `sha256:72ce2aab06d84bee7988168f724ed0df00d9f7cd29002c8ef0bf5f91df75f586`;
  origin `crypto-autoresearcher:ledger/proposals/IDEA-20260815-3dc025.yaml`
  at `fc70d15bb6e41544c5194eae9b70e45a83f1eb2b`.
- `research_goals_20261121_ic_tranche2_batch` (G32-002):
  `sha256:b5cde9d0473bbdb856c7422bc33abd87ae98ae6ad4854e65cf2739583ab7c18c`.
- `IDEA-20260726-004` (oracle simulability battery):
  `sha256:7c1b3d7bfe3053738c236d16d3b841a7a66d23f5a06cd4676699302873f1a07a`.
- `ecdlp_relation_preprocessing_accounting_20260718`:
  `sha256:04e51d8f31bd01551a1a4a618909db497e773c1372011649762f8cf622d6a3bf`.
- Literature: no external paper was read for this note. The Dickman
  function is used only as a model to compare against.

None of these records develops the coset laws or the exposure analysis;
the novelty screen of the first records zero hits for "CM coordinate".

## Reproduction

```
cd research/cm_smoothness_20261204
sage --python cm_smooth.py      # about two minutes, writes cm_smooth_results.json
sage --python make_report.py    # figure and REPORT.pdf from the JSON
shasum -c RESULTS_HASHES.txt
```

Seeds and every source of randomness are listed in `seed-manifest.json`
(sha256 in `RESULTS_HASHES.txt`). Files: `run1.log` is the stdout of the
committed run. Environment: SageMath 10.10.rc0, CPython 3.14.3, darwin/arm64.

The PNG is the 150 dpi render reduced to a 256-colour palette (about 48 KB),
so that it stays in Git under the repository's 64 KiB data-file limit
(`tools/artifacts/artifacts.py`). The PDF figure is the full-colour render.
