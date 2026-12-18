# Faster verification of supplied addition witnesses

The guarded chord check verified ordinary supplied witnesses 1.32–1.56× as fast as the denominator-cleared verifier in the point-only benchmark. With all three membership checks included, the ordinary all-valid case improved by 1.12–1.23×. Exceptional-only batches usually favored the denominator-cleared verifier. These are stage timings for already-supplied synthetic witnesses. An end-to-end ECDLP speedup remains unmeasured. [Lead 001](001-014.md#001-boundary-components-in-addition-relations) · [Lead 005](001-014.md#005-determinantal-structure-in-relations) · [Lead 089](086-100.md#089-arithmetic-cost-reporting-under-backend-changes)

## Exact check

Let `P=(x₁,y₁)`, `Q=(x₂,y₂)`, and `R=(x₃,y₃)` be canonical affine points on the same smooth short Weierstrass curve over a prime field of characteristic greater than three. If all three abscissas differ, `P+Q=R` holds exactly when

```text
(y₂−y₁)(x₃−x₁) + (y₃+y₁)(x₂−x₁) = 0 mod p.
```

The equation puts `−R` on the nonvertical line through `P` and `Q`. The three distinct abscissas give three distinct roots of the cubic obtained by substituting the line equation. The group law sends `P+Q` to the reflection of the third intersection. In this branch the expression uses two field multiplications, five additions or subtractions, and zero inversions.

The other cases use denominator-cleared addition. Infinity is handled by the identity law, and two finite inputs with equal abscissas and opposite ordinates give infinity. In the remaining cases let `n/d` be the secant slope or the tangent slope for a repeated input. The guards guarantee `d ≠ 0 mod p`. For a finite result the test requires both equalities

```text
n² = (x₁+x₂+x₃)d² mod p
(y₃+y₁)d = n(x₁−x₃) mod p.
```

Dividing by the nonzero powers of `d` recovers the affine addition formulas. The ordinary all-valid branch of the cleared implementation uses three nonsquaring products and two squares. The affine oracle uses two nonsquaring products, one square and one inversion on the same branch. These counts treat squares as separate operations and omit the shared equality checks.

The exhaustive comparison covered all 267,744 triples on the smooth short models over F5, F7, and F11, of which 20,832 were true. Both inversion-free methods agreed with the affine oracle on every triple. Additional F17 controls cover a valid repeated chord intersection, a false repeated intersection that makes an unguarded determinant vanish, an off-curve point on the chord, and a noncanonical coordinate. When a row comes from an untrusted source, the wrapper checks canonical coordinates and the curve equation before testing the relation. The experiment assumes one fixed, certified smooth curve.

## Timing

The benchmark pre-generates 8,192 triples per workload over each field `p ∈ {1019, 65519, 16777199, 2147483647}` on the model `y²=x³+2x+3`. The deterministic fixtures are seeded by `p`. The valid workload uses distinct abscissas. The half-false workload changes every other answer to a different on-curve point. The exceptional workload mixes identity, inverse, doubling, and repeated-intersection rows. Each time includes looping over the supplied rows and counting accepted decisions. The membership-checked mode also checks all three points. Fixture preparation and agreement checks occur before timing.

Each time below is the median of three process-level medians, with 15 passes per method per process and rotated method order. The table reports nanoseconds per row. The machine was an x86-64 Intel Xeon Platinum 8573C running CPython 3.12.14. The speedup column compares the chord method with the faster of the affine and cleared methods in that row. These observations depend on the arithmetic backend and workload.

| Field bits | All-valid workload | Affine | Cleared | Chord | Speedup versus best control |
| ---: | --- | ---: | ---: | ---: | ---: |
| 10 | Point-only | 703.1 | 422.2 | 320.8 | 1.32× |
| 16 | Point-only | 935.6 | 473.8 | 348.2 | 1.36× |
| 24 | Point-only | 1136.0 | 498.8 | 320.6 | 1.56× |
| 31 | Point-only | 1676.1 | 768.1 | 521.7 | 1.47× |
| 10 | Membership-checked | 1207.1 | 947.9 | 833.3 | 1.14× |
| 16 | Membership-checked | 1728.3 | 1222.5 | 1095.9 | 1.12× |
| 24 | Membership-checked | 1887.6 | 1300.2 | 1057.4 | 1.23× |
| 31 | Membership-checked | 2616.8 | 1661.2 | 1465.1 | 1.13× |

For half-false batches the chord speedup was 1.18–1.33× point-only and 1.08–1.12× with membership checks. For exceptional-only batches the chord fell to 0.78–0.89× point-only and was close to parity with membership checks. At 31 bits the three membership-checked exceptional process ratios ranged from 0.99 to 1.05. The exceptional branch pays the dispatch cost and then runs the cleared check. A native projective verifier and a measured mix of workloads from a complete implementation are still missing from the comparison.

## Effect on total cost

If relation verification accounts for fraction `f` of the total baseline runtime and the stage speeds up by `s`, keeping all other costs fixed, the total runtime becomes `1−f+f/s` times the baseline runtime. With the measured 31-bit membership-checked timings, a 10% verifier share would yield about a 1.2% reduction in total runtime. Verification would need to occupy roughly 42% of the baseline for a 5% total time reduction. This model gives a threshold to check in an actual profile. The lab's historical group-operation counts and these stage timings use different units. [Matched comparisons](../../content/research/index-calculus-vs-rho.md)

## Replay

```sh
python3 research/prime-field-ecdlp-followups/relation-verification.py --checks-only
python3 research/prime-field-ecdlp-followups/relation-verification.py --repeats 15
```

The benchmark runs the three verifiers against identical supplied rows and asserts that their decisions agree. [Replay source](relation-verification.py) · [Affine oracle](../../tools/sitegen/worked/arith.py)
