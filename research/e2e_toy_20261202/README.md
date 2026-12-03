# End-to-end toy ECDLP via index calculus (2026-12-02)

`e2e_toy_ecdlp.sage` runs the full pipeline at toy size and verifies every
recovered logarithm:

1. **Curve and order.** `p = next_prime(2^bits + 2^{bits-2})`, random curve
   until the group order `r` is prime.
2. **Factor base.** All points with abscissa `x < 2^{bits/2}`, both signs.
   At bits=16 this is 274 points, close to `sqrt(r) = 286`.
3. **Relations.** For random `u, v`, the target `R = uP + vQ` is decomposed by
   meet-in-the-middle over the factor base (`R - A2 == A1`). A hit gives
   `u + v·k ≡ d(A1) + d(A2) (mod r)`.
4. **Linear algebra.** Collect until the `(|FB|+1)`-column system (dlogs plus
   the unknown `k`) has full rank, solve over `F_r`.
5. **Verification.** Every recovered dlog is checked against its point, and the
   recovered `k` against `Q = [k]P`.

## Runs

```
$ sage e2e_toy_ecdlp.sage 12
p=5147 r=5113 |FB|=64 k=1373
relations: 175 in 475 targets
rank=65 / 65  dlogs verified: True  k recovered: True  total 0.8s
E2E OK bits=12 ...

$ sage e2e_toy_ecdlp.sage 16
p=81929 r=81953 |FB|=274 k=39596
relations: 1150 in 3182 targets
rank=275 / 275  dlogs verified: True  k recovered: True  total 32.9s
E2E OK bits=16 ...
```

## Pipeline lesson found by running it

With 2-term relations the coefficient matrix of the dlogs is the **incidence
matrix of a graph** (one edge per relation). If that graph is disconnected,
the dlogs are determined only up to a shift per component: the first run had
48 vertices, 68 edges, two components, rank 47 of 49, and a failed
verification. The pipeline now collects relations until the system has full
rank (the relation graph is connected), which is what makes the solve and the
verification agree.

## Continuing

The bit size is a command-line argument (`sage e2e_toy_ecdlp.sage 12,16,18,...`),
and costs grow like `|FB|` relations times `|FB|` lookups per relation, i.e.
`O(r)` per size step at the MITM oracle. The oracle is the honest `sqrt(r)`
one; the campaign's negative results are about beating it, not about this
pipeline.
