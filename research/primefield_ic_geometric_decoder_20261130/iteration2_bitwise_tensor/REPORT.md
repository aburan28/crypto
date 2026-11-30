# Kummer-bit tensor-train decoder census

Date: 2026-11-30  
Protocol: [`PROTOCOL.md`](PROTOCOL.md)  
Disposition: **`TENSOR_DENSE_STOP`**  
Evidence status: `[pcc:unverified]`

## Result

The exact pair-support zero-test matrices have maximal tensor-train bond rank
under the frozen Kummer radix-four digit ordering.

All 96 natural geometry cells reconstruct the predecessor experiment exactly:
zero counts, pair-table hits, 811 witnesses, semantic/replay counts, ordinary
rank, both displacement ranks, Fourier support, NTT round trips and pivot
repeats match the committed Protocol 001 raw data.  The tensor run has 384
rows (natural, Gray, shuffled and rank-one arms), all rectangular ranks agree
under forward and reverse pivot orders, both complete outputs are
byte-identical, and the separately structured verifier passes.

At the decision sizes:

| target | `d` | natural max bond rank | algebraic capacity | normalized | TT parameters |
|---|---:|---:|---:|---:|---:|
| fresh | 32 | 16 | 16 | 1.000 | 1,568 |
| fresh | 64 | 64 | 64 | 1.000 | 8,736 |
| planted | 32 | 16 | 16 | 1.000 | 1,568 |
| planted | 64 | 64 | 64 | 1.000 | 8,736 |

Every one of the 12 field/sign cells behind each row has that exact maximum,
not only the median.  The natural maximum-rank fit has `log2` slope 1.2415 in
both target arms over `d=8,16,32,64`.

## Controls

- Gray coding changes none of the selected-cell maxima: 16 at `d=32`, 64 at
  `d=64`; it does not motivate the separately frozen Gray successor allowed by
  the protocol.
- The globally shuffled control also reads 16 and 64, so the natural/shuffled
  median rank ratio is exactly 1.0 in all four decision cells.
- The exact local-product control has every internal bond rank equal to one.
  Its parameter counts are 20 at `d=32` and 24 at `d=64`, confirming that the
  instrument detects a bounded tensor train when one is supplied.

The preregistered stop rule required normalized natural maximum rank at least
0.75.  Every decision cell is 1.0, so `TENSOR_DENSE_STOP` applies.

## Scope

This result stops bounded tensor-train rank only for:

- the exact square-free pair-support zero-test values;
- the frozen natural Kummer digit order;
- the tested fields and sizes.

It is not a lower bound for nonlinear semiring circuits, adaptive
decomposition trees, other factor bases, or every tensor network.  It also
does not supply or refute an end-to-end prime-field ECDLP algorithm.

The measurement used fully materialized matrices.  Even a low observed bond
rank would not by itself have supplied direct tensor-core construction or a
zero locator; the maximal result makes those missing bridges moot for this
representation.

## Receipts

```text
g++ -std=c++20 -O3 -Wall -Wextra -Werror -pedantic \
  tensor_zero_test.cpp -o evidence/tensor-zero-test
bash run.sh
```

Both admitted runs completed without a failed scientific attempt in this
iteration.  Diagnostic L0 wall times were 0.89 and 0.84 seconds; they are not
comparative benchmarks.

```text
raw A = raw B:
741eb4053389d9541a10f4f6738b9882c66efed1de3887f1f27d87e3e0a353fa

summary:
074873e7d2cd219487dd28a3b5086babc2cdaaebd9ae05ccd6eac97d8a67e887
```

The verifier reports `PASS`, 384 tensor rows checked, 96 predecessor cells
checked and the same `TENSOR_DENSE_STOP` decision.

## Next distinct leads

The next step should change algebra, not just reorder the same dense values.
Candidate mechanisms, in priority order:

1. **Multiplicative rectangle norms.**  Use the Kummer tower as an iterated
   norm in the zero/nonzero semiring and test whether a dyadic rectangle can be
   rejected without materializing its values.  This is nonlinear and is not
   bounded by the tensor ranks measured here.  It must be separated from the
   repository's already-known cyclic norm whose target output has degree
   `Theta(B)`.
2. **Elliptic-normal secant locator.**  Represent a four-point decomposition
   as an effective divisor in a linear system, then test whether Pluecker or
   theta coordinates admit a target-specific locator rather than another
   rank-only incidence condition.  Existing RR/Grassmann work is the mandatory
   closure boundary.
3. **Auxiliary ECFFT evaluation tree.**  Evaluate pair-support rational
   functions over an auxiliary smooth isogeny chain, while explicitly proving
   how its coordinates map to the target curve's addition law.  Without that
   bridge it is only fast evaluation on the wrong algebraic object.

Each requires its own literature/closure audit and frozen protocol.  Repeating
ordinary rank, Fourier rank, natural/Gray tensor rank or a global shuffle is
closed by the two experiments in this directory.
