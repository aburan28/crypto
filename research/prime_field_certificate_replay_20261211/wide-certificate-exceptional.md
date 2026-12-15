# Reciprocal verification of wide exceptional rows

A bounded cache of previously verified tangent rows improved repeated-doubling throughput by **6.75–6.98×**. Ordinary batches kept **98.5–106.3%** of baseline throughput. With a separate pair of point slots for every doubling, the cached path improved by **1.07–1.11×**. The measured gain above the 1.3× goal therefore applies to repeated rows. [Membership and ordinary-row baseline](wide-certificate-membership.md)

## Exact arithmetic and cache scope

Infinity is handled first. For two finite points with the same abscissa, an ordinate sum of zero or `p` identifies inverses, including a point of order two paired with itself. Any remaining same-abscissa pair has equal nonzero ordinates and uses the tangent formula.

Compute the slope numerator and denominator as canonical residues `n,d`, with `d ≠ 0`. A secant difference needs at most one addition of `p`. An ordinate sum needs at most one subtraction of `p`. A sum of three abscissas uses two such pair reductions. The verifier forms these two signed residuals:

```text
n² − ((x₁ + x₂ + x₃) mod p)(d² mod p)
((y₃ + y₁) mod p)d − n((x₁ − x₃) mod p)
```

Each difference is between two products in `[0,(p−1)²]`, so both fit in signed 128 bits. Divisibility of both residuals is equivalent to the finite affine addition formula after division by the nonzero powers of `d`. The unreduced tangent numerator remains unsigned at 63 bits.

The cached mode has 256 direct-mapped entries local to one replay call. Each entry stores the full input index plus one and the result index of a successful doubling. A hit reuses that verified result in the same immutable, already validated table. The verifier still checks the record identity and all indices per row, and confirms the inputs enter the finite tangent branch before using the cache. A different result index follows the arithmetic path, including when two table slots encode the same point. Tags start at zero on each replay and distinguish colliding indices.

## Timing and verification

All modes hash and validate the same table and verify 16 certificates of 512 rows. Ordinary and repeated-doubling batches have 513 slots. The low-reuse doubling batch has 16,384 slots, a separate operand and result for every row. The table reports the median of three paired ratios using seeds 133–135, each with 15 rotating passes of eight decisions. The runs used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

| Workload | Field bits | Baseline, µs | Cached, µs | Reciprocal without cache vs baseline | Cached vs baseline |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary | 61 | 52.465 | 53.245 | 0.988× | 0.985× |
| Ordinary | 62 | 55.530 | 52.925 | 1.029× | 1.063× |
| Ordinary | 63 | 54.455 | 54.135 | 1.017× | 1.006× |
| Repeated doubling | 61 | 275.679 | 40.029 | 1.162× | 6.771× |
| Repeated doubling | 62 | 282.507 | 41.831 | 1.168× | 6.749× |
| Repeated doubling | 63 | 283.816 | 40.460 | 1.209× | 6.980× |
| Low-reuse doubling | 61 | 508.588 | 466.605 | 1.101× | 1.085× |
| Low-reuse doubling | 62 | 511.208 | 467.547 | 1.077× | 1.105× |
| Low-reuse doubling | 63 | 502.775 | 471.810 | 1.100× | 1.066× |

GCC reports 32 bytes for the packed entry point and 2,384 bytes for its replay function. The linked division and remainder helpers add at most 32 bytes of pushes. With two return addresses this gives a conservative **2,464 B** steady-state native verifier stack bound. The compiler object has no heap calls. Python traced 681 wrapper bytes. Input buffers, dynamic linking setup and native internals of the wrapper fall outside that boundary.

UBSan and the affine oracle passed the exact and malformed controls, including cache collisions, cache hits followed by a wrong result index, duplicate slots, and both signs of large ordinary determinants. The earlier near-limit tangent test selected `(p−1,0)`, so its doubling returned infinity before computing the numerator. The corrected fixture selects a nonzero ordinate and executes a numerator above `2^127−1` at 63 bits. The original point now exercises the separate two-torsion case. [Coverage correction](https://github.com/isogeny-labs/isogeny-labs/pull/138)

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --sanitize --checks-only
```
