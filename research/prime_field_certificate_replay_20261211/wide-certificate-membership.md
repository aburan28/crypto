# Reciprocal point membership in wide certificate replay

Replacing two membership remainders with one exact divisibility check improved low-reuse batch medians by **1.28–1.36×** across two runs. Shared batches had **1.02–1.09×** median throughput. Every field met the low-reuse target of 1.15× and the limit of 5% median slowdown on shared tables. The comparison keeps reciprocal ordinary-row verification fixed. [Reciprocal row verifier](wide-certificate-reciprocal.md)

## Residual and correctness

For canonical finite coordinates let `m = p−1`, `t = x² mod p`, and `n = y² − ((t+2)x+3)`. Membership is equivalent to `p` dividing `n`. Both operands of the subtraction are nonnegative. Their respective upper bounds are `m²` and `(m+2)m+3 = p²+2`. Since `p < 2^63`, both operands and their difference fit in signed 128 bits. The verifier computes the products in unsigned 128 bits, converts the bounded operands to signed words, and applies the same signed reciprocal predicate used for the determinant. Coordinate checks and infinity handling precede that calculation.

The dual verifier agreed with the independent affine oracle on 38,520 exhaustive triples and the wide-field boundary and malformed controls. A separate membership probe agreed with Python modular equality on 12,823 points or encodings, including the infinity pair, invalid sentinel combinations, near-limit valid points, and invalid points with both signs of large residuals. The signed reciprocal probe also passed 131,172 differential cases. UBSan passed on the full membership path.

## Matched workloads

Each batch contains 16 certificates of 512 rows. Shared fixtures have 513 slots. Low-reuse fixtures hold three independently indexed slots per row for 24,576 slots, with two independently sampled operands and their exact sum. Timing includes the table digest, every membership check, row decoding, and the full result. Input generation and compilation run outside the timed interval. Both binaries use the same source, compiler flags apart from the membership selector, and reciprocal row verifier.

| Workload | Field bits | First run speedup | Repeat speedup | Repeat baseline, µs | Repeat membership, µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shared | 61 | 1.040× | 1.042× | 56.730 | 54.412 |
| Shared | 62 | 1.094× | 1.054× | 56.742 | 54.542 |
| Shared | 63 | 1.043× | 1.021× | 56.189 | 54.489 |
| Low reuse | 61 | 1.363× | 1.342× | 498.070 | 370.374 |
| Low reuse | 62 | 1.328× | 1.354× | 497.472 | 369.460 |
| Low reuse | 63 | 1.283× | 1.352× | 499.821 | 369.751 |

Times represent medians across seeds 133–135. Each speedup is the median of paired per-seed ratios. Each seed uses 15 alternating passes with eight decisions per pass. The runs used GCC 14.2.0 and CPython 3.12.14 on an Intel Xeon Platinum 8573C. One first-run 63-bit sample measured 1.109× on low reuse. Its corresponding repeat measured at least 1.323×, the minimum across all three 63-bit repeat seeds.

The packed kernels report 288 bytes of local stack. The compiler helpers add at most 32 bytes plus an 8-byte return address on the measured toolchain, for a **328 B** steady-state verifier stack bound. The Python wrapper adds 681 traced bytes. The native verifier has no heap calls. Input storage, dynamic linking setup, and native internals of the Python wrapper fall outside that memory boundary.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --sanitize --checks-only
cc -O3 -std=c11 -Wall -Wextra -Werror -DWIDE_FIELDS -DWIDE_RECIPROCAL -DWIDE_MEMBERSHIP \
  -fstack-usage -c research/prime-field-ecdlp-followups/native-packed-batches.c -o /tmp/wide-membership.o
cat /tmp/wide-membership.su
```
