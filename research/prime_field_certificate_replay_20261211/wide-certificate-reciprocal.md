# Reciprocal divisibility in wide certificate replay

The reciprocal kernel verified matched batches of 8,192 supplied addition rows **1.80–1.84× faster** across the three wide fields. The exceptional-only workload had paired ratios of **0.98–1.01×**. The ordinary rows use reciprocal divisibility. Identity, inverse and tangent cases continue to use the denominator-cleared checks. [Wide remainder control and determinant bounds](wide-prime-certificate-verification.md)

## Exact predicate

Let `M = 2^128`, `H = 2^127−1` and `L = floor(H/p)`. For the odd modulus `p`, compute `u = p⁻¹ mod M` with seven unsigned Newton iterations starting at 1. Each iteration `u ← u(2−pu)` squares the error and doubles the number of correct low bits. Unsigned 128-bit overflow implements arithmetic modulo `M`.

The determinant bound gives `|n| ≤ H`. If `p` divides `n`, its quotient is in `[−L,L]`, and the unsigned residue `z = n*u mod M` encodes that quotient. Conversely, if `z` encodes a signed `q` in that interval, then `pq ≡ n mod M` and both integers lie in `[−H,H]`. Since their difference has magnitude less than `M`, they are equal. The code tests interval membership by adding `L` to `z` with unsigned wrap and checking whether the result is at most `2L`. The original determinant operation remains signed and the inverse and interval arithmetic use unsigned words.

The standalone predicate agreed with Python integer remainder on **131,172 signed values** across a small control prime and the three wide fixture primes. Cases include signed endpoints, exact multiples, neighbors of the largest representable multiples, and random values. The test helper rejects magnitudes outside the signed domain before conversion. Both native batch kernels agreed with the affine oracle on 38,520 exhaustive small-field triples, the wide near-boundary controls, malformed batches, and the generated fixtures. UBSan passed on wide reciprocal and narrow remainder builds.

## Measurement

The timed path includes shared table hashing, membership checks, framing, and all 16 certificates of 512 rows. The table gives median batch times over seeds 133–135 and median paired speedup ratios. Each seed uses 15 rotating timing passes per implementation, eight batch decisions per pass. The runs used GCC 14.2.0 and CPython 3.12.14 on an Intel Xeon Platinum 8573C.

| Field bits | Remainder, µs | Reciprocal, µs | Ordinary workload speedup | Exceptional-only speedup |
| ---: | ---: | ---: | ---: | ---: |
| 61 | 102.470 | 56.289 | 1.820× | 1.015× |
| 62 | 104.958 | 57.139 | 1.839× | 0.987× |
| 63 | 102.945 | 57.221 | 1.799× | 0.977× |

The exceptional-only fixtures mix identity and doubling. The reciprocal setup still runs once per batch in those fixtures. GCC reports 288 bytes of stack for the packed reciprocal entry point. The signed remainder, unsigned remainder, and unsigned division helpers make no calls and push at most 32 additional bytes on this build. Including a return address gives a conservative **328 B** verifier stack bound. There are no native verifier heap calls. The wrapper adds 681 bytes of traced Python allocations. As in the wide baseline, memory measurements exclude dynamic linking startup and native internals of the Python wrapper.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --exceptional
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --sanitize --checks-only
```
