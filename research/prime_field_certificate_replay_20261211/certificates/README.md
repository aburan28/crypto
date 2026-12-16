# Exact replay of encoded addition certificates

The reciprocal divisibility check improved shared-table replay by **1.29–1.33×** over the matched remainder implementation. All four fields fell short of the 1.5× target. On batches with separate slots for every point occurrence, the measured gain was **1.81–1.84×**. These results measure verification of supplied witnesses.

## Format and exactness

Each little-endian certificate begins with two 32-bit counts, the number of point slots and the number of addition rows. A point slot contains two 32-bit words. The pair of all-ones words represents infinity. Each row contains three 32-bit indices for the operands and the claimed sum. A caller supplies a prime `3 < p < 2^31` for which the fixed curve `y² = x³ + 2x + 3` is smooth. Both C implementations check certificate length, point encoding, curve membership, row indices, and every addition identity on each call.

Both implementations use the guarded determinant described in the preceding study. The signed determinant measures twice the area of a triangle whose vertices lie in a rectangle of width `p−1` and height `2(p−1)`. Its magnitude is at most `2(p−1)² < 2^63`. Both products and the sum therefore fit in signed 64-bit arithmetic. Infinity and repeated abscissas use the denominator-cleared checks. [Guarded determinant](../relation-verification.md)

For an odd `p`, six iterations of `u ← u(2−pu)` starting from 1 compute `u = p⁻¹ mod 2^64`. Each iteration squares the error `1−pu` and doubles the number of correct low bits. For any signed term `n` with `|n| ≤ INT64_MAX`, set `L = floor(INT64_MAX / p)`. The term is divisible by `p` exactly when the word `n*u mod 2^64` represents an integer in `[−L,L]`. Adding `L` with unsigned wrap and testing the result against `2L` checks that interval. Conversely, the interval implies a product `p*t` congruent to `n` modulo `2^64`. Both lie in the signed range, so they are equal. The remainder control differs only at this divisibility comparison and its setup.

## Measurements

Each fixture contains 8,192 rows. The table reports the median speed ratio across seeds 133–135. Each seed uses 15 rotated passes with 20 decisions per pass. The timed boundary starts with in-memory encoded bytes and includes header decoding, reciprocal setup where applicable, curve membership and every relation decision. The process generates fixture bytes before timing. The runs used GCC 14.2.0 on an Intel Xeon Platinum 8573C.

| Field bits | Shared table | Separate slots | Exceptional rows |
| ---: | ---: | ---: | ---: |
| 10 | 1.294× | 1.810× | 1.025× |
| 16 | 1.332× | 1.838× | 1.260× |
| 24 | 1.269× | 1.817× | 1.274× |
| 31 | 1.302× | 1.844× | 1.286× |

The shared-table ratios span 1.253–1.409× across individual seeds. This workload validates 502–507 point slots for 8,192 rows. The separate-slot workload checks 24,576 slots, so it puts more weight on membership divisibility. The exceptional workload exercises identity, inverse, and doubling. At 10 bits its ratios span 0.933–1.039×. These are comparisons with the matched variable-modulus C control on this CPU.

Both kernels read the caller's buffer directly and allocate zero heap bytes. GCC `-fstack-usage` reports 56 static stack bytes per entry point. Shared inputs occupy 102,328–102,368 bytes and separate-slot inputs occupy 294,920 bytes. Those counts describe the kernels and their input. The Python fixture generator and timing harness have separate process memory.

The independent Python affine oracle agreed on 85,176 exhaustive small-field triples, 196 truncations, 1,568 bit flips, malformed coordinates and indices, and all generated workload fixtures and corrupted final rows. The undefined-behavior sanitizer run passed.

```sh
cd research/prime-field-ecdlp-followups/certificates
python3 replay.py --sanitize --checks-only
for seed in 133 134 135; do python3 replay.py --seed "$seed"; done
cc -O3 -std=c11 -Wall -Wextra -Werror -fstack-usage -c verify.c -o /tmp/certificate-verify.o
cat /tmp/certificate-verify.su
```
