# Packed verification in synthetic 61–63-bit prime fields

The wide-coordinate build verified 8,192 supplied addition rows per batch in **104–107 µs**. It achieved **101.9–103.4%** of native decoded throughput on the three fields and used less than 0.3 KiB of verifier stack on the measured toolchain. Both width builds passed the affine and undefined-behavior sanitizer checks.

The default build still uses two 32-bit little-endian coordinates. The wide build uses two 64-bit coordinates, with the corresponding all-ones pair representing infinity. The row indices and counts remain 32-bit. In the wide build the SHA-256 preimage begins with a 64-bit field modulus and two 32-bit curve coefficients, followed by the encoded table. Both layouts require a caller-certified prime and the fixed smooth curve. [Shared native verifier](native-packed-batches.md)

## Arithmetic bounds

Write `m = p−1`, with `p < 2^63`. Table validation rejects noncanonical finite coordinates before arithmetic. Each accepted coordinate is at most `m`. Squaring coordinates uses unsigned 128-bit multiplication and then reduces modulo `p`. After reducing the square in the cubic, `((x² mod p)+2)x+3 ≤ (m+2)m+3 < 2^127`. The exact membership comparison reduces both sides modulo `p`.

The ordinary determinant is twice the signed area of the triangle formed by `P`, `Q`, and the reflected result `−R`, using the signed ordinate of the reflected result. Their rectangle has width `m` and height `2m`. Twice the area of any triangle within that rectangle is at most the rectangle's area, so the magnitude of the sum is at most `2m² < 2^127`. The first determinant product has magnitude at most `m²` and the second at most `2m²`. Each product and the final sum fit in signed 128 bits. Divisibility is a signed remainder test.

In the exceptional branch the unreduced tangent numerator satisfies `3x²+2 ≤ 3m²+2 < 2^128`. The 63-bit fixture exercises a numerator above `2^127−1`, so the implementation uses unsigned 128-bit arithmetic before reduction. Secant differences lie between `−m` and `m` and normalize into canonical residues. The tangent denominator is at most `2m` before reduction. The sum of three abscissas is at most `3m`. After normalization, every later product multiplies two values at most `m`, including the product with the reduced squared denominator.

## Verification and measurement

The tests certify the three published fixture primes with deterministic Miller–Rabin for integers below `2^64`. Wide field controls cover valid doubling near `p−1`, inverse pairs, ordinary sums, both signs of an incorrect large determinant, and coordinates at or above the allowed boundary. At 63 bits the specific incorrect determinant has 127 bits of magnitude and the tangent numerator has 128 bits. Both layouts also check 38,520 exhaustive small-field triples, malformed framing, membership, and wrong sums against the affine oracle.

Each timing uses 513 point slots and 16 certificates of 512 rows per batch, including hashing, table validation and the decision on every row. The table reports medians across seeds 133–135. Each seed uses 15 rotating passes with eight batch decisions per method per pass, on an Intel Xeon Platinum 8573C with CPython 3.12.14 and GCC 14.2.0.

| Field | Modulus | Staged Python, µs | Native packed, µs | Native decoded, µs | Packed vs decoded throughput |
| --- | ---: | ---: | ---: | ---: | ---: |
| 61 bits | 2305843009213693951 | 4,365.975 | 104.013 | 105.335 | 102.8% |
| 62 bits | 4611686018427387847 | 4,541.491 | 105.025 | 106.672 | 101.9% |
| 63 bits | 9223372036854775783 | 4,412.876 | 107.244 | 108.862 | 103.4% |

The ratios are medians of paired per-seed ratios. Packed throughput was 41.4–43.4× staged CPython. The optimized C object has only the signed and unsigned 128-bit remainder helpers as undefined symbols. GCC reports 240 bytes of stack for the packed entry point and 12,560 for the stack-table control. On the measured x86-64 build, disassembly shows that the helpers make no calls and push at most 32 bytes. Adding 32 bytes and an 8-byte return address gives a conservative 280-byte packed stack bound for the verifier and these steady-state helpers. The Python wrapper adds 681 traced bytes with preexisting input buffers. These figures exclude dynamic linker setup and native internals of the Python wrapper. The verifier-owned scratch is within the 8 KiB target.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --sanitize --checks-only
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --sanitize --checks-only
cc -O3 -DWIDE_FIELDS -std=c11 -Wall -Wextra -Werror -fstack-usage -c \
  research/prime-field-ecdlp-followups/native-packed-batches.c -o /tmp/wide-cert-batch.o
cat /tmp/wide-cert-batch.su
nm -u /tmp/wide-cert-batch.o
```
