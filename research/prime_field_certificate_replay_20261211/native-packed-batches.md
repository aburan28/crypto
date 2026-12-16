# Native packed replay of addition certificates

The native packed verifier processed a complete batch of 16 certificates with 512 addition rows each in **36.0–38.0 µs** across four fields. That was **67–109×** the throughput of the matched staged CPython verifier and **91–101%** of the native decoded control. The C packed kernel uses no heap allocation. The measured wrapper allocations and compiled verifier stack account for less than 1 KiB of extra memory.

## Checks and timed boundary

Both paths receive the same immutable little-endian point table and concatenated certificates. Each certificate binds to the field and encoded point table through SHA-256, declares its row count, and supplies three indices per row. The Python wrapper hashes the table with its parameters on every call. The native verifier checks point encodings and membership, verifies the identifier and lengths, checks all row indices, and verifies each relation. It also checks that the batch ends exactly after the supplied certificate count. The caller supplies a certified prime of good reduction for the fixed curve.

The C packed kernel loads coordinates from the original byte buffer. The decoded control fills one preallocated stack table of up to 768 points for the same arithmetic. On the ordinary branch the signed determinant has magnitude at most `2(p−1)² < 2^63`, twice the area bound inside the coordinate rectangle. Infinity and repeated abscissas use the same denominator-cleared identities as the Python verifier. [Relation check derivation](relation-verification.md) · [Staged reference experiment](https://github.com/isogeny-labs/isogeny-labs/pull/136)

## Throughput and memory

Times are medians of three fixture-level medians, each computed from 15 rotating passes of eight decisions. Ratios are medians of the three matched per-fixture ratios. The measurements include the Python wrapper, digest, table validation, and full batch decision. Fixture construction and dynamic library compilation run outside timing. The runs used GCC 14.2.0 and CPython 3.12.14 on an Intel Xeon Platinum 8573C.

| Field bits | Staged Python, µs | Native packed, µs | Native decoded, µs | Packed vs staged throughput | Packed vs native decoded throughput |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 2,651.258 | 36.662 | 37.154 | 72.36× | 101.3% |
| 16 | 2,578.731 | 37.474 | 35.679 | 69.07× | 95.2% |
| 24 | 2,554.575 | 38.006 | 34.792 | 67.35× | 91.1% |
| 31 | 3,897.194 | 35.972 | 34.444 | 108.76× | 96.6% |

GCC stack-usage reports give 56 bytes for the packed kernel and 6,136 bytes for the decoded one. The optimized object has no undefined symbols or heap calls. Python allocation tracing reports 681 additional bytes for both wrappers and 26,829–36,521 for the staged Python path. These figures cover verifier-owned stack and Python-traced allocations, with input buffers already allocated. Native internals of Python, ctypes, and the hash implementation fall outside the instrumented memory boundary. The C verifier itself is comfortably within the 8 KiB target.

## Verification

The Python affine oracle agreed on 38,520 exhaustive ordered triples across five small fields, including infinity, inverse pairs, doubling, and repeated abscissas. It also agreed on the benchmark fixtures and rejected truncated batches, wrong counts and table identifiers, trailing bytes, noncanonical points, out-of-bounds indices and false sums. A separately bound malformed table tests that membership validation rejects malformed points independently of identifier matching. The packed mode accepted valid 768- and 769-slot tables, and the fixed-capacity decoded control rejected the 769-slot input. Undefined-behavior sanitizer checks passed.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --sanitize --checks-only
python3 research/prime-field-ecdlp-followups/native-packed-batches.py
cc -O3 -std=c11 -Wall -Wextra -Werror -fstack-usage -c \
  research/prime-field-ecdlp-followups/native-packed-batches.c -o /tmp/certificate-batch.o
cat /tmp/certificate-batch.su
nm -u /tmp/certificate-batch.o
```
