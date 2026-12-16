# Exact sparse replay after an alignment prefix change

One change in the first or fourth row of the alignment prefix replayed **2.50–2.67× faster** than the four-row search. The worst pooled control throughput was **0.959×** the existing verifier. Input staging stayed at **24,720 B**.

## Alignment and verification

The reader preserves the exact and four-row alignment paths. If the four-row search yields no candidate, it tries the first two rows and the last two rows of the alignment prefix as separate pairs. One changed row can intersect only one of these pairs. The shift prediction is tested first. On a miss, a bounded scan tests possible starting positions in the verified period and subtracts two positions modulo the period for a match to the second pair. A pair that crosses the end of the period uses a full byte comparison on each side of the wrap.

The first index of a row is a search filter. The verifier requires both full triples of a pair to match before it proposes a shift. The scan visits at most one period of at most 256 rows and stops after 32 unsuccessful positions with a matching index. Two different positions can propose the same pair, so a pair match by itself authorizes no reuse.

The existing sparse verifier compares every candidate byte with the unchanged verified period under the same table and field. It locates and checks a single changed row using the usual row verifier. If the shift is wrong, more than one row differs, or the changed row fails verification, normal exact replay decides the record. Refills invalidate previous windows, and this path keeps the same read-ahead buffer. [Sparse replay proof](wide-certificate-sparse-rotations.md)

## Matched measurements

Each fixture contains 16 records of 512 rows with exact rotations of period 97 or 128 in 61–63-bit fields. Each four-record group begins with an unchanged reference. The other three records each replace the designated first or fourth row with a different valid addition triple. Both timed readers open the same warm unbuffered file. Timing includes table hashing, membership, framing and all row decisions. The harness pools three runs on one pinned core, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

The ranges below cover the three field-level pooled medians. Times are microseconds per 16-record fixture. Throughput ratios are computed from matched times before taking medians.

| Workload | Four-row search, µs | Pair recovery, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, first row changed | 51.417–51.756 | 19.337–19.517 | 2.658–2.665× |
| Period 97, fourth row changed | 51.514–51.974 | 19.477–19.608 | 2.609–2.641× |
| Period 128, first row changed | 52.313–52.424 | 20.438–20.620 | 2.547–2.563× |
| Period 128, fourth row changed | 52.481–52.658 | 20.642–20.956 | 2.499–2.521× |
| Other sparse positions | 17.347–19.614 | 17.344–19.547 | 0.993–1.010× |
| Identical and unchanged rotations | 16.804–17.463 | 16.686–17.486 | 0.994–1.009× |
| Unrelated periodic records | 25.987–28.942 | 25.938–29.568 | 0.981–1.004× |
| Dense changes | 50.741–52.702 | 51.950–52.789 | 0.959–1.014× |
| Unique rows | 60.070–60.992 | 60.288–60.732 | 0.997–1.009× |

The lowest independent median for a changed-prefix workload was 2.393×. Three individual-run control medians fell below 0.95×. They were 0.891× and 0.908× on other sparse changes and 0.931× on unrelated records. Each of those controls cleared the target in the pooled result.

GCC reports **30,416 B** for the entry frame in both readers and **288 B** for the sparse helper. Including the separate 400 B segmented replay path and the previous arithmetic and return-address allowances gives a conservative **30,872 B** native stack bound. Of that, **6,152 B** is outside the input window. The encoded table still occupies **8,208 B**, and the Python file wrapper traces 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples, malformed frames and the new wrap, alias, pair collision, and one- and two-change cases. Both prefix positions were tested with valid and invalid replacement rows, partial records, and short reads. The recycled-offset checks, packed replay regressions, and 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
