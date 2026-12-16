# Exact reuse across sparse changes in rotated certificates

The sparse rotation verifier was **1.26–1.38× faster** than whole-record fallback for one changed row in the first period and **1.23–1.34× faster** for one changed row in the final block. Input staging stayed at **24,720 B**. The lowest pooled throughput ratio across unchanged, unrelated, dense and unique controls was **0.988×**. [Whole-record fallback](wide-certificate-rotated-reuse.md)

## Verification

The existing header, identity, table membership and refill checks run before reuse. Whole-record and exact-rotation checks still run first. If the exact rotation proves the first period and any complete blocks before a mismatch, the newly proved first period can serve as the reference for the rest of that record. If the first period differs, a bounded four-row prefix comparison proposes a rotation of the previous verified reference. In that case all candidate rows are compared directly with the unchanged reference bytes, including after each wrap.

Every equal span now has a chain of byte comparisons to verified triples under the same table and field. In the first differing span, a binary search compares prefixes to find the earliest differing row. A suffix comparison proves that all remaining rows in that span match. The verifier requires all other spans to match, then checks the changed row using the existing exact replay routine. A second difference or a failed row check sends the record through whole-record replay. No new reference bytes are installed on the sparse path, and a refill invalidates all saved byte positions.

A first-period change inside the alignment prefix can prevent discovery. The reader uses exact fallback when it cannot establish a candidate. The tests cover this case separately from the measured first-period change at the end of the period.

## Matched measurements

Each fixture has 16 records of 512 encoded rows. Every fourth record starting with the first stays unchanged as a verified reference. Between references, the first-period case changes the final row of the first period and the later-block case changes row 511, both zero-indexed. The dense control changes every other row in the same records. Each replacement is a valid synthetic addition triple.

The harness opens the same warm unbuffered file for both timed readers and includes hashing, membership, framing and all row decisions. The resident control starts with the encoded certificates already in memory. Results use three pinned runs and seeds 133–135, with 15 rotating groups of eight decisions in each measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Times are pooled median microseconds per fixture across the three field sizes. Ratios are computed from matched times before taking medians.

| Workload | Whole-record fallback, µs | Sparse verifier, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, changed first period | 23.605–23.733 | 18.592–18.663 | 1.259–1.281× |
| Period 128, changed first period | 25.977–27.321 | 19.410–19.604 | 1.338–1.384× |
| Period 97, changed final block | 21.184–21.799 | 17.335–17.493 | 1.227–1.230× |
| Period 128, changed final block | 23.867–24.284 | 18.032–18.163 | 1.315–1.344× |
| Unchanged rotations, including wider shifts | 16.873–17.412 | 16.887–17.665 | 0.993–1.015× |
| Identical records | 16.896–17.496 | 16.813–17.602 | 0.995–1.011× |
| Unrelated periodic records | 25.393–28.344 | 25.689–28.669 | 0.988–0.992× |
| Dense changes | 51.289–52.195 | 51.269–52.595 | 0.991–1.001× |
| Unique rows | 59.972–61.020 | 60.094–60.862 | 0.993–1.000× |

Every independent-run median on the four sparse workloads reached at least 1.200×. In one run, the 61-bit wider-shift and unrelated period-128 controls dipped to 0.883× and 0.911×. Their pooled medians were 0.993× and 0.991×, respectively. Dense changes still took longer than resident replay.

GCC reports **30,400 B** for the entry frame, **288 B** for the sparse helper and **400 B** for the separate segmented replay path. With the previous arithmetic and return-address allowances, the larger path bounds native stack at **30,856 B**, of which **6,136 B** is verifier scratch outside the input window. The encoded table remains **8,208 B** and the file wrapper traces 789 B in Python.

The affine oracle and UBSan agreed on the 38,520 exhaustive triples, wide table and malformed stream cases, and new single-change and second-mismatch controls. The new tests include valid and invalid rows in the first period, at wrap boundaries, and in a partial final block. Existing cases exercise stale offsets after a refill. Segmented packed regressions and all 53 repository unit tests passed.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
