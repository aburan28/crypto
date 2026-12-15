# Verifying the first record from a later whole period

Verifying one later period first achieved **1.47–1.54×** the full-record verifier's throughput when only the first record in each window had a changed prefix. When all prefixes changed, it achieved **1.38–1.46×**. Input staging remained **24,720 B**.

## Verification

The changed-prefix reader still learns its stride from the ordinary probe or the displaced probe. The new path applies to the first record after a refill only when the stride came from the displaced probe and the record contains two complete periods.

The reader begins with ordinary exact verification of rows ([s, 2s)), where (s) is the learned stride. It then partitions the entire record into spans of length (s), with a possibly shorter final span. The same-record alignment has phase zero. For each span, byte equality to the corresponding part of the proved period covers all equal rows. The existing sparse span checker locates and verifies up to two differing rows. Every accepted row therefore has an exact arithmetic check or matches one that passed under the same table and field.

If period verification fails, a third difference appears, or a differing row fails its check, the reader uses ordinary replay. Only a completely verified record can furnish a reference for later records. Refills still invalidate old reference positions. The span checker is shared with cross-record replay and can succeed with zero differences after comparing all remaining bytes. [Later reference proof](wide-certificate-later-reference.md)

## Matched measurements

Each fixture has 16 records of 512 rows in a 61-, 62- or 63-bit field. Changes land in row 0 or rows 0 and 3 of every record, or only in records 0, 4, 8 and 12 to isolate the first record in each four-record window. Both readers open the same warm unbuffered file, with table hashing, membership, framing and replay included.

The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Throughput ratios use matched timings before taking medians.

Ranges cover the pooled medians of the three field sizes. Times are microseconds per fixture.

| Workload | Full reference replay, µs | Verify later period first, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, one change in every prefix | 28.815–29.083 | 19.848–20.010 | 1.451–1.455× |
| Period 97, two changes in every prefix | 29.854–30.216 | 20.929–21.136 | 1.421–1.435× |
| Period 128, one change in every prefix | 29.480–29.640 | 20.968–21.161 | 1.401–1.412× |
| Period 128, two changes in every prefix | 30.746–31.286 | 22.307–22.462 | 1.384–1.391× |
| Period 97, one change in window seeds | 26.448–26.759 | 17.597–17.690 | 1.503–1.514× |
| Period 97, two changes in window seeds | 26.628–27.030 | 17.738–17.856 | 1.501–1.510× |
| Period 128, one change in window seeds | 26.134–27.883 | 17.625–17.762 | 1.484–1.537× |
| Period 128, two changes in window seeds | 26.047–26.306 | 17.793–17.887 | 1.468–1.478× |

The lowest pooled control ratio was 1.004× across the prior sparse, unchanged, dense, unrelated and unique workloads. One independent control median reached 0.946× on period-97 records with three split changes. The lowest independent-run median for an accelerated workload was 1.368×.

The entry frame remains **30,416 B**. GCC reports **432 B** for the seed helper and **336 B** for sparse span replay. Summing those frames with the earlier arithmetic and return-address allowances gives a conservative **31,240 B** native stack bound, including **6,520 B** outside the input window. The encoded table remains **8,208 B**, and the Python file wrapper traces 789 B.

The affine oracle and UBSan checks include false period hints, invalid rows inside and outside the proved period, a third change in the final one-row span, a seed with fewer than two full periods, and an invalid seed after a refill. Packed replay regressions and all 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
