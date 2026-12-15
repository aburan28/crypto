# Verifying an agreeing later period

The agreeing-period selector achieved **2.64–2.79×** the fixed second-period reader's throughput when both leading periods changed in every record. The lowest pooled control was **0.974×**. Input staging remained **24,720 B**.

## Selection and verification

The seed verifier normally chooses the second complete period after the displaced probe learns a stride. If four whole periods fit, the new policy compares the second with the third. If they differ and the third matches the fourth, it chooses the third period. This uses at most two comparisons of complete periods. Shorter records and records with no such agreement keep the second-period policy.

Agreement only chooses a position. The reader checks every row of that period arithmetically, then proves each remaining row by byte equality or by checking one of at most two differing rows. A third mismatch or a failed arithmetic check sends the record through ordinary exact replay. Only after the whole record passes does the reader retain the selected offset. The offset stays relative to the verified record in the same refill interval, and whole-record matching still starts at row zero. [Seed verification](wide-certificate-verified-window-seed.md)

## Matched measurements

The fixtures have 16 records of 512 rows in 61-, 62- or 63-bit fields. Every record changes row 0 and either row (s) or row (s+3), zero-indexed, for a true period (s) of 97 or 128. The readers use the same warm unbuffered file, including table hashing, membership, framing and replay. The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Throughput ratios use matched timings before taking medians.

Ranges cover the pooled medians of the three field sizes. Times are microseconds per fixture.

| Workload | Fixed second period, µs | Agreeing later period, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, changes at 0 and (s) | 57.132–57.311 | 20.502–20.542 | 2.761–2.790× |
| Period 97, changes at 0 and (s+3) | 57.376–57.428 | 20.503–20.675 | 2.776–2.781× |
| Period 128, changes at 0 and (s) | 58.090–58.300 | 21.668–21.734 | 2.661–2.703× |
| Period 128, changes at 0 and (s+3) | 58.370–58.616 | 21.742–22.152 | 2.639–2.696× |
| Prior all-prefix and seed-only changes | 17.654–22.727 | 17.638–22.861 | 0.992–1.005× |
| Other sparse changes | 17.419–22.227 | 17.309–22.167 | 0.995–1.017× |
| Identical and unchanged rotations | 16.720–17.331 | 16.610–17.253 | 1.002–1.010× |
| Unrelated periodic records | 25.626–30.114 | 25.388–30.168 | 1.000–1.036× |
| Three split changes | 24.575–27.039 | 24.359–26.645 | 1.003–1.011× |
| Dense changes | 46.567–48.892 | 47.374–48.701 | 0.974–1.011× |
| Unique rows | 54.299–54.716 | 54.328–54.849 | 0.995–1.001× |

The lowest independent median for a changed-leading-period fixture was 2.581×. Four individual control medians fell below 0.95×, with a low of 0.902×. All controls cleared the target in the pooled comparison.

GCC reports **30,464 B** for the entry frame, **432 B** for the seed helper and **336 B** for sparse span replay. With the existing arithmetic and return-address allowances, the conservative native stack bound is **31,288 B**, including **6,568 B** outside the input window. The encoded table remains **8,208 B**, and the Python wrapper traces 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples and the new agreement cases. These include an invalid row repeated in both agreeing periods, a valid but misleading agreement whose replay exceeds the budget, an invalid row outside the candidate, a partial fourth period, and a refill before the next record. Packed replay regressions and all 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
