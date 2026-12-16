# Verified refresh near half a record

Aligned seeds reached **1.247–1.730×** pooled throughput on the period-255 and period-256 fixtures. The lowest pooled uncapped control ratio was **0.960×**, within the 5% loss budget. Combined staging is **24,720 B**.

## Aligned seed proof

A shifted seed of period *s* starting at row *s* + 4 needs at least 2*s* + 4 rows. For periods 255 and 256, that is 514 or 516 rows, beyond a full 512-row record. The second complete period starts at row *s* and fits at 510 or 512 rows. The reader checks that span arithmetically, then proves the whole body at phase zero against those checked rows.

An aligned seed can carry a changed leading row. A later rotated record can differ both where that stored row repeats and where the later record has its own changes. The aligned slot permits up to four differing rows and verifies every difference arithmetically. Rows that match exactly inherit the already checked relation from the stored row in the same validated table and field. At period 255, the final two rows can produce an extra repetition of a changed seed row. The bound keeps those cases on the normal exact fallback when four checks are insufficient. Records that miss both retained proofs still use ordinary exact replay. Rotated seeds and the other retained slot keep their two-row budget. [Rotated refresh proof](wide-certificate-retained-period-refresh.md)

The seed must fit entirely before its first row is read. Failed proofs leave both slots and their predictors intact. A successful proof replaces the least recently matched slot and records that the new seed is aligned. One proposal per refill keeps discovery bounded, and the complete seed is copied from the input span into its existing slot. The entry and #162 baseline retain byte-identical executable sections before linking. GCC reports a 30,672-byte entry frame and a 368-byte continuation frame. Input plus retained bytes fit in the same **24,720-byte** staging array.

## Matched measurements

The 16-record fixtures begin with two copies of 97, 97, 97, 128, or reverse the period values. The remaining records alternate the first period with 255 or 256. Each record of period *s* changes rows 0 and *s*, or rows 0 and *s* + 3. The comparisons use 61-, 62-, and 63-bit fields and seeds 133–135.

Three serial CPU-2 runs interleaved both readers on the same warm file using `compile_checks` and `measure`. Each timing observation used 15 rotating groups of eight decisions and includes opening the file, hashing, table membership, framing, reads, and replay. The host used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. The table gives the range of pooled field medians in microseconds per sixteen records.

| Third period | First period and changed rows | #162, µs | Aligned refresh, µs | Throughput ratio |
| ---: | --- | ---: | ---: | ---: |
| 255 | 97, rows 0 and period | 34.753–36.497 | 21.169–21.271 | 1.638–1.730× |
| 255 | 97, rows 0 and period + 3 | 34.716–36.847 | 25.456–27.810 | 1.247–1.442× |
| 255 | 128, rows 0 and period | 35.190–36.824 | 21.431–21.610 | 1.614–1.703× |
| 255 | 128, rows 0 and period + 3 | 36.463–36.687 | 25.660–25.828 | 1.373–1.429× |
| 256 | 97, rows 0 and period | 33.976–34.353 | 20.994–21.156 | 1.626–1.631× |
| 256 | 97, rows 0 and period + 3 | 34.269–34.702 | 21.034–21.249 | 1.616–1.637× |
| 256 | 128, rows 0 and period | 34.370–36.311 | 21.147–21.239 | 1.617–1.711× |
| 256 | 128, rows 0 and period + 3 | 34.371–36.217 | 21.253–21.367 | 1.606–1.699× |

The uncapped matrix covered 207 workload-and-field cells, including 24 new targets. The lowest independent switching median was 1.229×. The period-173 refresh suite had a pooled minimum of 0.990×. Three individual uncapped control medians fell below 0.95×, with a minimum of 0.924×. The capped interleaved suites had pooled minima of 1.004× at 12,378 B and 0.996× at 18,558 B.

## Exact checks

The affine-oracle and UBSan matrices cover both periods and change patterns, the 2*s* row boundary, invalid sums in the seed and after replacement, and short or truncated bodies. A probe checks that the full aligned seed can replace one slot, one fewer row leaves the slots intact, and a failed proposal consumes the refill's discovery attempt without changing either slot. It also observes successful exact four-row proofs in each field width. All 53 repository unit tests passed. Complete and truncated input through a short-reading nonseekable pipe agree with affine replay.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
