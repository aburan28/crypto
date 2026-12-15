# Refreshing a verified period after retention

The rotated seed raised pooled throughput to **1.651–1.747×** the #161 reader on the third-period fixtures. The lowest pooled uncapped control ratio was **0.966×**. Combined staging is **24,720 B**.

## Exact replacement

The reader first tries both retained periods at their predicted rotations. If neither proves the record, the first miss in that refill may propose one new period using the displaced prefix. The proposal must differ from both retained periods, fit a slot, and have a complete contiguous seed in the framed body. The reader still has an ordinary exact replay path if discovery or proof fails. [Overlap-safe retention](wide-certificate-late-window-retention.md)

For a proposed period *s*, the new reference begins at row *s* + 4. That contiguous *s*-row span wraps from the second cycle into the third and starts beyond the changed leading rows in the target fixtures. An aligned seed at row *s* can include a modified row and make otherwise exact later repetitions exceed the sparse budget. The shifted seed is checked arithmetically, then the entire record is proved against it from phase *s* − 4. Every row must either equal a proved row or pass the exact arithmetic check.

Only a successful proof copies the candidate into the least recently matched slot and records its verified phase. The other slot survives. A failed candidate preserves both slot byte ranges and both predictions. Compaction affects only the 18,576-byte input span, and the two 3,072-byte slots fit inside the existing **24,720-byte** allocation. A refill identifier limits trial work to one proposal even if the same refill contains multiple misses. The ordinary entry uses the same executable bytes as #161 before linking, with a separate continuation symbol for refresh. GCC reports a 30,672-byte entry frame, a 352-byte continuation frame, and a 208-byte refresh helper frame. The helper uses the input span directly.

## Matched measurements

The sixteen-record fixtures begin with two groups of 97, 97, 97, 128 or the reverse period order. The last eight records alternate the first period with period 173. Each record of period *s* changes rows 0 and *s* or rows 0 and *s* + 3. Measurements use 61-, 62-, and 63-bit fields with seeds 133–135.

Three serial CPU-2 runs interleaved the two readers on the same warm file with `compile_checks` and `measure`. Each timing observation used 15 rotating groups of eight decisions. It includes opening the file, hashing, table membership, framing, reads, and replay. The host used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. The table gives pooled field medians in microseconds per sixteen records.

| First period and changed rows | #161, µs | Verified refresh, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| 97, rows 0 and period | 34.162–35.761 | 20.430–20.443 | 1.677–1.737× |
| 97, rows 0 and period + 3 | 34.119–34.248 | 20.446–20.502 | 1.661–1.686× |
| 128, rows 0 and period | 34.109–35.505 | 20.553–20.665 | 1.651–1.708× |
| 128, rows 0 and period + 3 | 34.314–36.071 | 20.562–20.754 | 1.661–1.747× |

The uncapped matrix covered 183 workload-and-field cells, including twelve third-period targets. The lowest independent switching median was 1.641×. One individual uncapped control median fell below 0.95×, at 0.912× on the 61-bit unrelated period-128 fixture. Its pooled result cleared the budget. The two capped interleaved suites had pooled minima of 1.002× at 12,378 B and 1.001× at 18,558 B.

## Exact checks

The final matrix compares affine and native replay under UBSan. Targeted cases include a false short-period hint, a candidate with an invalid sum in its rotated seed, a valid seed record one row too short for the new span, later invalid data, and truncated input. An instrumented run checks a single successful replacement, exact preservation of both slots under a failed proof, the one-trial refill budget, and short nonseekable reads. All 53 repository unit tests passed.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
