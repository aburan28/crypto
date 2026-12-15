# Verified retention for uncapped read-ahead

Activation delivered **1.358–1.410×** pooled throughput on the four uncapped interleaved fixtures. The lowest pooled uncapped control ratio was **0.982×**, and the combined staging allocation is **24,720 B**.

## Activation and exactness

An uncapped stream starts with the full **24,720-byte** input window. It considers retention when a second, distinct period passes the in-window seed proof and the older period lies inside the previously verified record. Both period spans belong to the current refill. Each span must end at or below byte **18,576**, the start of the future reserve.

Before committing to the transition, the reader scans the framing of the unread staged suffix. The suffix must contain complete records ending exactly at the end of a full window, with at least one certificate remaining after it. The scan does not consume bytes. The reader then checks the staged records by exact replay against the two verified blocks or by ordinary exact verification. A failed eligibility check leaves replay on the ordinary full-window path.

Only after the full window is consumed does the reader copy the two proved blocks. Each destination is a distinct **3,072-byte** slot beyond the input span, so neither destination can touch either source. The next read resets its cursor and uses the reduced **18,576-byte** input span. Compaction and future reads stay inside that span. The copied bytes therefore retain their proof under the stream's validated table and field. The retained matcher still checks each incoming record's framing and compares entire row spans, using exact arithmetic for any differing rows. Ordinary exact replay handles a record that matches neither retained block. [Retained blocks for split reads](wide-certificate-retained-periods.md)

The uncapped continuation compiles separately from the ordinary record loop. The capped entry calls the #159 reader. Its compiled native `.text` is byte-identical to the #159 capped reader with the stated compiler and flags. GCC reports an uncapped entry frame of **30,672 B** and a continuation frame of **352 B**. The continuation shares the caller's staging array. Its longest recorded verification helper chain has a conservative sum of 752 B in recorded helper frames before library allowances.

## Matched measurements

The four target fixtures contain sixteen 512-row records, alternating periods 97 and 128 in both starting orders. The modified rows are 0 and *s*, or 0 and *s* + 3, for each record of period *s*. Tests use 61-, 62-, and 63-bit fields and seeds 133–135. Both capped controls use the same fixtures with read caps of 12,378 and 18,558 bytes.

Three isolated CPU-2 runs timed both readers on the same warm file using `compile_checks` and `measure`. Each observation used 15 rotating groups of eight decisions. The pooled field medians are based on matched throughput ratios. Timing includes opening the file, hashing, table membership, framing, reads, and replay. The host used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Times below are microseconds per sixteen records.

| Starting period and changed rows | #159, µs | Full-window retention, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| 97, rows 0 and period | 26.012–26.369 | 18.632–18.766 | 1.391–1.410× |
| 97, rows 0 and period + 3 | 26.090–26.229 | 18.719–18.802 | 1.389–1.396× |
| 128, rows 0 and period | 25.774–25.907 | 18.728–18.853 | 1.368–1.376× |
| 128, rows 0 and period + 3 | 25.774–25.985 | 18.836–18.895 | 1.358–1.374× |

The uncapped matrix covered 159 workload-and-field cells, including twelve switching targets. The lowest control was 0.982× on 61-bit dense period-97 records. The two capped suites had pooled minima of 1.004× at 12,378 B and 1.001× at 18,558 B. One independent uncapped control median was 0.947× on a 62-bit sparse period-128 workload. One independent switching median was 1.165× for the 62-bit period-128-first fixture with changes at rows 0 and the period. Both pooled cells cleared their respective targets.

## Exact checks

The affine oracle and UBSan agreed on the full uncapped and capped matrices, 38,520 exhaustive triples, and all framing and mutation cases. The added cases include the first record after an empty-window refill, a partial header at compaction, a fourth-record seed inside the future reserve, and invalid sums, identifiers, truncation and trailing bytes. An instrumented test build observed one activation on every target fixture and zero on both kinds of ineligible windows at all three field widths. A nonseekable pipe delivering short reads also agreed with affine for complete and truncated input. All 53 repository unit tests passed.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
