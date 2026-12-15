# Verified period blocks across split refills

Retaining two verified blocks reached **1.661–1.736×** the two-reference reader’s pooled throughput at 12,378-byte read caps and **1.437–1.538×** at 18,558-byte caps. The lowest pooled uncapped control ratio was **0.990×**. The input and retained bytes together fit in 24,720 B.

## Staging and proof

The split reader partitions one **24,720-byte** array into an **18,576-byte** input span and two **3,072-byte** retained slots. Each slot fits 256 encoded rows. The read and compaction routine uses only the input span. The split path handles nonzero read caps that fit that span. Uncapped reads and larger caps call the existing two-reference reader, so they retain the larger input window. [Two-reference replay](wide-certificate-dual-period.md)

The reader copies a complete period from the input span only after an existing seed proof has checked every row in the seed record. The source and destination are disjoint. A slot advertises its new length and prediction after the copy, and future comparisons access only that length. Compaction moves unread input forward and reads append within the input span, so neither operation can overwrite a retained slot. Both slots are local to the stream call and use the same validated point table and field.

For every incoming record, framing still checks the identifier, row count and available body. A pair of equal rows proposes a phase for a retained period, starting with the other slot to favor alternating periods. Only byte equality with verified rows or exact arithmetic for differing rows can prove the whole body. The search tries both slots and uses ordinary exact replay if neither path proves the record. A retained prediction changes only after proof, and partial records use their actual row count.

GCC reports **30,496 B** for the split entry frame. The longest native helper chain contributes at most 960 B of measured frame sizes, before return-address and library allowances. The pointer-free retained metadata is 28 B. The dual reader’s compiled `.text` matches the #158 reader byte for byte with the benchmark compiler and flags.

## Matched measurements

The interleaved fixtures contain sixteen 512-row records, with periods 97 and 128 alternating in both starting orders. Every record of period *s* changes rows 0 and *s*, or rows 0 and *s* + 3. The split caps are 12,378 and 18,558 bytes, two or three maximum-size records plus half of a 36-byte header. This places a refill within a header while keeping the two readers on the same descriptor cap.

Each figure pools three runs, seeds 133–135, and 15 rotating groups of eight decisions. The split comparison interleaves both readers and all three caps on CPU 3. The uncapped matrix interleaves the two readers on CPU 3 and includes a separate check in the full harness on CPU 2. Both comparisons use the existing `measure` routine and the readers from `compile_checks`. Timing includes opening a warm file, hashing, table membership, framing, reads, and replay. The platform used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

Ranges cover the pooled field medians. Times are microseconds per sixteen records.

| Read cap, B | Starting period and changed rows | Two-reference reader, µs | Retained blocks, µs | Throughput ratio |
| ---: | --- | ---: | ---: | ---: |
| 12,378 | 97, rows 0 and period | 51.572–52.275 | 30.487–30.739 | 1.700–1.714× |
| 12,378 | 97, rows 0 and period + 3 | 52.173–52.964 | 29.839–30.264 | 1.682–1.731× |
| 12,378 | 128, rows 0 and period | 51.761–53.376 | 30.426–31.512 | 1.688–1.694× |
| 12,378 | 128, rows 0 and period + 3 | 51.213–52.674 | 30.299–30.942 | 1.661–1.736× |
| 18,558 | 97, rows 0 and period | 43.647–43.985 | 29.063–29.790 | 1.462–1.523× |
| 18,558 | 97, rows 0 and period + 3 | 44.531–44.588 | 28.895–30.400 | 1.481–1.538× |
| 18,558 | 128, rows 0 and period | 43.884–44.735 | 29.311–30.605 | 1.437–1.512× |
| 18,558 | 128, rows 0 and period + 3 | 43.967–44.872 | 29.280–29.957 | 1.490–1.505× |

The lowest independent-run switching ratio was 1.365×. All 159 pooled uncapped control cells reached 0.990× or better. Four independent uncapped control medians fell below 0.95×, with a minimum of 0.917×. The full-harness CPU-2 check reached at least 0.984× on the same controls.

One exploratory pass also timed 147 non-interleaved control cells at each split cap. Six field medians fell below 0.95× at 12,378 B, with a minimum of 0.900× on unchanged period-128 records. One field median fell below 0.95× at 18,558 B, at 0.929× on period-97 records with three split changes. The control budget for this experiment applies to uncapped reads.


## Exact checks

The final affine and UBSan matrices cover both caps, 61–63-bit fields, 38,520 exhaustive triples, and existing malformed-input cases. Additional checks replace a retained period with a third period and then revisit the original order. They exercise false hints, short valid records, an invalid sum, an invalid identifier, truncation, trailing bytes, and a cap on each side of the 18,576-byte input limit. All 53 repository unit tests passed.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
taskset -c 3 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378
taskset -c 3 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378 --sanitize --checks-only
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558 --sanitize --checks-only
```
