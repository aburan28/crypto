# Retaining two verified templates of the same long period

The retained reader can hold two distinct 257-row templates or two distinct 263-row templates. The latter pair reserves 6,312 bytes, leaving 18,408 bytes for input inside the 24,720-byte staging array.

## Admission and exact proof

The reader first tries both verified slots. After a miss in both, it can spend the refill's discovery attempt on a new long-period hint. If a slot already holds that period, the reader compares the candidate seed with rotations of the slot's verified bytes. An exact rotation or 32 matching first-index anchors without a resolution preserves both slots and takes ordinary exact replay. The comparison reads the staged seed in place. The older period-equality rule still applies to the smaller-period paths.

A distinct seed has to pass the shared complete seed and record proof before replacing a slot. The placement code keeps the most recently matched template, uses overlap-safe movement, and preserves the unread suffix when the input boundary moves. A failed proof or capacity check preserves the staging bytes, input cursors, and retained slots. Later records can match either verified template independently even when both have the same length. [Prior bootstrap and placement proof](wide-certificate-uncapped-bootstrap.md)

## Matched measurements

The 16-record fixtures use disjoint rotating row templates of the same period, with the schedule A,A,A,B repeated twice and eight alternating records afterward. Both leading-row patterns are measured at 61-, 62-, and 63-bit fields and all three read modes.

Three serial runs on CPU 2 alternated the candidate and a separate PR #168 build at `b79fd09` against the same warm input files. Each observation is the median of 15 rotating groups of 24 decisions and includes opening the file, hashing, membership checks, framing, reads, and replay. A pooled cell contains nine paired observations over seeds 133–135 and the three runs. The host used GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C. The exact suites ran on other pinned cores.

| Read mode | Shared period | Changed rows | #168, µs | Same-period retention, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 0 and period | 72.088–73.825 | 46.155–46.782 | 1.553–1.576× |
| Uncapped | 257 | 0 and period + 3 | 72.665–73.341 | 46.805–47.142 | 1.545–1.552× |
| Uncapped | 263 | 0 and period | 71.694–72.988 | 46.283–47.908 | 1.513–1.547× |
| Uncapped | 263 | 0 and period + 3 | 71.807–75.210 | 46.943–47.459 | 1.534–1.542× |
| 12,378 bytes | 257 | 0 and period | 69.839–71.481 | 38.194–38.369 | 1.817–1.849× |
| 12,378 bytes | 257 | 0 and period + 3 | 70.242–70.375 | 38.348–38.474 | 1.812–1.831× |
| 12,378 bytes | 263 | 0 and period | 69.080–69.811 | 37.612–38.591 | 1.827–1.848× |
| 12,378 bytes | 263 | 0 and period + 3 | 69.230–70.232 | 37.546–38.291 | 1.822–1.844× |
| 18,558 bytes | 257 | 0 and period | 68.440–69.456 | 37.438–37.846 | 1.828–1.854× |
| 18,558 bytes | 257 | 0 and period + 3 | 68.102–68.968 | 37.221–37.742 | 1.806–1.838× |
| 18,558 bytes | 263 | 0 and period | 68.310–68.924 | 37.984–38.582 | 1.767–1.805× |
| 18,558 bytes | 263 | 0 and period + 3 | 68.275–69.434 | 37.787–38.256 | 1.790–1.807× |

All 36 target cells reached **1.513–1.854×** pooled throughput against PR #168. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.945×. Individual control medians below 0.95× totaled 1.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #168 |
| --- | ---: | ---: |
| Uncapped workloads | 267 | 0.970× |
| 12,378-byte capped controls | 48 | 0.983× |
| 18,558-byte capped controls | 48 | 0.984× |

## Exact checks

The instrumented UBSan runs confirmed installation and later replay of both same-period slots. They checked capacity rejection on a short period-263 record, byte preservation on overlap, and unchanged staged bytes, cursors, and metadata on rejected proofs. A byte-exact rotated seed with extra tail differences exercised duplicate rejection followed by ordinary exact replay. Valid false hints, invalid sums inside and after the seed, partial headers and bodies, and complete and truncated pipe streams agreed with the affine oracle. All 53 Python unit tests passed.

A separate fixture with 192 rows sharing a first table index exhausted the duplicate comparison's anchor budget. The reader preserved its slots and verified the stream through exact fallback. The next checkpoint is to test complete-row filtering on these crowded anchors.

## Reproduction

The bundled benchmark reports the candidate in `full_bootstrap_period_us`. For the independent control, compile the last reader from `b79fd09` with the same flags and time it alongside the candidate, alternating order as above.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
