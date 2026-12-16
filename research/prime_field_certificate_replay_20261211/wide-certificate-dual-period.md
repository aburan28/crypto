# Two verified periods in a read-ahead window

Retaining two verified periods reached **1.637–1.689×** the single-retry reader’s pooled throughput on interleaved records. The lowest pooled control ratio was **0.963×**. The input staging budget was **24,720 B**.

## Exact replay

A successful in-window replacement retains the preceding rotation reference as a second reference. It retains only a pointer to verified bytes already in the window, its period, record length, refill identifier, and rotation prediction. A miss against the current reference can use the saved reference if the refill and record length still agree. Exact byte checks and arithmetic on differing rows establish acceptance. Only a successful replay updates the saved prediction. The existing retry and ordinary exact fallback handle all other records.

A candidate period learned from row bytes supplies no verification by itself. The first reference was already verified before the candidate arrived. The candidate record must pass the complete replacement seed proof before the reader can retain both periods. Refills invalidate both reference pointers, even if the just-read bytes reuse the same address. A record with a different row count bypasses the saved reference. [One in-window retry](wide-certificate-in-window-period.md)

The new reader uses its own translation unit from the same C source. The single-retry reader's compiled `.text` is byte-identical to PR #157 under the benchmark compiler and flags.

## Matched measurements

The workload has sixteen 512-row records at 61, 62 or 63 bits. Each consecutive four-record block uses periods 97, 128, 97, 128, or the reverse order. Rows 0 and *s*, or 0 and *s* + 3, are changed in each record of period *s*. The benchmark times the two unbuffered readers on the same warm file, including hashing, table membership, framing and replay.

The harness used three CPU-2 runs and seeds 133–135 at each field width. It interleaved 15 rotating groups of eight decisions and pooled paired ratios before taking each field-level median. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Times are microseconds per 16-record fixture.

| Workload | Single retry, µs | Two verified periods, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Starts at 97, changes at 0 and period | 43.507–43.819 | 25.969–26.460 | 1.647–1.678× |
| Starts at 97, changes at 0 and period + 3 | 42.693–44.120 | 25.854–26.490 | 1.638–1.667× |
| Starts at 128, changes at 0 and period | 42.208–43.362 | 25.475–25.916 | 1.648–1.689× |
| Starts at 128, changes at 0 and period + 3 | 43.149–43.952 | 25.915–26.064 | 1.651–1.685× |
| Boundary switches | 22.249–22.913 | 22.440–22.932 | 0.992–1.004× |
| Paired in-window switches | 24.400–25.280 | 24.288–25.012 | 0.982–1.010× |
| Prefix and leading-period changes | 17.519–22.626 | 17.539–23.204 | 0.963–1.007× |
| Other sparse changes | 17.364–20.079 | 17.406–20.093 | 0.991–1.005× |
| Fixed-period repeated and rotated records | 16.649–17.281 | 16.757–17.243 | 0.996–1.006× |
| Unrelated periodic records | 25.191–28.025 | 25.206–28.340 | 0.988–1.001× |
| Three split changes | 24.712–26.753 | 24.691–26.623 | 0.997–1.005× |
| Dense changes | 46.300–48.719 | 45.969–48.896 | 0.971–1.034× |
| Unique rows | 54.316–54.508 | 54.393–54.582 | 0.997–1.017× |

Every independent-run control median reached 0.95×. The lowest independent switching median was 1.601×. A separate CPU-3 comparison compiled the single-retry reader from `487f8e8` and tested the same fixture matrix against the two-reference reader. It found 1.645–1.751× on the new workloads and a 0.966× lowest control median.

The staging allocation holds **24,720 B** and the second reference adds 32 B of metadata. The new entry frame is 30,512 B and the single-retry entry frame is 30,464 B, as reported by GCC with `-fstack-usage`. The longest measured native helper chain adds at most 960 B in frame sizes, before return-address and library allowances.

## Exact checks

The affine oracle and UBSan agreed on the 38,520 exhaustive triples, malformed input, both directions of period changes, false replacement hints, and invalid seeds. The returning-period controls check both starting periods, a wrong sum after a change, a short record, and refills split within a header and within rows. The timings also check a wrong final sum in each periodic fixture. All 53 repository unit tests passed.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
