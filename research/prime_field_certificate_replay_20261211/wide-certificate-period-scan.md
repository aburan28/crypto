# Bounded non-power-of-two period detection

The bounded detector verified the 97-row cycle **3.14–3.36× faster** than uncached replay and **3.11–3.24× faster** than fixed-stride replay. No-reuse throughput medians were **0.991–1.023×** uncached and **0.973–1.020×** fixed-stride. The native stack bound remained below 8 KiB. [Fixed-stride control](wide-certificate-record-cache.md)

## Detection and exact reuse

A preflight reads framed row data from the first record and, when the midpoint lies within the first 64 records, the midpoint record. It skips general scanning when it finds a recognized fixed stride. Otherwise it looks at row-aligned candidate strides from 8 through the smaller of 256 and the last offset with a complete four-row prefix. It compares the first operand word, then compares the whole four-row prefix on a match. Each scan checks at most 249 operand words and 32 full prefixes. It walks at most 64 headers and checks each declared body length before advancing.

A discovered stride selects an exact verification strategy. In every relevant record, the verifier checks the record's identity and framing, reconfirms the prefix at that stride, verifies the first full block, and compares every later block or partial block with the corresponding verified bytes. Every mismatch goes through full replay. Because a matching block has the same ordered index triples in the same immutable validated table, it has the same already checked result. Discovery can observe unverified bytes and can never accept a row.

The no-stride branch calls the matched fixed-stride implementation compiled in a separate translation unit from the same verifier source. Earlier builds that combined both paths in one replay kernel missed the no-reuse bound. Fixed-stride periods remain available on all records. Non-power-of-two periods require a usable probe and can fall back if a period exceeds 256, the candidate budget is exhausted, or reuse appears outside the sampled records.

## Measurements and tests

Each result uses the same encoded 16 × 512-row batch on each implementation. Time includes hashing, table validation, discovery where enabled, and the full decision. The pooled median paired ratios use seeds 133–135 across two independent runs, each with 15 rotating passes of eight decisions, on an Intel Xeon Platinum 8573C with GCC 14.2.0 and CPython 3.12.14. Ranges below describe the three field-level medians.

| Workload | Scan vs uncached | Scan vs fixed strides |
| --- | ---: | ---: |
| 97-row cycle | 3.140–3.363× | 3.107–3.238× |
| 97-row cycle beginning at the midpoint | 1.361–1.396× | 1.405–1.422× |
| 128-row cycle | 2.931–2.997× | 1.019–1.025× |
| 173-row cycle | 2.305–2.372× | 2.304–2.429× |
| 257-row cycle | 0.987–1.009× | 0.993–1.011× |
| Unique rows | 0.991–1.023× | 0.973–1.020× |

Against fixed strides, one 62-bit no-reuse run measured 0.939× at the median. Its pooled median was 1.001×. Against uncached replay, every field-level no-reuse median in both runs stayed within the 5% slowdown budget.

The scanner's packed entry point reports 112 stack bytes and its known-stride replay reports 5,552. The fallback's verifier and resolved helper stack bound is 5,944 bytes. Taking the larger route and allowing a return address under the dispatch frame gives **6,064 B** on this build. The Python wrapper adds 681 traced bytes. The memory boundary excludes input buffers, dynamic linker setup and uninstrumented wrapper internals.

Both affine and UBSan checks passed. Additional cases cover an anchor-saturated but nonperiodic record, short records, malformed lengths and identities near the sampling boundary, a large declared certificate count, a partial last block, and wrong results after matching prefixes.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive --scan-period
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive --scan-period --sanitize --checks-only
```
