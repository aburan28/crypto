# Exact segment reuse with sparse changes

For batches with one valid changed row per later block, exact segment reuse improved throughput **1.85–1.91× at period 97** and **1.75–1.80× at period 128** against whole-block fallback. No-reuse medians stayed within 5% of both controls. Dense-change throughput stayed within 3% of whole-block fallback in the pooled results. [Whole-block verifier](wide-certificate-period-scan.md)

## Exact verification

The verifier checks the first block of each selected record against the validated immutable point table. A later block that matches all verified bytes reuses the entire decision. When the block differs, the verifier compares aligned segments of up to eight rows against the corresponding reference bytes. An equal segment contains exactly the already-verified index triples. The verifier checks every row of a differing segment. At the second differing segment, it verifies the entire remaining suffix. The last segment and last block use their actual remaining row counts, so every comparison stays within the verified reference and the framed candidate record.

Stride discovery only selects a strategy. It cannot authorize any equality or accept a row. The unchanged whole-block check, all record checks, and the exact row cache still apply. When no stride is discovered, the segmented build calls the same separately compiled fallback as the whole-block control.

## Matched measurements

Each fixture contains 16 certificates with 512 rows and a 513-slot table. The sparse workloads change the last row of every later block, including partial blocks. The dense 97-row workload changes every row after the four-row detection prefix of each later block. Each replacement is a different valid synthetic relation. The unique workload has 8,192 distinct tuples. Timing includes hashing, table checks, discovery and all certificate decisions.

The table reports medians across two independent runs of seeds 133–135. Each seed uses 15 rotating passes of eight decisions, on CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Speedups use paired ratios. Ranges below cover the three field-level pooled medians.

| Workload | Uncached, µs | Whole-block, µs | Segmented, µs | Segmented vs uncached | Segmented vs whole-block |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sparse 97 | 45.938–47.557 | 33.395–35.858 | 17.987–18.653 | 2.454–2.654× | 1.851–1.905× |
| Sparse 128 | 46.999–47.529 | 34.706–36.363 | 19.860–20.305 | 2.295–2.397× | 1.747–1.797× |
| Dense 97 | 46.839–48.107 | 57.824–59.194 | 58.791–59.154 | 0.795–0.808× | 0.973–1.025× |
| Unique | 45.872–48.019 | 47.289–48.411 | 47.586–47.890 | 0.963–1.015× | 1.004–1.020× |

The lowest independent-run no-reuse median was 0.958× against uncached and 0.997× against whole-block fallback. Dense changes still cost about 20% of throughput against uncached replay.

The segmented build reports 112 stack bytes for dispatch, 5,584 for stride replay and 400 for the segment helper. Adding the previously inspected wide arithmetic helper and return-address allowance gives a **6,152 B** packed verifier bound. The separately compiled fallback is bounded by 5,944 bytes before dispatch. The Python wrapper adds 681 traced bytes. Dynamic linking, the encoded inputs, and uninstrumented wrapper internals fall outside those figures.

The affine oracle and UBSan agreed on the wide and exhaustive controls. Added cases cover a valid partial final block, one-byte truncation, a false sum in a previously matching segment, and a false sum in the dense suffix after the second mismatch.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive --scan-period --segment-reuse
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive --scan-period --segment-reuse --sanitize --checks-only
```
