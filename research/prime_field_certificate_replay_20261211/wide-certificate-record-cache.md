# Per-record exact block reuse in wide certificate replay

Per-record selection improved median throughput **2.86–3.10×** on 128-row cycles and **1.92–2.01×** when reuse began at record five. No-reuse medians stayed within the 5% slowdown budget in both runs. A 97-row out-of-pattern cycle stayed near baseline. [First-record adaptive cache](wide-certificate-row-cache.md)

## Exact block decisions

After checking a record's identity and declared length, the verifier examines its first four rows at candidate strides 16, 32, 64, 128, and 256. A prefix match selects a stride. The verifier checks the first block using the validated table and the full-triple row cache. Every later block or partial block is compared to the corresponding prefix of that verified block. Only byte equality reuses the decisions. A mismatch goes through the exact row verifier, even when the first four rows match. Since equal encodings have equal complete index triples in the same immutable table, equality preserves the already checked membership, bounds, and arithmetic decisions. Neither a prefix probe nor a short hash verifies a row.

The selector runs independently for each record. Cache entries accumulated across records still belong to one immutable table and one field, and the first-block comparison restarts for each selected record.

## Matched benchmark

Every fixture verifies 16 certificates of 512 rows in a 513-slot table. The late case starts with four no-reuse records and repeats a 128-row cycle in the remaining twelve. Churn alternates no-reuse records with separately seeded 128-row cycles. The no-reuse control has 8,192 distinct ordered triples. Each field-level median uses paired seed ratios over 133–135 and 15 rotating passes of eight decisions. Ranges cover two independent runs on CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

| Workload | 61-bit speedup | 62-bit speedup | 63-bit speedup |
| --- | ---: | ---: | ---: |
| 128-row cycle | 2.86–3.02× | 3.00–3.04× | 2.87–3.10× |
| Late reuse | 1.92–2.00× | 2.00–2.01× | 1.99–2.01× |
| Churn | 1.30–1.37× | 1.37–1.40× | 1.37× |
| No reuse | 0.973–1.032× | 0.958–1.029× | 1.000–1.028× |
| 97-row cycle | 0.954–1.041× | 0.995–0.998× | 0.974–0.989× |

The ratios compare against the same build without ordinary row caching. On 128-row cycles, per-record throughput was 3.14–3.46× that of the first-record probe.

The aligned stack bound for the packed verifier is **5,944 B** on the measured build, adding the reported 32-, 3,360-, and 2,464-byte frames with conservative helper and return-address space. The optimized native object calls only the compiler's wide unsigned division and remainder helpers and the linked libc byte comparator. The measured comparator has no stack allocation or nested calls in its reachable routine. The Python harness traced 681 additional wrapper bytes. Input buffers and dynamic-linker setup are outside this bound.

The affine oracle and UBSan passed the existing exact controls and the late-record additions. The new cases cover a valid partial last block, whole-row length overruns, one-byte truncation, an invalid final result after a matching prefix, and repeated malformed probe input.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --record-adaptive --sanitize --checks-only
```
