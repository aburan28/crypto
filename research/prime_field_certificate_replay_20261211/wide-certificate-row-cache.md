# Exact row caching for wide certificate replay

The 64-row adaptive probe met both throughput targets. Repeated 32-row batches ran **1.91–2.27×** as fast as the control across two runs. No-reuse medians ranged from **0.979–1.026×**, within the 5% slowdown limit. Forced caching was faster on repeated 128-row batches, where the shorter probe did not observe a repeat. [Reciprocal and tangent-cache control](wide-certificate-exceptional.md)

## Exact cache scope

The cache retains complete ordered triples of table-local indices. It uses the high eight bits of a mixed 32-bit hash to select one of 256 slots. The lookup happens after record framing, table identifier, and all three index checks. The field parameters and validated immutable table are fixed for the entire replay. A full matching tuple therefore denotes the same already-verified relation. To install an entry, the verifier must first accept that exact tuple through the ordinary or exceptional arithmetic. A collision forces a new exact decision. Each replay starts with an empty cache, and no entry can cross the table or field boundary.

The adaptive build samples up to 64 rows in the first record. It enables the cache when the sample observes at least one-eighth exact tuple matches in its direct-mapped slots. The preliminary scan only selects a path. Its entries are cleared before verification and the uncached row loop is separately specialized. A 128-row repeating cycle has no repeat within the 64-row sample, even though later rows can benefit from forcing the cache.

## Matched workloads and checks

Every batch contains 16 certificates of 512 ordinary rows from the same 513-slot point table. The 32-, 128-, and 512-row fixtures repeat one ordered cycle of distinct triples. The 8,192-row fixture has no equal ordered triples. Both policies perform full table validation and row framing, and timing covers hashing through the full decision. The 32-row fixture and no-reuse ceiling were specified before timing.

Each run used seeds 133–135 and 15 rotating passes of eight batch decisions per implementation. Values below are ranges of field-level median paired throughput ratios across both independent runs on GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C.

| Distinct triples | Forced cache vs control | Adaptive cache vs control |
| ---: | ---: | ---: |
| 32 | 1.885–2.154× | 1.907–2.268× |
| 128 | 1.378–1.500× | 0.943–0.997× |
| 512 | 0.944–1.012× | 0.955–1.031× |
| 8,192 | 0.841–0.907× | 0.979–1.026× |

A preliminary 192-row probe detected the 128-row reuse but missed the no-reuse slowdown budget on one field. The final 64-row policy favors the smaller repeated working set and the no-reuse budget. Late reuse and abrupt changes of working set after the sampled record remain outside this policy.

The oracle tests include two valid full triples that share a cache slot, an invalid changed result that shares both operands and the cache slot, a repeated invalid probe tuple, and an incorrect identifier after valid repeated rows. The same suite checks malformed framing and indices, exceptional cases, and 38,520 exhaustive small-field triples. The final variants passed UBSan.

Compiler-reported stack frames and disassembly of the linked remainder helpers bound adaptive packed verifier stack use at 5,600 bytes and forced packed use at 5,864 bytes, including allowance for return addresses. Neither kernel calls a heap allocator. The traced Python wrapper adds 681 bytes; the input buffers and native internals of the wrapper are outside this instrumented boundary.

```sh
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache
python3 research/prime-field-ecdlp-followups/native-packed-batches.py --wide --reciprocal --membership --exceptional-reciprocal --row-cache --sanitize --checks-only
```
