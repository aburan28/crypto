# Exact rotated replay with two changed rows

Two adjacent changes replayed **1.28–1.34× faster** than the one-row budget. Two changes split between the first and final blocks replayed **1.27–1.36× faster**. The worst pooled control throughput was **0.977×** the one-row verifier, and the input window stayed at **24,720 B**.

## Verification

The reader retains exact whole-record and rotation comparisons before the sparse path. The sparse path can use the already-proved first period inside the current record or a rotation of verified bytes in the same refill interval. The header, bounds and table checks still run for every record.

For each span, an exact byte comparison either proves all remaining rows or establishes that at least one row differs. A binary search proves the equal prefix and locates the first differing row. The verifier records that row's address and repeats the comparison on the suffix. The two-row budget applies across the entire record, including wrapped spans and the final partial block. Once both slots are occupied, a further unequal suffix sends the entire record through normal exact replay.

After every other row matches verified bytes, the verifier checks each recorded row with the existing row verifier. A failed check also sends the record through normal exact replay. The reader saves at most two addresses and does not copy encoded rows. Its refill checks still invalidate old references before their buffer positions can be reused. [One-row comparison proof](wide-certificate-sparse-rotations.md)

## Matched measurements

Each fixture has 16 records of 512 encoded rows in a 61-, 62- or 63-bit field. The first record in each four-record group stays unchanged. Each of the other records has two valid replacements. In the adjacent case, the replacements are the last two rows of the first period. In the split case, the replacements are the final rows of the first and final blocks. The three-change control also replaces the final row of the second period. The harness uses the same search and replay code with budgets of one and two for both timed methods.

The readers open the same warm unbuffered file. Timing includes table hashing, membership, framing and all row decisions. The platform was CPython 3.12.14, GCC 14.2.0 and an Intel Xeon Platinum 8573C. The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. Ranges are the field-level pooled medians in microseconds per fixture. Throughput ratios use matched timings before taking medians.

| Workload | One-row budget, µs | Two-row budget, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, adjacent changes | 24.739–24.785 | 19.038–19.248 | 1.282–1.301× |
| Period 97, split changes | 24.529–24.756 | 18.952–19.157 | 1.274–1.295× |
| Period 128, adjacent changes | 26.426–26.658 | 20.042–20.122 | 1.312–1.336× |
| Period 128, split changes | 26.369–27.042 | 19.833–19.887 | 1.341–1.355× |
| One changed row | 17.383–20.973 | 17.344–20.711 | 0.986–1.009× |
| Identical and unchanged rotations | 16.783–17.574 | 16.727–17.343 | 0.987–1.009× |
| Unrelated periodic records | 25.924–29.516 | 25.983–29.563 | 0.993–1.000× |
| Three split changes | 24.431–26.767 | 24.509–27.172 | 0.986–0.998× |
| Dense changes | 51.550–53.533 | 51.824–53.228 | 0.977–1.008× |
| Unique rows | 60.267–61.843 | 60.624–62.096 | 0.989–1.001× |

The lowest independent-run median for either two-row workload was 1.270×. Two individual-run 61-bit control medians missed the 0.95× threshold, at 0.918× for a one-row prefix change and 0.947× for unique rows. Their pooled medians cleared the threshold.

GCC reports **30,416 B** for either entry frame and **336 B** for the sparse helper. The segmented replay path remains the larger nested path at 400 B. With the earlier arithmetic and return-address allowances, the native stack bound is still **30,872 B**, including **6,152 B** outside the input window. The encoded table is **8,208 B**, and the Python file wrapper traces 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples, the malformed frame cases, and the new two-change checks. The new cases put errors in either recorded row or in the third changed row. They cover offsets in the same span, across the wrap, and in a two-row final block. The recycled-offset cases, packed replay regressions and 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
