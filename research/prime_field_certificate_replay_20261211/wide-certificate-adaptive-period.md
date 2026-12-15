# Period rediscovery at read-ahead boundaries

Bounded rediscovery achieved **1.71–1.79×** the fixed-period reader's throughput on alternating windows. The lowest pooled control ratio was **0.970×**, and input staging held at **24,720 B**.

## Verification

When an earlier displaced probe learned the period, the reader first tries that period for the first usable seed in a new refill interval. A failed seed permits one bounded probe starting at row 4. The reader considers a replacement only if it differs from the current period and a complete later reference period fits in the record.

The new period remains a candidate while exact seed replay verifies its reference rows arithmetically and checks the rest by byte equality or exact verification of up to two differing rows. Successful replay commits the period and reference offset and resets the rotation prediction. An unsuccessful probe or replay preserves the earlier period and sends the record through ordinary exact replay. Refill identifiers still govern reference validity and the input staging buffer stays fixed. [Exact seed replay](wide-certificate-verified-window-seed.md)

The retry is out of line, and the original stride hint remains inline inside the existing reader. These boundaries keep the ordinary replay loop independent of the replacement search.

## Matched measurements

The fixtures have 16 records with 512 rows in a 61-, 62- or 63-bit field. Consecutive groups of four records switch between periods 97 and 128, with both orders tested. Every record changes row 0 and either row (s) or row (s+3), zero-indexed, for its true period (s). Both readers open the same warm unbuffered file. Timing includes table hashing, membership, framing and replay.

The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Throughput ratios use matched timings before taking field-level medians.

Ranges cover pooled field-level medians. Times are microseconds per 16-record fixture.

| Workload | Fixed learned period, µs | Adaptive period, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Starts at 97, changes at 0 and period | 38.327–38.684 | 22.162–22.266 | 1.716–1.742× |
| Starts at 97, changes at 0 and period + 3 | 38.121–38.391 | 22.208–22.284 | 1.708–1.726× |
| Starts at 128, changes at 0 and period | 39.043–39.212 | 22.260–22.343 | 1.749–1.770× |
| Starts at 128, changes at 0 and period + 3 | 38.933–39.992 | 22.291–22.349 | 1.744–1.789× |
| Prior prefix and leading-period changes | 17.563–22.269 | 17.483–22.233 | 0.999–1.008× |
| Other sparse changes | 17.558–22.053 | 17.632–22.182 | 0.992–1.004× |
| Identical records and unchanged rotations | 16.873–17.706 | 16.876–17.623 | 0.994–1.006× |
| Unrelated periodic records | 27.876–31.590 | 27.818–31.308 | 1.000–1.006× |
| Three split changes | 25.127–28.020 | 25.354–28.077 | 0.997–1.001× |
| Dense changes | 46.063–48.389 | 45.702–48.309 | 0.996–1.018× |
| Unique rows | 52.628–54.618 | 53.831–54.488 | 0.970–1.006× |

The lowest independent-run median on a switching fixture was 1.696×. Two individual control medians missed 0.95×, at 0.905× and 0.907× on prior prefix workloads. Their pooled medians cleared the threshold.

A separate pinned comparison interleaved the final adaptive reader with the previous commit's fixed-period reader on the same files. The field-level medians were 0.995–1.030× for unique rows and 0.968–1.035× for period-97 dense changes.

GCC reports **30,384 B** for either entry frame. The replacement, seed, sparse span and relation frames are 144 B, 432 B, 336 B and 240 B. Including the earlier arithmetic helper allowance and a 48 B return-address allowance gives a conservative **31,616 B** native stack bound, of which **6,896 B** is outside the input window. The encoded table remains **8,208 B** and the traced Python file wrapper uses 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples and the period-switch cases. Those cases cover both switch directions, a false replacement hint, a short seed, an invalid row in a candidate reference, an invalid first row, and split refills. Packed replay regressions and all 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
