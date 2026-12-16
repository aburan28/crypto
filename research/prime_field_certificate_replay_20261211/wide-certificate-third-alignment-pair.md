# Third alignment pair for two prefix changes

Records with two changes in separate alignment pairs reached **2.35–2.52×** the throughput of the two-pair verifier. The lowest pooled control throughput was **0.979×**, and input staging stayed at **24,720 B**.

## Alignment and verification

The reader first tries the existing exact-rotation, four-row, and two-pair paths. When both two-row alignment pairs fail, rows 4 and 5, zero-indexed, provide a third disjoint candidate. The reader first tests the predicted offset. On a miss, it scans at most one verified period and stops after 32 unsuccessful positions sharing the first index. It compares both complete rows, even when the pair wraps. A match at offset (q) proposes shift (q - 4) modulo the verified period.

At most two changed rows can alter two of the three disjoint pairs. Even a full pair match can occur at the wrong offset, so every proposed shift goes through the same two-change verifier. It compares every other byte to a verified span, checks each differing row, and uses normal exact replay if a third difference or an invalid row is found. Existing refill checks invalidate old verified positions. The third pair adds no encoded-row copy or input buffer. [Two-row verification](wide-certificate-two-changes.md)

## Matched measurements

Each fixture has 16 records of 512 encoded rows in a 61-, 62- or 63-bit field. The first record in each four-record group is unchanged. Each of the other records replaces two valid rows, at indices 0 and 3 or at indices 1 and 2. This changes one row in each of the first two pairs. The readers use the same two-row budget and open the same warm unbuffered file, with table hashing, membership, framing and replay included.

The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Throughput ratios are computed from matched timings before taking medians.

| Workload | Two pairs, µs | Three pairs, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, rows 0 and 3 | 51.688–52.105 | 20.670–20.770 | 2.496–2.507× |
| Period 97, rows 1 and 2 | 51.854–52.522 | 20.813–21.097 | 2.414–2.517× |
| Period 128, rows 0 and 3 | 52.494–52.853 | 22.172–22.326 | 2.373–2.406× |
| Period 128, rows 1 and 2 | 52.774–52.914 | 22.311–22.468 | 2.352–2.364× |
| One changed row | 17.316–21.076 | 17.357–21.200 | 0.994–1.003× |
| Other two-row changes | 18.959–20.108 | 18.919–20.079 | 0.995–1.004× |
| Identical and unchanged rotations | 16.766–17.392 | 16.732–17.415 | 0.995–1.007× |
| Unrelated periodic records | 26.122–29.288 | 26.458–29.869 | 0.979–0.989× |
| Three changes | 24.673–27.436 | 24.617–27.043 | 0.998–1.011× |
| Dense changes | 51.940–53.545 | 52.203–54.043 | 0.981–1.002× |
| Unique rows | 60.124–60.459 | 60.032–60.456 | 0.998–1.002× |

The lowest individual-run median for a two-prefix-change fixture was 2.334×. Five individual control medians ranged from 0.903× to 0.930×, on other two-row, one-row, or unrelated records. The pooled medians cleared the 0.95× target for every control.

GCC reports **30,416 B** for both reader entry frames and **336 B** for the sparse helper in both modes. The existing segmented replay path still sets the conservative stack bound at **30,872 B**, including **6,152 B** outside the input window. The encoded table remains **8,208 B**, and the Python wrapper traces 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples and the third-pair controls. They include matching pairs at different offsets, a pair split across the period boundary, invalid sums in either changed row, a third change in a one-row final block, and chunk caps that force a refill between records. Malformed frames, recycled offsets, packed replay regressions and all 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
