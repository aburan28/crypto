# Learning a rotation reference after prefix changes

The displaced probe and later verified reference achieved **1.90–2.08×** the three-pair reader's throughput when every record had prefix changes. The lowest pooled control throughput was **0.975×**, and input staging stayed at **24,720 B**.

## Discovery and verification

The usual first-row period probe runs first. When it finds no period, the reader can apply the same bounded probe starting at row 4, zero-indexed. This skips the four-row prefix and keeps the original discovery schedule. A repeated sequence proposes only a stride. The reader verifies the entire record before retaining any reference to it.

If the stride came from the displaced probe and the verified record contains two complete periods, rotation comparisons use its second period. Shorter records retain the original first-block comparison. The whole-record check still compares from row zero, and the rotation check requires a complete reference period and a matching refill identifier.

A false period can affect alignment or cause a fallback. Every row reused after alignment is byte-equal to an independently verified row under the same table and field. The existing sparse verifier checks any differing rows and uses normal exact replay when it finds a third mismatch. [Two-row verification](wide-certificate-two-changes.md)

## Matched measurements

Each fixture has 16 records of 512 encoded rows. Every record changes row 0 or rows 0 and 3, including the first record in each read-ahead window. Both readers open the same warm unbuffered file. Timing includes table hashing, membership, framing and replay. The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

Ranges cover the pooled medians for the 61-, 62- and 63-bit fields. Times are microseconds per fixture, and throughput ratios use matched times before taking medians.

| Workload | Three-pair reader, µs | Later reference, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Period 97, every first row changed | 59.915–60.293 | 28.888–29.186 | 2.070–2.081× |
| Period 97, every first and fourth row changed | 59.692–59.933 | 29.956–30.093 | 1.995–2.000× |
| Period 128, every first row changed | 59.714–59.992 | 29.677–29.991 | 2.014–2.028× |
| Period 128, every first and fourth row changed | 59.736–59.959 | 30.880–30.956 | 1.903–1.943× |
| Prior one-row workloads | 17.472–21.169 | 17.535–21.225 | 0.991–1.000× |
| Prior two-row workloads | 18.992–22.525 | 19.131–22.592 | 0.992–1.006× |
| Identical and unchanged rotations | 16.869–17.522 | 16.925–17.631 | 0.987–0.999× |
| Unrelated periodic records | 26.580–31.574 | 26.660–30.051 | 0.995–1.051× |
| Three split changes | 24.635–27.157 | 24.687–28.867 | 0.975–0.998× |
| Dense changes | 51.952–53.910 | 52.251–53.828 | 0.982–1.031× |
| Unique rows | 59.905–60.250 | 60.295–60.989 | 0.986–0.995× |

The lowest individual-run median for a fixture with every prefix changed was 1.803×. Five individual control medians ranged from 0.907× to 0.945×. The pooled medians cleared the 0.95× target for every control.

GCC reports **30,416 B** for the new entry frame and **336 B** for the sparse helper. The existing 400 B segmented path still sets the conservative native stack bound at **30,872 B**, including **6,152 B** outside the input window. The encoded table remains **8,208 B**, and the Python file wrapper traces 789 B.

The affine oracle and UBSan agreed on 38,520 exhaustive triples and the new reference cases. They cover a false eight-row hint, a valid change in the later reference, an invalid sum there, a wrapped alignment with a partial tail, a reference too short to supply a second whole period, and a refill between records. The packed replay regressions and all 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
