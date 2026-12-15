# Crowded anchors in synthetic wide certificates

PR #169 (`188b108`) limits each exact rotation search to 32 candidate anchors. A synthetic row with a common first table index can exhaust that allowance even though its full row is unique. The draft tests whether complete-row filtering recovers these cases within the same proof and refill bounds.

## Predeclared fixtures

The 16-record schedule uses A,A,A,B twice, then A,B four times. There are two distinct templates of period 257 or 263. Each template contains 192 distinct row triples with first index 1 and fills its remaining rows from a different first index. Replacement rows also have first index 1 and are excluded from both templates. For record `i`, the phase is `47 * i % period`. Both variants change row 0 and also change either row `period` or `period + 3`. The second record has a true alignment beyond 32 first-index matches, and the first B record has a changed leading row that shares the anchor of more than 32 rows in A.

## Independent baseline

A separate build from the reader source at `188b108` verified the predeclared streams against the affine oracle. The timed measurements used warm files on CPU 2 with GCC 14.2.0 and CPython 3.12.14. Each observation is the median of 15 groups of eight decisions using the existing `measure` routine. The ranges below are in microseconds per stream across seeds 133–135. The final comparison will pair both binaries on identical inputs and retime the baseline alongside the candidate.

| Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| 257 | period + 3 | 61 | 47.830–50.355 | 46.039–47.255 | 43.444–46.287 |
| 257 | period + 3 | 62 | 49.446–49.727 | 45.464–45.869 | 43.199–45.370 |
| 257 | period + 3 | 63 | 49.369–52.605 | 43.865–46.997 | 45.262–49.926 |
| 257 | period | 61 | 47.681–50.190 | 45.174–46.083 | 45.141–45.341 |
| 257 | period | 62 | 49.650–50.989 | 45.138–45.544 | 45.099–45.194 |
| 257 | period | 63 | 49.374–50.236 | 44.684–46.573 | 43.213–45.728 |
| 263 | period + 3 | 61 | 55.027–55.923 | 43.762–46.173 | 45.174–46.296 |
| 263 | period + 3 | 62 | 54.704–57.977 | 44.030–47.667 | 45.023–48.547 |
| 263 | period + 3 | 63 | 54.625–55.500 | 43.951–48.590 | 43.487–46.137 |
| 263 | period | 61 | 52.843–60.243 | 43.940–46.228 | 43.254–46.294 |
| 263 | period | 62 | 54.788–58.402 | 43.721–46.049 | 43.511–45.975 |
| 263 | period | 63 | 54.735–58.282 | 45.831–47.453 | 43.564–47.978 |

All 36 target cells have a baseline. The independent UBSan build agreed with affine replay at all field widths and caps for complete and short valid streams, an invalid sum, a partial header, and a partial body. Run the bundled `wide-certificate-streaming.py` benchmark with `--read-ahead --timing-chunk-cap CAP` and select `anchor257-*` and `anchor263-*`. At the predeclaration checkpoint `68a04ee`, the verifier sources were byte-for-byte identical to `188b108`.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `188b108` and the candidate used the same flags and warm files on CPU 2. One pooled field and workload cell contains nine paired observations across three seeds and three passes. Each timing includes open, hashing, membership, framing, reads, and replay.

| Read mode | Shared period | Changed rows | #169, µs | Complete-row filtering, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 0 and period | 49.763–50.710 | 27.422–28.017 | 1.772–1.827× |
| Uncapped | 257 | 0 and period + 3 | 49.850–51.622 | 27.671–28.137 | 1.804–1.816× |
| Uncapped | 263 | 0 and period | 56.078–56.136 | 27.821–29.329 | 1.974–2.009× |
| Uncapped | 263 | 0 and period + 3 | 54.482–56.082 | 28.280–29.697 | 1.858–1.991× |
| 12,378 bytes | 257 | 0 and period | 46.564–46.591 | 23.735–24.165 | 1.869–1.956× |
| 12,378 bytes | 257 | 0 and period + 3 | 45.687–46.506 | 23.808–24.053 | 1.858–1.929× |
| 12,378 bytes | 263 | 0 and period | 46.554–46.636 | 23.944–24.259 | 1.893–1.917× |
| 12,378 bytes | 263 | 0 and period + 3 | 45.212–47.948 | 24.071–24.423 | 1.881–1.902× |
| 18,558 bytes | 257 | 0 and period | 45.534–46.747 | 23.806–24.220 | 1.880–1.942× |
| 18,558 bytes | 257 | 0 and period + 3 | 45.608–46.786 | 23.766–24.353 | 1.877–1.929× |
| 18,558 bytes | 263 | 0 and period | 46.377–47.273 | 24.201–25.338 | 1.878–1.939× |
| 18,558 bytes | 263 | 0 and period + 3 | 45.131–46.272 | 24.066–24.454 | 1.857–1.873× |

All 36 target cells reached **1.772–2.009×** pooled throughput against PR #169. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.889×. Individual control medians below 0.95× totaled 20.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #169 |
| --- | ---: | ---: |
| Uncapped workloads | 279 | 0.960× |
| 12,378-byte capped controls | 60 | 0.981× |
| 18,558-byte capped controls | 60 | 0.975× |

## Search bounds and exact verification

The retained reader uses the right operand as an inexpensive prefilter for a complete-row comparison. Only a complete row match counts toward the 32-candidate limit when comparing two equal-period long seeds or seeking a replay phase for a long retained template. With a long seed already retained, a stride scan that yields no hint may check periods 257 through 263 by comparing four consecutive rows. This selection and the ordinary scan share one refill attempt and lead to at most one full seed proof. The 24,720-byte staging array and overlap-safe placement are the same as in PR #169. The short-period search still uses its original candidate limit and first-operand anchor.

A successful hint triggers complete verification of the seed and all rows that differ from the proposed rotation. Verified references and cursors stay intact when a candidate is declined. Repeated complete rows can still exhaust the budget, and an ambiguous phase can fail exact sparse replay. Both paths fall back to ordinary verification.

The instrumented UBSan probe recovered the known phase beyond 32 first-index matches, exercised replay from both same-period slots, and checked the one-attempt-per-refill limit. It declined byte-exact rotated duplicates and verified exact fallback when 32 complete rows matched. It also checked overlap, false hints, invalid sums, preserved bytes and cursors on rejection, and partial reads from a pipe. The probe ran at all three caps and field widths. All 53 repository unit tests passed.

The full affine and UBSan regression suite passed in all three read modes. Run it with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` for each of `0`, `12378`, and `18558`.

## Next checkpoint

Repeated full rows are a remaining source of ambiguity. Test whether an additional exact row or pair can identify a useful phase before spending the existing search budget. Include cases where two complete pairs also coincide, so a stronger selection rule still has to preserve exact fallback.
