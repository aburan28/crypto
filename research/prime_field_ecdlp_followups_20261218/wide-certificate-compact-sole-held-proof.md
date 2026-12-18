# A distinct compact held proof after both second anchors miss

PR #229 recovers the compact rival when both second anchors miss and the rival alone fits. These fixtures reverse the fit while keeping the order of the held template. They test whether the reader can retain two distinct aligned seeds of the same long period.

## Declared grid

Cross record lengths 280, 284, 290, and 294, held strides 257 and 263, change placements 112 and 116 or 120 and 124, and 61-, 62-, and 63-bit fields. Use caps of 0, 12,378, and 18,558 bytes for 144 timing cells. Each cell uses seeds 133–135 and the 16-record schedule from PR #229. The first three records and zero-based records 8 and 13 use the original held-order cold template. The other eleven use the short template from the opposite held order.

Require at least 1.25× in each pooled target cell and 0.95× in each of 7,311 pooled historical controls, including all PR #229 targets. Check both slots, exact arithmetic, one proof attempt per refill, fixed 24,720-byte staging, unread bytes across rejection, and malformed or partial inputs under UBSan against affine replay. Preserve rotation-equivalent, fitting-short, corroborated-rival, PR #229 rival-only, and ambiguous controls.

## Independent geometry

Affine replay accepted all 2,304 encoded records in 144 streams. The 720 cold records had two aligned held differences. All 1,584 short records matched the first prefixes at exactly 257 and 263 and missed both complete second anchors. The held overlap had four differences and the rival exceeded four. The complete rotated short seed had five differences in 198 records and six in 1,386. The sparse aligned seeds have fewer distinct rows than their corresponding cold seeds, which rules out rotation equivalence.

The independent PR #229 selector nominated 128 on every short record. The instrumented PR #229 reader agreed with affine replay on all 576 valid stream decisions at caps of 0, 37, 12,378, and 18,558 bytes. Each stream installed one proof. Subsequent attempts were rejected, three or four times uncapped and at 18,558 bytes, four times at 12,378 bytes, and eleven times at 37 bytes. The changes preserved the 2,304 original PR #229 fixtures.

## PR #229 timing baseline

Build PR #229 independently at `eedcc8780c9ee08deb8c6dcad1b230e3e90bccb4` with the final reader from `compile_checks` and reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's `compactsoleheld` fixtures. Rotate cap order across 15 groups of eight decisions. Pool each cell across its three seed medians. Timing includes opening the warm file and verifying the stream. The baseline used CPU 1 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 baseline cell medians fell within 20.880–27.832 µs per 16-record stream.

| Rows | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| ---: | ---: | --- | --- | ---: | ---: | ---: |
| 280 | 257 | start | Uncapped | 21.469 | 21.116 | 21.284 |
| 280 | 257 | start | 12,378 bytes | 25.078 | 23.586 | 23.167 |
| 280 | 257 | start | 18,558 bytes | 21.368 | 21.286 | 21.227 |
| 280 | 257 | offset | Uncapped | 21.230 | 21.135 | 21.427 |
| 280 | 257 | offset | 12,378 bytes | 24.120 | 23.061 | 23.512 |
| 280 | 257 | offset | 18,558 bytes | 21.195 | 21.218 | 21.513 |
| 280 | 263 | start | Uncapped | 21.421 | 21.263 | 21.415 |
| 280 | 263 | start | 12,378 bytes | 23.215 | 23.675 | 23.238 |
| 280 | 263 | start | 18,558 bytes | 21.307 | 21.346 | 21.780 |
| 280 | 263 | offset | Uncapped | 21.631 | 21.160 | 21.296 |
| 280 | 263 | offset | 12,378 bytes | 23.177 | 23.457 | 23.177 |
| 280 | 263 | offset | 18,558 bytes | 21.142 | 21.224 | 21.829 |
| 284 | 257 | start | Uncapped | 23.108 | 21.236 | 21.220 |
| 284 | 257 | start | 12,378 bytes | 23.274 | 23.225 | 23.122 |
| 284 | 257 | start | 18,558 bytes | 21.115 | 21.157 | 21.166 |
| 284 | 257 | offset | Uncapped | 21.775 | 21.233 | 25.565 |
| 284 | 257 | offset | 12,378 bytes | 23.187 | 23.212 | 25.439 |
| 284 | 257 | offset | 18,558 bytes | 21.398 | 21.223 | 21.219 |
| 284 | 263 | start | Uncapped | 21.387 | 21.046 | 21.037 |
| 284 | 263 | start | 12,378 bytes | 23.698 | 23.411 | 23.155 |
| 284 | 263 | start | 18,558 bytes | 21.106 | 21.029 | 21.173 |
| 284 | 263 | offset | Uncapped | 20.880 | 21.129 | 21.212 |
| 284 | 263 | offset | 12,378 bytes | 24.545 | 23.406 | 23.115 |
| 284 | 263 | offset | 18,558 bytes | 23.486 | 20.943 | 21.034 |
| 290 | 257 | start | Uncapped | 21.246 | 21.467 | 21.456 |
| 290 | 257 | start | 12,378 bytes | 23.610 | 25.560 | 23.561 |
| 290 | 257 | start | 18,558 bytes | 21.289 | 21.594 | 21.466 |
| 290 | 257 | offset | Uncapped | 21.274 | 23.609 | 23.444 |
| 290 | 257 | offset | 12,378 bytes | 24.980 | 23.448 | 23.355 |
| 290 | 257 | offset | 18,558 bytes | 21.206 | 21.290 | 21.247 |
| 290 | 263 | start | Uncapped | 21.263 | 21.200 | 21.268 |
| 290 | 263 | start | 12,378 bytes | 23.188 | 23.254 | 23.328 |
| 290 | 263 | start | 18,558 bytes | 21.202 | 21.218 | 23.076 |
| 290 | 263 | offset | Uncapped | 21.140 | 24.172 | 21.309 |
| 290 | 263 | offset | 12,378 bytes | 23.146 | 23.182 | 23.399 |
| 290 | 263 | offset | 18,558 bytes | 21.192 | 21.300 | 21.211 |
| 294 | 257 | start | Uncapped | 23.296 | 23.352 | 23.341 |
| 294 | 257 | start | 12,378 bytes | 23.790 | 23.935 | 24.197 |
| 294 | 257 | start | 18,558 bytes | 23.237 | 23.451 | 23.315 |
| 294 | 257 | offset | Uncapped | 23.403 | 23.297 | 27.832 |
| 294 | 257 | offset | 12,378 bytes | 23.826 | 25.553 | 25.879 |
| 294 | 257 | offset | 18,558 bytes | 23.149 | 23.128 | 23.229 |
| 294 | 263 | start | Uncapped | 23.056 | 23.319 | 24.727 |
| 294 | 263 | start | 12,378 bytes | 23.218 | 23.341 | 23.558 |
| 294 | 263 | start | 18,558 bytes | 23.153 | 23.043 | 23.246 |
| 294 | 263 | offset | Uncapped | 22.957 | 23.008 | 22.993 |
| 294 | 263 | offset | 12,378 bytes | 23.952 | 23.377 | 23.584 |
| 294 | 263 | offset | 18,558 bytes | 24.838 | 23.479 | 23.017 |

## Nomination and verified retention

The compact selector keeps a fitting complete short proof and any fitting rival with a matching second anchor. With two complete second-anchor misses, it selects the held stride only when it is the sole fitting long overlap. An incomplete second window or two fitting long overlaps keeps the short nomination. Existing rival-only recovery retains its priority.

The selected aligned seed verifies every row directly or by exact equality with an already verified row. The retained phase check rules out rotations with an exact pair test when one seed has equal adjacent rows and the other has none, including the cyclic boundary. Otherwise the existing comparison verifies rotation equivalence before installing another proof of the same period. The full verifier also checks the aligned tail and every changed row.

The staging array holds the two complete verified compact bodies with the larger-address slot aligned to the end of the allocation. Two 294-row records leave 17,664 input bytes within the fixed 24,720 bytes. The reader reuses complete buffered frames only after checking the header and the body. It compares unchanged spans exactly and verifies the arithmetic at change offsets. For a verified seed with no equal adjacent pair, a matching phase cannot be supported by equal adjacent rows in the incoming record. The reader skips only those impossible anchor searches and retains the exact search for each eligible pair.

The straightforward recovery cleared all 12,378-byte targets in the pilot and missed the gate at the other modes. Trials with alternate field arithmetic, different bootstrap lengths, and unrolled point checks remained below the gate. The selected candidate combines the exact cyclic-pair filter, buffered replay, and direct compact overlap counting. Its pilot minima were 1.248×, 1.364×, and 1.266× at caps of 0, 12,378, and 18,558 bytes, respectively, with one uncapped cell below 1.25×. The formal comparison uses independent full-grid observations.

## Exact verification

All 1,584 short target nominations selected the held stride. The 1,584 PR #229 rival-only nominations still selected the rival. Direct checks also covered 720 rotation-equivalent seed comparisons, the fitting-short and corroborated-rival choices, the sole-held-prefix fallback, partial second windows on either fitting long order, and ambiguous overlaps.

All 6,048 targeted UBSan stream decisions across three seeds, three fields, and caps of 0, 37, 12,378, and 18,558 bytes matched affine replay. Each of 576 target streams installed exactly two non-rotation-equivalent seeds of the same period and reused both slots. Every one of 576 rotation-equivalent streams installed one proof. Every over-budget control exercised a rejected proof. The instrument asserted 24,720 allocated staging bytes, at most one proof attempt per refill, preservation of unread bytes, and unchanged slot metadata and retained bytes after rejection. Other controls include a shortened refresh record, truncated headers and bodies, and malformed rows before and after both slots were installed.

The full UBSan stream suite passed for the 61-, 62-, and 63-bit fields. The default narrow build passed its affine checks under UBSan. An additional 72 decisions with pipe writers sending 113-byte chunks matched affine replay at caps of 0, 37, 12,378, and 18,558 bytes.

The instrumented candidate and PR #229 agreed on all 21,933 historical stream decisions, comprising 7,749 uncapped and 7,092 per measured cap. All seven common path counters were also identical.

To reproduce the complete exact grid, run `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The observed run assigned one field width to each process and used the same fixtures and assertions.

## Matched timing

Build PR #229 at `eedcc8780c9ee08deb8c6dcad1b230e3e90bccb4` and the frozen candidate independently with the flags used for the baseline. Use the same input bytes for both readers, alternating their order across 15 groups of 24 verification decisions for each seed, workload, field, cap, and pass. Timing includes opening the warm file and verifying the complete stream. Pool the median baseline-to-candidate ratio across the three seeds and all complete passes for the read mode.

The uncapped grid has 877 workload kinds, with 804 at each capped mode. Use the list in `run()` plus `unique`, `cycle97`, and `cycle128`. For the capped grids, omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`, with the `longbehindshort` family retained. This enrolls 144 targets and 7,311 historical control cells.

The initial passes ran on CPUs 1, 2, and 3 under GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C guest with a four-CPU quota. For gates, use each recorded baseline time minus 0.0005 µs and each candidate time plus 0.0005 µs before calculating paired ratios.

All 144 targets cleared 1.25× with pooled ratios of 1.253–1.482×. All 7,311 historical controls cleared 0.95×. The 144 PR #229 targets also cleared the control floor, with pooled ratios of 1.003–1.079×. The table reports rounding-safe minima.

| Read mode | Target cells | Minimum target ratio | Historical control cells | Minimum historical ratio | Minimum PR #229 target ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 48 | 1.263744× | 2,583 | 0.968825× | 1.007872× |
| 12,378 bytes | 48 | 1.368835× | 2,364 | 0.952265× | 1.018010× |
| 18,558 bytes | 48 | 1.252666× | 2,364 | 0.956365× | 1.003103× |

In the three initial passes, the 63-bit uncapped `only136263-all-leading-periods-offset` control was the only cell below its floor, at 0.939568×. The instrumented control matched the reference decision and all seven path counters in each seed. Two full uncapped replications ran on CPUs 3 and 0, retaining all original observations. The control rose to 0.997211× in the expanded pool. Each uncapped cell uses 15 paired observations and each capped cell uses nine.

Of 81,297 individual historical medians, 5,396 fell below 0.95×. Of 1,584 individual target medians, 101 fell below 1.25×. The lowest individual control, 0.308× in pass e, recovered to 0.999681× in its pooled cell. The result applies to the declared synthetic inputs, fields, read caps, and this host. The Actions budget prevented the GitHub screenshots check from starting.

| Rows | Read mode | Held stride | Change placement | PR #229, µs | Candidate, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 280 | Uncapped | 257 | start | 35.494–36.317 | 26.627–27.531 | 1.312× | 1.319× | 1.332× |
| 280 | Uncapped | 257 | offset | 35.793–36.530 | 27.099–27.716 | 1.310× | 1.310× | 1.297× |
| 280 | Uncapped | 263 | start | 35.973–36.919 | 26.890–27.317 | 1.313× | 1.321× | 1.313× |
| 280 | Uncapped | 263 | offset | 35.595–37.054 | 26.891–27.108 | 1.336× | 1.323× | 1.334× |
| 280 | 12,378 bytes | 257 | start | 39.411–40.941 | 27.857–28.153 | 1.430× | 1.423× | 1.435× |
| 280 | 12,378 bytes | 257 | offset | 39.222–39.786 | 27.361–28.102 | 1.455× | 1.439× | 1.429× |
| 280 | 12,378 bytes | 263 | start | 39.008–39.506 | 27.090–27.627 | 1.434× | 1.446× | 1.427× |
| 280 | 12,378 bytes | 263 | offset | 38.957–39.391 | 26.979–27.628 | 1.407× | 1.419× | 1.431× |
| 280 | 18,558 bytes | 257 | start | 35.743–36.488 | 26.768–26.986 | 1.339× | 1.318× | 1.305× |
| 280 | 18,558 bytes | 257 | offset | 35.092–35.760 | 26.694–27.015 | 1.320× | 1.310× | 1.285× |
| 280 | 18,558 bytes | 263 | start | 35.507–36.135 | 26.965–27.543 | 1.304× | 1.304× | 1.307× |
| 280 | 18,558 bytes | 263 | offset | 35.700–37.120 | 26.840–27.605 | 1.335× | 1.316× | 1.318× |
| 284 | Uncapped | 257 | start | 36.181–37.229 | 26.666–26.922 | 1.359× | 1.347× | 1.339× |
| 284 | Uncapped | 257 | offset | 36.016–36.674 | 26.977–27.547 | 1.331× | 1.300× | 1.342× |
| 284 | Uncapped | 263 | start | 34.603–36.205 | 27.084–27.955 | 1.272× | 1.278× | 1.269× |
| 284 | Uncapped | 263 | offset | 34.837–35.775 | 27.028–27.481 | 1.271× | 1.298× | 1.264× |
| 284 | 12,378 bytes | 257 | start | 39.425–40.381 | 27.086–27.477 | 1.475× | 1.459× | 1.433× |
| 284 | 12,378 bytes | 257 | offset | 39.672–40.636 | 27.645–28.285 | 1.427× | 1.411× | 1.421× |
| 284 | 12,378 bytes | 263 | start | 37.804–39.390 | 27.372–28.075 | 1.400× | 1.371× | 1.401× |
| 284 | 12,378 bytes | 263 | offset | 38.089–39.340 | 27.433–27.723 | 1.369× | 1.381× | 1.378× |
| 284 | 18,558 bytes | 257 | start | 35.328–36.416 | 26.857–27.545 | 1.320× | 1.284× | 1.296× |
| 284 | 18,558 bytes | 257 | offset | 35.645–36.123 | 26.838–27.020 | 1.343× | 1.328× | 1.311× |
| 284 | 18,558 bytes | 263 | start | 35.120–35.727 | 27.246–27.324 | 1.296× | 1.269× | 1.256× |
| 284 | 18,558 bytes | 263 | offset | 34.749–35.818 | 27.630–27.958 | 1.285× | 1.253× | 1.278× |
| 290 | Uncapped | 257 | start | 36.386–37.608 | 26.705–27.951 | 1.327× | 1.319× | 1.326× |
| 290 | Uncapped | 257 | offset | 36.039–36.947 | 27.105–27.474 | 1.313× | 1.295× | 1.333× |
| 290 | Uncapped | 263 | start | 35.459–37.290 | 27.189–27.588 | 1.297× | 1.292× | 1.315× |
| 290 | Uncapped | 263 | offset | 35.027–35.846 | 27.150–27.548 | 1.316× | 1.302× | 1.295× |
| 290 | 12,378 bytes | 257 | start | 39.716–40.921 | 27.306–28.195 | 1.458× | 1.450× | 1.423× |
| 290 | 12,378 bytes | 257 | offset | 39.615–40.596 | 28.061–28.586 | 1.430× | 1.416× | 1.433× |
| 290 | 12,378 bytes | 263 | start | 39.076–39.796 | 27.771–28.102 | 1.431× | 1.397× | 1.429× |
| 290 | 12,378 bytes | 263 | offset | 38.661–39.505 | 27.317–27.803 | 1.396× | 1.425× | 1.421× |
| 290 | 18,558 bytes | 257 | start | 35.501–36.338 | 27.111–27.659 | 1.306× | 1.302× | 1.295× |
| 290 | 18,558 bytes | 257 | offset | 35.795–35.987 | 26.921–27.492 | 1.310× | 1.316× | 1.300× |
| 290 | 18,558 bytes | 263 | start | 34.689–35.640 | 27.171–27.270 | 1.301× | 1.278× | 1.287× |
| 290 | 18,558 bytes | 263 | offset | 35.194–35.656 | 27.131–27.930 | 1.310× | 1.307× | 1.285× |
| 294 | Uncapped | 257 | start | 39.318–41.048 | 27.411–28.695 | 1.427× | 1.416× | 1.436× |
| 294 | Uncapped | 257 | offset | 39.535–40.895 | 27.402–28.110 | 1.431× | 1.435× | 1.403× |
| 294 | Uncapped | 263 | start | 39.022–39.587 | 27.721–28.450 | 1.423× | 1.390× | 1.379× |
| 294 | Uncapped | 263 | offset | 39.807–40.952 | 27.923–28.024 | 1.428× | 1.412× | 1.382× |
| 294 | 12,378 bytes | 257 | start | 39.971–41.352 | 27.817–28.037 | 1.456× | 1.446× | 1.446× |
| 294 | 12,378 bytes | 257 | offset | 40.186–41.785 | 27.690–28.653 | 1.482× | 1.462× | 1.419× |
| 294 | 12,378 bytes | 263 | start | 39.378–40.299 | 27.435–28.417 | 1.400× | 1.398× | 1.420× |
| 294 | 12,378 bytes | 263 | offset | 39.819–40.709 | 27.765–28.543 | 1.466× | 1.431× | 1.414× |
| 294 | 18,558 bytes | 257 | start | 38.763–40.522 | 27.483–27.659 | 1.410× | 1.446× | 1.414× |
| 294 | 18,558 bytes | 257 | offset | 38.872–39.514 | 27.479–27.700 | 1.421× | 1.394× | 1.402× |
| 294 | 18,558 bytes | 263 | start | 39.074–39.294 | 27.908–28.134 | 1.392× | 1.389× | 1.393× |
| 294 | 18,558 bytes | 263 | offset | 38.725–40.385 | 27.632–27.907 | 1.432× | 1.394× | 1.394× |

## Next checkpoint

Test whether a complete third anchor can resolve two fitting compact long proofs after both second anchors miss. Use 289-, 290-, 292-, and 294-row records, both orders of 257 and 263, and the same two change placements and seeds. Leave the cold records intact. For a short record, repeat six entries `A, A, B, A, B, B` to length `rows - 257` at offsets 0, 128, and 257. Choose `A` and `B` from the distinct ordinary and anchor rows already used by that record. Use zero-based indices. To corroborate 257 at the third anchor, replace rows 271, 277, 283, and 286 with a distinct verified ordinary row. To corroborate 263, replace rows 271, 277, 280, and 283.

The six-row pattern makes the two long expectations equal throughout their shared overlap. Each edit is therefore counted against both fits. The offset-22 windows are disjoint, so the edits can disrupt either one while keeping the other exact.

All 1,584 short records in this exploratory grid had both first-prefix hits, both second-anchor misses, four aligned differences at each long stride, and an over-budget complete short seed. The complete four-row window at offset 22 matched only the rival stride. The current selector nominated 128 on all 1,584 probes. Affine replay accepted all 144 mixed streams. Enroll these fixtures, measure the matched baseline, and keep the ambiguous result for controls where the third anchor agrees at both strides, misses at both, or is incomplete.
