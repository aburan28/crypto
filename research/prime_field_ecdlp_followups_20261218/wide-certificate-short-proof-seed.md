# Exact retention behind a short proof-seed mismatch

The short stride 128 passes the leading prefix and both corroboration windows. It has exactly four adjacent aligned differences, so it passes the screen in PR #221. Against the verifier's rotated proof seed, it has four discrepancies and exceeds the two-row budget. Period 257 is the only fitting long period, and period 263 passes corroboration.

For a record indexed from zero, the verifier's 128-row reference starts at row 132 and its phase is 124. The predicted row at index `i` is `record[132 + ((i + 124) % 128)]`. Two independently changed rows inside that reference each differ from the copy one short stride before and after them. These unchanged copies contribute two discrepancies against each changed reference row. The two changes lie outside the aligned overlaps for the long periods.

The two retained templates use distinct valid rows. In each template, short-cycle positions 4 through 16 form a contiguous run. A shift of one position modulo 128 produces at most four differences against period 257, while the seven-position shift for period 263 produces more.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture 144 baseline timing cells against PR #221 before changing selection. Cross 399-, 401-, 423-, and 435-row records, both orders of two distinct 257-row templates, both reference-row change patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Preserve short-stride priority for controls within two proof-seed discrepancies. Preserve arithmetic proof, both retained slots, one attempt per refill, and 24,720 staging bytes. Verify malformed, rejected, and partial reads against affine replay and UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all 144 PR #221 target cells.

## Baseline observations

All 2,304 target records passed independent geometry and affine replay. Short stride 128 passed its prefix and corroboration checks with four adjacent aligned differences and four discrepancies against the rotated proof seed. Both long periods passed corroboration, and only period 257 fit the long overlap budget.

All 288 refresh probes selected short stride 128 in PR #221. All 288 cold probes selected period 257. A further 288 controls with exactly two discrepancies against the short seed preserved short-stride priority and passed affine replay. The independent UBSan baseline agreed with affine replay on 2,160 decisions across all caps.

Build the PR #221 verifier at `1a795e90acab9946ea540bb395be59ddd9644ee6` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 26.057 to 34.707 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First template | Reference-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 399 | Uncapped | 0 | start | 32.274 | 26.312 | 27.302 |
| 399 | Uncapped | 0 | offset | 28.368 | 26.230 | 26.411 |
| 399 | Uncapped | 1 | start | 26.657 | 28.548 | 28.469 |
| 399 | Uncapped | 1 | offset | 28.239 | 26.095 | 29.811 |
| 399 | 12,378 bytes | 0 | start | 27.719 | 26.828 | 26.765 |
| 399 | 12,378 bytes | 0 | offset | 27.459 | 28.588 | 29.433 |
| 399 | 12,378 bytes | 1 | start | 26.581 | 27.078 | 26.662 |
| 399 | 12,378 bytes | 1 | offset | 29.535 | 29.209 | 27.084 |
| 399 | 18,558 bytes | 0 | start | 27.704 | 28.751 | 30.212 |
| 399 | 18,558 bytes | 0 | offset | 29.313 | 26.535 | 30.451 |
| 399 | 18,558 bytes | 1 | start | 28.259 | 28.012 | 29.125 |
| 399 | 18,558 bytes | 1 | offset | 30.019 | 26.383 | 26.637 |
| 401 | Uncapped | 0 | start | 29.392 | 30.145 | 28.542 |
| 401 | Uncapped | 0 | offset | 26.306 | 28.630 | 26.372 |
| 401 | Uncapped | 1 | start | 29.457 | 26.057 | 26.213 |
| 401 | Uncapped | 1 | offset | 27.411 | 29.661 | 26.418 |
| 401 | 12,378 bytes | 0 | start | 27.267 | 29.794 | 26.561 |
| 401 | 12,378 bytes | 0 | offset | 28.572 | 26.451 | 30.023 |
| 401 | 12,378 bytes | 1 | start | 29.880 | 28.729 | 27.490 |
| 401 | 12,378 bytes | 1 | offset | 29.287 | 26.640 | 29.431 |
| 401 | 18,558 bytes | 0 | start | 28.753 | 29.724 | 26.710 |
| 401 | 18,558 bytes | 0 | offset | 26.309 | 26.459 | 26.868 |
| 401 | 18,558 bytes | 1 | start | 28.662 | 26.329 | 26.666 |
| 401 | 18,558 bytes | 1 | offset | 26.708 | 26.567 | 26.635 |
| 423 | Uncapped | 0 | start | 26.366 | 28.865 | 26.107 |
| 423 | Uncapped | 0 | offset | 28.092 | 26.615 | 27.858 |
| 423 | Uncapped | 1 | start | 26.695 | 29.078 | 32.917 |
| 423 | Uncapped | 1 | offset | 28.585 | 28.147 | 26.292 |
| 423 | 12,378 bytes | 0 | start | 31.543 | 29.149 | 27.215 |
| 423 | 12,378 bytes | 0 | offset | 27.436 | 29.147 | 27.113 |
| 423 | 12,378 bytes | 1 | start | 29.281 | 29.772 | 29.488 |
| 423 | 12,378 bytes | 1 | offset | 27.835 | 27.662 | 27.396 |
| 423 | 18,558 bytes | 0 | start | 27.090 | 27.914 | 29.282 |
| 423 | 18,558 bytes | 0 | offset | 29.056 | 30.574 | 29.363 |
| 423 | 18,558 bytes | 1 | start | 27.335 | 29.368 | 27.404 |
| 423 | 18,558 bytes | 1 | offset | 27.094 | 29.938 | 29.597 |
| 435 | Uncapped | 0 | start | 28.252 | 34.707 | 28.225 |
| 435 | Uncapped | 0 | offset | 28.980 | 28.392 | 26.752 |
| 435 | Uncapped | 1 | start | 26.636 | 26.449 | 28.150 |
| 435 | Uncapped | 1 | offset | 28.306 | 31.090 | 26.530 |
| 435 | 12,378 bytes | 0 | start | 29.404 | 33.768 | 27.612 |
| 435 | 12,378 bytes | 0 | offset | 30.044 | 27.606 | 29.202 |
| 435 | 12,378 bytes | 1 | start | 30.250 | 30.278 | 29.639 |
| 435 | 12,378 bytes | 1 | offset | 27.555 | 30.357 | 29.888 |
| 435 | 18,558 bytes | 0 | start | 29.378 | 29.306 | 27.308 |
| 435 | 18,558 bytes | 0 | offset | 33.630 | 27.324 | 27.306 |
| 435 | 18,558 bytes | 1 | start | 27.381 | 29.247 | 27.206 |
| 435 | 18,558 bytes | 1 | offset | 27.226 | 29.278 | 27.167 |

## Exact verification of the candidate

The rotated seed predicts the same row at indices separated by the candidate stride. Each mismatch against that prediction can account for at most two adjacent aligned differences. This explains why a four-difference adjacent bound admitted the target, even though the actual seed requires exactly four row replays and allows only two. The refresh selector now compares against its own complete rotated seed. The aligned path for strides 255 and 256 retains its prior eligibility.

Period selection still passes through the verifier's arithmetic proof. A 64-bit mask per long slot records the possible low bits of the second word of the first row in a pair. A missing bit rules out a match for that pair. Present bits still require exact byte comparison. The proof of a long seed with a repeated prefix can verify up to eight runs by replaying one representative and comparing every adjacent row in the run. It verifies the remaining suffix through the normal arithmetic replay. The bounded difference search uses exact comparisons through its last row.

The standalone instrumented UBSan build agreed with affine replay on 6,210 decisions. These include 4,032 four-cap target and boundary decisions, 2,160 valid rejected-hint decisions with 1,584 observed proof rejections, and 18 pipe decisions. The four-cap cases cover an extra 37-byte cap, two-discrepancy short-stride controls, shorter valid frames, malformed rows in both the seed and changed tail, and truncated headers and bodies.

All 288 direct short-seed rejection probes chose period 257. All 288 cold probes stayed at 257, and all 288 controls with exactly two discrepancies preserved stride 128. The 432 streams at the timing caps made exactly two retained proofs per stream and used both distinct 257-row slots for subsequent replay. The instrumented build asserted at most one proof attempt per refill and exactly 24,720 staging bytes. Rejected proofs preserved both retained slots and the unread suffix. Accepted moves preserved the unread bytes, with overlaps observed on all 144 uncapped streams and all 144 streams at the 18,558-byte cap.

All 53 repository and tooling unit tests passed. The durable rejected-hint regression agreed with affine replay in the instrumented UBSan build at all three field widths.

The instrumented candidate matched PR #221 on all 18,477 historical stream decisions. The 432 executions of the PR #221 target fixtures changed only the counters for the short overlap screen that this change replaces. Proof attempts, rejections, retained periods, arithmetic replay counters, and unread-byte move counters agreed.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0, 2, and 3. The uncapped pool adds two complete cap-specific passes, with all seven original sweeps included. Pass h ran on CPU 0. Pass i ran on CPU 1. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `1a795e9` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, the short scan-extension patterns, the short scan-continuation patterns, the ambiguous later-witness patterns, and all 144 PR #221 target cells. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First template | Reference-row pattern | #221, µs | Proof-seed selection, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 399 | Uncapped | 0 | start | 47.839–48.703 | 34.581–35.703 | 1.371× | 1.345× | 1.354× |
| 399 | Uncapped | 0 | offset | 47.429–48.119 | 35.031–36.706 | 1.329× | 1.386× | 1.336× |
| 399 | Uncapped | 1 | start | 46.943–48.478 | 34.150–35.741 | 1.396× | 1.329× | 1.380× |
| 399 | Uncapped | 1 | offset | 47.574–48.284 | 35.050–36.118 | 1.362× | 1.370× | 1.349× |
| 401 | Uncapped | 0 | start | 46.630–49.767 | 34.079–37.850 | 1.294× | 1.337× | 1.345× |
| 401 | Uncapped | 0 | offset | 47.704–48.385 | 34.883–36.599 | 1.304× | 1.366× | 1.340× |
| 401 | Uncapped | 1 | start | 47.073–49.386 | 34.466–35.967 | 1.368× | 1.363× | 1.362× |
| 401 | Uncapped | 1 | offset | 48.493–48.766 | 35.825–35.979 | 1.362× | 1.378× | 1.340× |
| 423 | Uncapped | 0 | start | 47.205–48.992 | 37.117–38.948 | 1.266× | 1.320× | 1.292× |
| 423 | Uncapped | 0 | offset | 47.555–48.382 | 36.689–37.705 | 1.285× | 1.310× | 1.296× |
| 423 | Uncapped | 1 | start | 47.618–49.050 | 35.738–38.389 | 1.269× | 1.269× | 1.334× |
| 423 | Uncapped | 1 | offset | 46.874–48.131 | 36.325–37.609 | 1.292× | 1.300× | 1.289× |
| 435 | Uncapped | 0 | start | 48.709–49.184 | 36.317–37.270 | 1.348× | 1.316× | 1.344× |
| 435 | Uncapped | 0 | offset | 48.099–49.045 | 36.023–37.391 | 1.320× | 1.299× | 1.321× |
| 435 | Uncapped | 1 | start | 48.520–49.398 | 37.166–37.832 | 1.326× | 1.280× | 1.279× |
| 435 | Uncapped | 1 | offset | 47.889–49.603 | 36.578–38.504 | 1.326× | 1.255× | 1.292× |
| 399 | 12,378 bytes | 0 | start | 47.271–48.545 | 32.928–34.638 | 1.371× | 1.433× | 1.450× |
| 399 | 12,378 bytes | 0 | offset | 47.906–48.801 | 33.107–34.082 | 1.389× | 1.439× | 1.424× |
| 399 | 12,378 bytes | 1 | start | 47.389–49.745 | 33.506–35.295 | 1.407× | 1.393× | 1.451× |
| 399 | 12,378 bytes | 1 | offset | 47.784–48.982 | 33.083–34.689 | 1.389× | 1.450× | 1.469× |
| 401 | 12,378 bytes | 0 | start | 48.983–49.313 | 33.526–34.579 | 1.408× | 1.443× | 1.437× |
| 401 | 12,378 bytes | 0 | offset | 48.299–49.297 | 34.128–34.488 | 1.413× | 1.447× | 1.424× |
| 401 | 12,378 bytes | 1 | start | 47.804–49.880 | 33.447–34.952 | 1.392× | 1.461× | 1.435× |
| 401 | 12,378 bytes | 1 | offset | 48.161–49.855 | 33.358–34.095 | 1.407× | 1.433× | 1.409× |
| 423 | 12,378 bytes | 0 | start | 48.908–50.771 | 35.281–36.260 | 1.395× | 1.376× | 1.433× |
| 423 | 12,378 bytes | 0 | offset | 49.875–50.870 | 35.012–36.144 | 1.369× | 1.419× | 1.426× |
| 423 | 12,378 bytes | 1 | start | 49.317–49.899 | 35.428–36.671 | 1.354× | 1.389× | 1.445× |
| 423 | 12,378 bytes | 1 | offset | 49.417–50.853 | 35.370–35.774 | 1.380× | 1.444× | 1.410× |
| 435 | 12,378 bytes | 0 | start | 49.844–50.948 | 34.269–35.926 | 1.442× | 1.427× | 1.432× |
| 435 | 12,378 bytes | 0 | offset | 49.324–50.929 | 34.434–35.358 | 1.395× | 1.418× | 1.415× |
| 435 | 12,378 bytes | 1 | start | 50.650–51.299 | 34.101–36.223 | 1.426× | 1.404× | 1.401× |
| 435 | 12,378 bytes | 1 | offset | 50.233–50.909 | 34.626–36.425 | 1.425× | 1.394× | 1.382× |
| 399 | 18,558 bytes | 0 | start | 48.557–49.019 | 34.489–34.902 | 1.415× | 1.449× | 1.452× |
| 399 | 18,558 bytes | 0 | offset | 48.794–49.263 | 34.311–34.947 | 1.412× | 1.426× | 1.407× |
| 399 | 18,558 bytes | 1 | start | 48.826–49.141 | 34.502–34.951 | 1.432× | 1.417× | 1.433× |
| 399 | 18,558 bytes | 1 | offset | 48.235–50.068 | 33.929–35.066 | 1.449× | 1.446× | 1.433× |
| 401 | 18,558 bytes | 0 | start | 47.804–49.144 | 33.138–35.932 | 1.370× | 1.442× | 1.436× |
| 401 | 18,558 bytes | 0 | offset | 49.114–49.633 | 34.126–34.649 | 1.446× | 1.419× | 1.445× |
| 401 | 18,558 bytes | 1 | start | 48.106–48.840 | 33.472–34.814 | 1.405× | 1.447× | 1.448× |
| 401 | 18,558 bytes | 1 | offset | 48.106–49.391 | 33.570–35.880 | 1.382× | 1.432× | 1.435× |
| 423 | 18,558 bytes | 0 | start | 49.815–50.376 | 35.724–36.990 | 1.355× | 1.378× | 1.403× |
| 423 | 18,558 bytes | 0 | offset | 49.408–50.263 | 35.041–36.874 | 1.384× | 1.356× | 1.408× |
| 423 | 18,558 bytes | 1 | start | 49.453–50.564 | 35.060–36.666 | 1.384× | 1.398× | 1.410× |
| 423 | 18,558 bytes | 1 | offset | 49.997–51.052 | 34.448–36.477 | 1.406× | 1.357× | 1.418× |
| 435 | 18,558 bytes | 0 | start | 49.905–50.785 | 35.371–36.361 | 1.423× | 1.358× | 1.443× |
| 435 | 18,558 bytes | 0 | offset | 50.065–51.714 | 35.040–36.412 | 1.468× | 1.382× | 1.421× |
| 435 | 18,558 bytes | 1 | start | 49.943–51.653 | 35.470–36.486 | 1.459× | 1.428× | 1.402× |
| 435 | 18,558 bytes | 1 | offset | 49.895–51.513 | 35.776–36.269 | 1.423× | 1.385× | 1.391× |

All 144 target cells reached **1.255–1.469×** pooled throughput. The lowest pooled control was 0.9623×. The 144 PR #221 target cells pooled to 0.990–1.072×. The lowest individual control median was 0.666×. Of 47,511 individual control medians, 1,062 fell below 0.95×. The minimum came from pass e, uncapped, `agreedrivalmatchmiss257-all-leading-periods-offset` at 61 bits. That cell pooled to 1.0078×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #221 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2199 | 0.962× | `share160257-all-leading-periods-start`, 61 bits |
| 12,378 bytes | 1980 | 0.968× | `fittinglatermatchmiss257-all-leading-periods-start`, 61 bits |
| 18,558 bytes | 1980 | 0.967× | `twelve263-all-leading-periods-offset`, 63 bits |

### Supplemental uncapped evidence

With the original seven uncapped passes, 47 of 48 targets reached 1.25×. The 61-bit, 423-row fixture with template 1 first and the offset reference changes pooled to 1.2405×, with timing rounding bounding it to 1.24047–1.24054×. All 2,199 uncapped prior controls cleared 0.95× in that pool. The supplemental uncapped pool adds two predeclared complete passes and retains the original 21 observations per cell. The same 61-bit cell pools to 1.2920× with all 27 paired observations. The capped pools use the seven original passes.

The rounding lower bounds across the final pooled cells are 1.255450× for targets and 0.962286× for prior controls. Timing applies to these synthetic record sizes, fields, and read caps. Individual pass estimates exhibit more variation than the pooled values.

The complete current-source UBSan integration checks passed. The main suite finished the 61-bit grid before transitioning to 62 bits. The independent 62- and 63-bit runs completed the same checks and workload grids at their respective widths.

## Next checkpoint

Test the short-stride exemption at 255 and 256 where a corroborated stride has an incomplete second copy. First verify independent valid fixtures with a sole fitting long overlap. Pair them with controls whose complete aligned seed meets the four-difference budget at the record-length boundary.
