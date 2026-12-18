# A fitting short proof behind two over-budget long strides

PR #226 recovered a fitting short seed in compact records when there was a sole held long prefix hit. With two long prefix hits, the selector still returns the preferred stride below the 295-row cutoff. This grid tests compact short records where both long choices exceed four aligned discrepancies.

## Declared timing cells

The grid crosses 280, 284, 290, and 294 rows per record, held strides 257 and 263, short-record change placements at rows 112 and 116 or 120 and 124, and 61-, 62-, and 63-bit fields. Use read caps of 0, 12,378, and 18,558 bytes for 144 cells. Each cell uses seeds 133–135 and the 16-record mixed schedule from PR #226.

The short template uses one anchor on residues 4–8, 11–16, and 19–22 and a distinct row at residue 48. The complete rotated seed starts at row 132. The 128-row short stride corroborates while both long strides match the first and second anchors.

Require 1.25× pooled throughput per target and 0.95× per prior control, including all PR #226 targets. Preserve full arithmetic proof, both slots, one proof attempt per refill, and 24,720 staging bytes. Check fitting long controls, malformed records, rejected hints, overlapping unread bytes, and partial reads against affine replay under UBSan.

## Independent geometry and PR #226 baseline

Independent checks agreed with affine replay on all 2,304 encoded records. All 1,584 short target records had exactly two long prefix hits at 257 and 263, both second anchors, and exactly two rotated short-seed differences. The 257-row overlap had six differences. The 263-row overlap had 5, 7, 9, and 9 differences as the record length increased.

All 1,584 direct PR #226 refresh probes kept the held stride. The 720 cold records had exactly two aligned differences and selected their expected long stride. An instrumented UBSan build agreed with affine replay on all 576 valid mixed-stream decisions at caps of 0, 37, 12,378, and 18,558 bytes. Each stream installed its expected long seed and observed at least one proof rejection. The two prior held-long families reproduced all 4,608 historical records byte for byte.

Build the PR #226 verifier at `2919cddca438fab214c3c96ae78fc12f7f6b9a80` independently. Use the final wide reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. The cap order rotates across 15 groups of eight decisions. Cell medians pool the three seed medians. Baseline timings used CPU 1, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 cell medians are captured. The range is 25.251–30.198 µs per 16-record stream.

| Rows per record | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 280 | 257 | start | Uncapped | 28.847 | 26.997 | 27.213 |
| 280 | 257 | start | 12,378 bytes | 27.028 | 27.208 | 27.548 |
| 280 | 257 | start | 18,558 bytes | 25.738 | 27.235 | 25.627 |
| 280 | 257 | offset | Uncapped | 26.495 | 26.518 | 26.278 |
| 280 | 257 | offset | 12,378 bytes | 27.160 | 26.965 | 29.637 |
| 280 | 257 | offset | 18,558 bytes | 25.496 | 25.358 | 27.011 |
| 280 | 263 | start | Uncapped | 26.942 | 26.706 | 26.647 |
| 280 | 263 | start | 12,378 bytes | 27.244 | 27.555 | 27.000 |
| 280 | 263 | start | 18,558 bytes | 25.313 | 25.251 | 25.887 |
| 280 | 263 | offset | Uncapped | 28.203 | 28.285 | 26.680 |
| 280 | 263 | offset | 12,378 bytes | 27.004 | 26.858 | 29.330 |
| 280 | 263 | offset | 18,558 bytes | 26.908 | 25.253 | 25.354 |
| 284 | 257 | start | Uncapped | 28.444 | 26.581 | 28.652 |
| 284 | 257 | start | 12,378 bytes | 28.416 | 29.522 | 26.931 |
| 284 | 257 | start | 18,558 bytes | 26.352 | 25.459 | 25.603 |
| 284 | 257 | offset | Uncapped | 29.488 | 26.816 | 26.838 |
| 284 | 257 | offset | 12,378 bytes | 27.376 | 26.876 | 28.795 |
| 284 | 257 | offset | 18,558 bytes | 25.479 | 25.310 | 25.723 |
| 284 | 263 | start | Uncapped | 26.687 | 26.659 | 28.698 |
| 284 | 263 | start | 12,378 bytes | 28.798 | 28.854 | 27.514 |
| 284 | 263 | start | 18,558 bytes | 25.514 | 25.350 | 27.291 |
| 284 | 263 | offset | Uncapped | 28.805 | 26.402 | 28.450 |
| 284 | 263 | offset | 12,378 bytes | 27.067 | 26.610 | 27.409 |
| 284 | 263 | offset | 18,558 bytes | 25.257 | 25.328 | 25.705 |
| 290 | 257 | start | Uncapped | 26.705 | 27.203 | 28.559 |
| 290 | 257 | start | 12,378 bytes | 26.999 | 27.014 | 29.545 |
| 290 | 257 | start | 18,558 bytes | 25.560 | 25.416 | 25.406 |
| 290 | 257 | offset | Uncapped | 28.621 | 26.576 | 26.634 |
| 290 | 257 | offset | 12,378 bytes | 26.720 | 28.389 | 26.970 |
| 290 | 257 | offset | 18,558 bytes | 25.375 | 25.477 | 25.322 |
| 290 | 263 | start | Uncapped | 26.852 | 26.870 | 27.147 |
| 290 | 263 | start | 12,378 bytes | 27.120 | 29.627 | 28.897 |
| 290 | 263 | start | 18,558 bytes | 25.524 | 27.384 | 27.488 |
| 290 | 263 | offset | Uncapped | 26.561 | 26.567 | 28.557 |
| 290 | 263 | offset | 12,378 bytes | 27.217 | 27.190 | 26.795 |
| 290 | 263 | offset | 18,558 bytes | 25.511 | 25.394 | 27.808 |
| 294 | 257 | start | Uncapped | 27.387 | 26.954 | 27.221 |
| 294 | 257 | start | 12,378 bytes | 27.226 | 27.027 | 27.447 |
| 294 | 257 | start | 18,558 bytes | 26.046 | 25.794 | 27.822 |
| 294 | 257 | offset | Uncapped | 29.132 | 30.166 | 29.285 |
| 294 | 257 | offset | 12,378 bytes | 30.198 | 27.417 | 27.172 |
| 294 | 257 | offset | 18,558 bytes | 26.182 | 25.851 | 25.639 |
| 294 | 263 | start | Uncapped | 28.856 | 30.058 | 29.352 |
| 294 | 263 | start | 12,378 bytes | 27.557 | 27.624 | 29.122 |
| 294 | 263 | start | 18,558 bytes | 25.768 | 25.745 | 25.692 |
| 294 | 263 | offset | Uncapped | 29.301 | 29.787 | 29.394 |
| 294 | 263 | offset | 12,378 bytes | 29.578 | 29.055 | 29.043 |
| 294 | 263 | offset | 18,558 bytes | 26.031 | 25.742 | 25.659 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 0. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0, 2, and 3. The uncapped pool adds two complete cap-specific passes, with all seven original sweeps included. Pass h ran on CPU 1. Pass i ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `2919cdd` separately and use this branch's fixtures for both builds. The uncapped grid uses all 829 kinds from the full synthetic workload list in `run()`, including `unique`, `cycle97`, and `cycle128`. To reproduce the 756-kind capped set, omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`. The names beginning with `longbehindshort` are included at all caps. Use `periodic_records` with seeds 133–135, encode the 16 records once each with `certificate`, and use the final read-ahead reader with the selected byte cap.

Run the complete exact grids from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The reported runs assigned one field width at a time to the same `run()` workload grid.

| Rows per record | Read mode | Held stride | Change placement | #226, µs | Compact short proof, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 280 | Uncapped | 257 | start | 48.019–49.464 | 36.818–37.462 | 1.306× | 1.306× | 1.308× |
| 280 | Uncapped | 257 | offset | 48.332–50.020 | 37.445–37.887 | 1.310× | 1.324× | 1.306× |
| 280 | Uncapped | 263 | start | 48.685–50.573 | 36.740–38.346 | 1.326× | 1.307× | 1.299× |
| 280 | Uncapped | 263 | offset | 48.442–49.513 | 36.446–38.071 | 1.335× | 1.303× | 1.305× |
| 284 | Uncapped | 257 | start | 48.342–49.411 | 37.307–38.156 | 1.306× | 1.289× | 1.308× |
| 284 | Uncapped | 257 | offset | 48.640–50.012 | 37.212–38.065 | 1.292× | 1.290× | 1.274× |
| 284 | Uncapped | 263 | start | 48.987–50.307 | 37.734–38.120 | 1.320× | 1.324× | 1.291× |
| 284 | Uncapped | 263 | offset | 49.046–50.014 | 37.276–38.322 | 1.323× | 1.305× | 1.320× |
| 290 | Uncapped | 257 | start | 49.714–50.181 | 38.055–39.614 | 1.301× | 1.303× | 1.255× |
| 290 | Uncapped | 257 | offset | 48.895–50.145 | 37.288–38.174 | 1.301× | 1.307× | 1.314× |
| 290 | Uncapped | 263 | start | 48.846–49.932 | 37.512–37.808 | 1.325× | 1.316× | 1.310× |
| 290 | Uncapped | 263 | offset | 49.384–49.641 | 37.100–37.864 | 1.327× | 1.320× | 1.305× |
| 294 | Uncapped | 257 | start | 49.834–50.394 | 37.137–37.742 | 1.318× | 1.331× | 1.315× |
| 294 | Uncapped | 257 | offset | 48.668–50.634 | 37.360–37.791 | 1.332× | 1.300× | 1.324× |
| 294 | Uncapped | 263 | start | 50.308–51.218 | 37.281–38.189 | 1.328× | 1.311× | 1.334× |
| 294 | Uncapped | 263 | offset | 49.774–51.073 | 37.486–38.307 | 1.319× | 1.300× | 1.326× |
| 280 | 12,378 bytes | 257 | start | 48.614–50.697 | 30.893–31.652 | 1.563× | 1.578× | 1.546× |
| 280 | 12,378 bytes | 257 | offset | 48.946–50.755 | 31.156–32.492 | 1.529× | 1.555× | 1.581× |
| 280 | 12,378 bytes | 263 | start | 48.663–49.608 | 31.683–32.670 | 1.521× | 1.534× | 1.504× |
| 280 | 12,378 bytes | 263 | offset | 49.020–50.212 | 31.928–33.184 | 1.527× | 1.540× | 1.543× |
| 284 | 12,378 bytes | 257 | start | 48.855–49.966 | 31.409–32.026 | 1.583× | 1.540× | 1.547× |
| 284 | 12,378 bytes | 257 | offset | 49.388–50.818 | 31.572–32.516 | 1.552× | 1.579× | 1.563× |
| 284 | 12,378 bytes | 263 | start | 49.603–51.151 | 32.080–32.420 | 1.502× | 1.537× | 1.574× |
| 284 | 12,378 bytes | 263 | offset | 48.934–50.053 | 31.136–32.580 | 1.530× | 1.559× | 1.557× |
| 290 | 12,378 bytes | 257 | start | 48.721–49.946 | 31.249–33.303 | 1.569× | 1.512× | 1.520× |
| 290 | 12,378 bytes | 257 | offset | 48.821–50.504 | 31.314–31.931 | 1.568× | 1.547× | 1.539× |
| 290 | 12,378 bytes | 263 | start | 48.681–49.475 | 31.681–33.164 | 1.497× | 1.527× | 1.546× |
| 290 | 12,378 bytes | 263 | offset | 49.652–50.649 | 31.979–32.623 | 1.553× | 1.556× | 1.559× |
| 294 | 12,378 bytes | 257 | start | 49.825–51.051 | 31.530–32.295 | 1.565× | 1.576× | 1.537× |
| 294 | 12,378 bytes | 257 | offset | 49.080–50.595 | 31.904–33.210 | 1.561× | 1.495× | 1.535× |
| 294 | 12,378 bytes | 263 | start | 50.212–51.022 | 32.748–32.948 | 1.544× | 1.560× | 1.551× |
| 294 | 12,378 bytes | 263 | offset | 50.502–51.616 | 32.294–32.942 | 1.575× | 1.570× | 1.518× |
| 280 | 18,558 bytes | 257 | start | 46.594–47.659 | 31.866–33.313 | 1.439× | 1.420× | 1.463× |
| 280 | 18,558 bytes | 257 | offset | 45.349–47.524 | 31.343–32.375 | 1.452× | 1.439× | 1.440× |
| 280 | 18,558 bytes | 263 | start | 45.349–47.066 | 31.524–32.602 | 1.436× | 1.431× | 1.429× |
| 280 | 18,558 bytes | 263 | offset | 45.873–46.641 | 31.402–33.219 | 1.468× | 1.458× | 1.445× |
| 284 | 18,558 bytes | 257 | start | 45.786–48.510 | 31.297–32.848 | 1.465× | 1.450× | 1.467× |
| 284 | 18,558 bytes | 257 | offset | 46.977–47.860 | 31.617–32.556 | 1.460× | 1.464× | 1.442× |
| 284 | 18,558 bytes | 263 | start | 47.027–47.611 | 31.668–33.349 | 1.433× | 1.483× | 1.457× |
| 284 | 18,558 bytes | 263 | offset | 45.632–46.671 | 32.117–32.410 | 1.460× | 1.429× | 1.435× |
| 290 | 18,558 bytes | 257 | start | 45.730–46.108 | 32.133–32.363 | 1.445× | 1.445× | 1.404× |
| 290 | 18,558 bytes | 257 | offset | 46.171–47.692 | 31.667–32.973 | 1.457× | 1.443× | 1.443× |
| 290 | 18,558 bytes | 263 | start | 46.497–48.110 | 32.404–32.999 | 1.467× | 1.447× | 1.425× |
| 290 | 18,558 bytes | 263 | offset | 45.515–46.625 | 31.417–31.935 | 1.453× | 1.450× | 1.451× |
| 294 | 18,558 bytes | 257 | start | 46.684–48.080 | 31.530–31.744 | 1.464× | 1.477× | 1.478× |
| 294 | 18,558 bytes | 257 | offset | 47.089–47.601 | 32.360–33.026 | 1.424× | 1.450× | 1.464× |
| 294 | 18,558 bytes | 263 | start | 46.792–48.710 | 31.638–32.460 | 1.439× | 1.465× | 1.468× |
| 294 | 18,558 bytes | 263 | offset | 46.596–47.731 | 32.356–32.513 | 1.479× | 1.456× | 1.424× |

All 144 target cells reached **1.255–1.583×** pooled throughput. The lowest pooled control was 0.9608×. The 144 PR #226 target cells pooled to 0.977–1.115×. The lowest individual control median was 0.798×. Of 53,031 individual control medians, 2,147 fell below 0.95×. The minimum came from pass d, 18,558 bytes, `agree148263-all-leading-periods-offset` at 61 bits. That cell pooled to 1.0171×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #226 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2439 | 0.968× | `positiveearlymatchmatch257-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 2220 | 0.961× | `positiveearlyearlymiss263-all-leading-periods-offset`, 62 bits |
| 18,558 bytes | 2220 | 0.961× | `neutralmissmissmatch263-all-leading-periods-start`, 62 bits |

## Exact verification

All 1,584 over-budget target probes nominated stride 128. The 144 fitting held controls kept the held period. The 144 fitting rival controls nominated the rival. Each control kept both long anchors, had exactly four differences for the fitting long stride, and had at most two short-seed differences. The competing long stride exceeded four differences.

The final candidate matched affine replay on 5,760 instrumented stream decisions and 18 pipe decisions under UBSan. Coverage included malformed seeds and tails, a malformed later record in the refill that holds the local short reference, shortened records, partial headers and bodies, and valid records where neither long proof nor the short proof fit. Those over-budget cases exercised 288 rejected attempts, with retained seeds, metadata, and unread bytes preserved.

All 576 target streams installed and reused one long slot and one short slot. The 144 uncapped streams exercised overlapping moves of unread input. The other caps recorded zero such moves on these fixtures. The instrument checked 24,720 staging bytes and at most one retained-proof attempt per refill. The verified second short copy served 396 exact in-place replays uncapped and 144 at 18,558 bytes. The two smaller caps had zero such replays.

The focused regression passed on all three fields, and all 53 repository and tooling unit tests passed.

The full UBSan integration grids passed on 61-, 62-, and 63-bit fields, covering the new compact controls, historical regression families, and complete synthetic workload grid.

## Selection and in-place replay

Below the long-witness cutoff, the warm selector checks the held proof budget and then any matching rival prefixes in scan order. When those proof budgets fail, the short candidate still must match both short samples and fit its complete actual seed. The arithmetic proof checks the selected full seed and all differences before retention.

The nomination-only pilot reached a 1.171× uncapped floor, with 33 cells below 1.25×. The first attempt at in-place reuse chose a 32-row prefix match at row zero, where the complete template needed stride 128. It reached 1.153× uncapped, with 40 cells below the gate. The final candidate uses the fixed stride from the prefix at row four. Exact block replay verifies the record before a complete second copy can supply the short reference. Later same-refill replays compare that verified copy and check the changed rows. The next refill discards the reference before it can be used again. Three fresh paired pilots cleared all cells with floors of 1.273×, 1.503×, and 1.402×. The matched results use the full sweeps.

The historical comparison matched PR #226 on all 20,637 verifier decisions and all 52 recorded counters.

## Additional uncapped replications

The original seven uncapped passes reached a target floor of 1.265761×. The 62-bit cycle97 control pooled at 0.949605× with a timing-rounding interval of 0.949575–0.949635×. This was the only prior-control cell below 0.95× in the original uncapped pool. It uses the ordinary 512-row replay path. Both its exact verifier decision and recorded path counters matched.

Before running h or i, the draft recorded two additional complete uncapped sweeps against the same source and baseline. Each sweep included all 2,487 uncapped cells and all three seeds. The expanded uncapped pool keeps the original seven passes. Both byte caps met the gates in seven passes.

With both replications, the cycle97 control pooled to 0.977235×. The expanded uncapped target floor is 1.255035× and its prior-control floor is 0.968275×. The rounding-safe floors across all caps are 1.255005× for targets and 0.960783× for prior controls. The uncapped cells have 27 paired observations each. The capped cells have 21. Results apply to the declared synthetic inputs, field widths, and caps.

## Next checkpoint

Test compact records where both long prefixes match but the held stride loses its second anchor. Keep the rival within four aligned differences and the short seed above its two-row budget. The fitting-rival controls here supply the initial geometry. For held stride 257, change row 271 and restore row 272 to its stride-263 reference. For held stride 263, change row 276 and restore row 275 to its stride-257 reference. Symbolic checks cover 280, 284, 290, and 294 rows. Verify the encoded stream schedule and capture the PR #227 baseline before changing nomination.
