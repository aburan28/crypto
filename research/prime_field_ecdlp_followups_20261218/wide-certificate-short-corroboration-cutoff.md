# A complete short proof below the long-overlap cutoff

PR #225 requires 295 rows before it checks a corroborated short proof. A 128-row rotated seed can fit in 260 rows, and the held long anchors can both match on shorter records. These fixtures test the sole-held branch where its aligned proof exceeds the four-row budget.

## Declared timing cells

The grid crosses 280, 284, 290, and 294 rows, held strides 257 and 263, two placements for changes within the first short copy, and field widths of 61, 62, and 63 bits. The three read caps are 0, 12,378, and 18,558 bytes, giving 144 cells. Each cell uses seeds 133–135.

The 16-record streams use the mixed schedule from PR #225. They start with three cold long records, introduce short records at index 3, and return to long records at indices 8 and 13. The compact long records change rows at offsets zero and two in the second copy. At held stride 257, the short record moves the separator to residue 20. At held stride 263, residues 1–3 share a distinct value. The short-record changes remain at rows 112 and 116 or 120 and 124.

Require a 1.25× ratio in every pooled target cell and 0.95× in every pooled prior control, including all PR #225 targets. Preserve full arithmetic proof, both retained slots, one attempt per refill, and 24,720 staging bytes. Verify the fitting held-long control, malformed records, rejected hints, overlapping unread bytes, and partial reads.

## Independent geometry and PR #225 baseline

All 2,304 records passed independent geometry and affine replay. The short stride matched its prefix and two recurrence samples. Each full rotated short seed disagreed with exactly two rows. Each over-budget held stride was the sole matching long prefix and matched both held anchors. The held stride of 257 had six aligned disagreements throughout. At stride 263 the counts were 5, 7, 8, and 8 for the four sizes.

All 1,584 target refresh probes kept the over-budget held stride on PR #225. The 720 cold long records had two aligned discrepancies and selected the expected long stride. The instrumented baseline agreed with affine replay across 576 valid full-stream decisions at caps of 0, 37, 12,378, and 18,558 bytes. All 576 streams installed the held stride and rejected at least one later proof. Stride 128 was installed zero times. The PR #225 control fixtures reproduced all 2,304 prior records byte for byte.

Build the wide-field verifier and bindings independently at `2a354967b112fd3a3dea9fb55262a471f369c4a7`. Use the final reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's `compactheldbudget` fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotated cap order. The baseline ran on CPU 1 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 cell medians are captured. The range is 25.268–37.135 µs per 16-record stream.

| Rows per record | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 280 | 257 | start | Uncapped | 32.878 | 31.219 | 33.203 |
| 280 | 257 | start | 12,378 bytes | 28.854 | 31.550 | 31.782 |
| 280 | 257 | start | 18,558 bytes | 28.190 | 27.936 | 30.179 |
| 280 | 257 | offset | Uncapped | 33.737 | 32.007 | 33.792 |
| 280 | 257 | offset | 12,378 bytes | 30.704 | 28.555 | 32.989 |
| 280 | 257 | offset | 18,558 bytes | 30.528 | 28.041 | 28.012 |
| 280 | 263 | start | Uncapped | 29.409 | 30.650 | 30.198 |
| 280 | 263 | start | 12,378 bytes | 29.400 | 29.274 | 29.872 |
| 280 | 263 | start | 18,558 bytes | 28.737 | 27.142 | 26.800 |
| 280 | 263 | offset | Uncapped | 27.553 | 32.691 | 28.983 |
| 280 | 263 | offset | 12,378 bytes | 28.162 | 26.880 | 29.278 |
| 280 | 263 | offset | 18,558 bytes | 26.713 | 28.369 | 28.812 |
| 284 | 257 | start | Uncapped | 31.163 | 34.650 | 32.640 |
| 284 | 257 | start | 12,378 bytes | 28.913 | 28.397 | 32.457 |
| 284 | 257 | start | 18,558 bytes | 31.036 | 30.940 | 30.487 |
| 284 | 257 | offset | Uncapped | 31.923 | 29.647 | 29.699 |
| 284 | 257 | offset | 12,378 bytes | 29.047 | 31.085 | 30.314 |
| 284 | 257 | offset | 18,558 bytes | 33.567 | 28.296 | 28.216 |
| 284 | 263 | start | Uncapped | 29.383 | 31.489 | 29.555 |
| 284 | 263 | start | 12,378 bytes | 29.144 | 26.668 | 26.878 |
| 284 | 263 | start | 18,558 bytes | 26.049 | 28.451 | 25.937 |
| 284 | 263 | offset | Uncapped | 27.564 | 27.430 | 27.976 |
| 284 | 263 | offset | 12,378 bytes | 27.115 | 29.881 | 27.244 |
| 284 | 263 | offset | 18,558 bytes | 28.194 | 25.268 | 25.843 |
| 290 | 257 | start | Uncapped | 37.135 | 29.998 | 29.637 |
| 290 | 257 | start | 12,378 bytes | 30.325 | 29.466 | 29.012 |
| 290 | 257 | start | 18,558 bytes | 30.423 | 27.555 | 27.671 |
| 290 | 257 | offset | Uncapped | 31.543 | 31.615 | 31.924 |
| 290 | 257 | offset | 12,378 bytes | 30.606 | 29.237 | 31.986 |
| 290 | 257 | offset | 18,558 bytes | 31.649 | 28.760 | 28.337 |
| 290 | 263 | start | Uncapped | 31.139 | 30.982 | 29.557 |
| 290 | 263 | start | 12,378 bytes | 26.569 | 28.446 | 29.626 |
| 290 | 263 | start | 18,558 bytes | 26.101 | 25.850 | 25.701 |
| 290 | 263 | offset | Uncapped | 27.714 | 29.017 | 27.813 |
| 290 | 263 | offset | 12,378 bytes | 27.033 | 31.156 | 27.966 |
| 290 | 263 | offset | 18,558 bytes | 27.999 | 27.466 | 26.286 |
| 294 | 257 | start | Uncapped | 30.088 | 30.655 | 31.576 |
| 294 | 257 | start | 12,378 bytes | 31.807 | 28.971 | 31.108 |
| 294 | 257 | start | 18,558 bytes | 30.637 | 31.173 | 28.428 |
| 294 | 257 | offset | Uncapped | 33.656 | 30.282 | 32.296 |
| 294 | 257 | offset | 12,378 bytes | 33.364 | 30.778 | 32.262 |
| 294 | 257 | offset | 18,558 bytes | 28.749 | 28.110 | 31.363 |
| 294 | 263 | start | Uncapped | 27.744 | 31.073 | 29.025 |
| 294 | 263 | start | 12,378 bytes | 26.867 | 28.480 | 28.055 |
| 294 | 263 | start | 18,558 bytes | 25.741 | 28.720 | 27.420 |
| 294 | 263 | offset | Uncapped | 30.040 | 30.488 | 30.826 |
| 294 | 263 | offset | 12,378 bytes | 29.379 | 26.773 | 27.209 |
| 294 | 263 | offset | 18,558 bytes | 26.279 | 27.630 | 29.589 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 0. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0, 2, and 3. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `2a35496` separately and use this branch's fixtures for both builds. The uncapped grid uses all 813 kinds from the full synthetic workload list in `run()`, including `unique`, `cycle97`, and `cycle128`. To reproduce the 740-kind capped set, omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`. The names beginning with `longbehindshort` are included at all caps. Use `periodic_records` with seeds 133–135, encode the 16 records once each with `certificate`, and use the final read-ahead reader with the selected byte cap.

Run the complete exact grids from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The reported runs assigned one field width at a time to the same `run()` workload grid.

| Rows per record | Read mode | Held stride | Change placement | #225, µs | Compact short proof, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 280 | Uncapped | 257 | start | 52.526–55.928 | 38.476–39.661 | 1.417× | 1.389× | 1.367× |
| 280 | Uncapped | 257 | offset | 52.437–54.524 | 38.176–39.331 | 1.364× | 1.386× | 1.386× |
| 280 | Uncapped | 263 | start | 49.043–51.362 | 37.931–38.785 | 1.352× | 1.346× | 1.311× |
| 280 | Uncapped | 263 | offset | 48.630–52.151 | 36.498–38.358 | 1.359× | 1.311× | 1.329× |
| 284 | Uncapped | 257 | start | 53.257–55.994 | 38.321–41.094 | 1.375× | 1.393× | 1.407× |
| 284 | Uncapped | 257 | offset | 54.023–55.280 | 38.383–40.600 | 1.360× | 1.376× | 1.395× |
| 284 | Uncapped | 263 | start | 50.765–51.997 | 37.090–39.103 | 1.316× | 1.338× | 1.346× |
| 284 | Uncapped | 263 | offset | 49.505–51.421 | 37.430–38.080 | 1.338× | 1.351× | 1.319× |
| 290 | Uncapped | 257 | start | 53.721–55.778 | 39.391–40.479 | 1.392× | 1.385× | 1.329× |
| 290 | Uncapped | 257 | offset | 53.870–57.487 | 38.795–40.626 | 1.390× | 1.380× | 1.390× |
| 290 | Uncapped | 263 | start | 49.630–52.227 | 36.913–39.506 | 1.326× | 1.343× | 1.317× |
| 290 | Uncapped | 263 | offset | 50.023–52.320 | 36.971–38.012 | 1.347× | 1.346× | 1.354× |
| 294 | Uncapped | 257 | start | 54.694–56.521 | 38.556–40.241 | 1.412× | 1.432× | 1.397× |
| 294 | Uncapped | 257 | offset | 53.761–56.146 | 37.815–40.627 | 1.411× | 1.420× | 1.424× |
| 294 | Uncapped | 263 | start | 49.562–51.128 | 37.331–39.147 | 1.332× | 1.315× | 1.319× |
| 294 | Uncapped | 263 | offset | 50.446–51.279 | 36.692–39.078 | 1.355× | 1.316× | 1.368× |
| 280 | 12,378 bytes | 257 | start | 50.906–52.839 | 30.103–31.673 | 1.644× | 1.705× | 1.685× |
| 280 | 12,378 bytes | 257 | offset | 51.357–52.691 | 30.013–30.949 | 1.628× | 1.674× | 1.700× |
| 280 | 12,378 bytes | 263 | start | 48.253–49.334 | 30.688–31.494 | 1.571× | 1.555× | 1.543× |
| 280 | 12,378 bytes | 263 | offset | 47.981–48.795 | 30.487–30.823 | 1.593× | 1.553× | 1.563× |
| 284 | 12,378 bytes | 257 | start | 50.388–51.806 | 30.164–30.965 | 1.667× | 1.677× | 1.639× |
| 284 | 12,378 bytes | 257 | offset | 51.108–52.409 | 30.689–31.582 | 1.668× | 1.622× | 1.678× |
| 284 | 12,378 bytes | 263 | start | 47.869–49.423 | 30.524–31.435 | 1.531× | 1.573× | 1.548× |
| 284 | 12,378 bytes | 263 | offset | 47.384–48.578 | 30.092–30.747 | 1.553× | 1.577× | 1.585× |
| 290 | 12,378 bytes | 257 | start | 51.498–53.336 | 31.371–31.444 | 1.663× | 1.685× | 1.608× |
| 290 | 12,378 bytes | 257 | offset | 51.518–51.955 | 29.821–31.100 | 1.670× | 1.670× | 1.713× |
| 290 | 12,378 bytes | 263 | start | 47.994–49.103 | 30.152–31.563 | 1.573× | 1.596× | 1.550× |
| 290 | 12,378 bytes | 263 | offset | 47.520–49.414 | 30.592–31.527 | 1.556× | 1.561× | 1.558× |
| 294 | 12,378 bytes | 257 | start | 52.156–53.035 | 30.979–32.226 | 1.669× | 1.653× | 1.689× |
| 294 | 12,378 bytes | 257 | offset | 52.089–54.144 | 30.919–31.416 | 1.712× | 1.696× | 1.687× |
| 294 | 12,378 bytes | 263 | start | 47.827–48.386 | 30.633–31.168 | 1.555× | 1.559× | 1.532× |
| 294 | 12,378 bytes | 263 | offset | 48.784–49.684 | 31.134–31.463 | 1.553× | 1.569× | 1.529× |
| 280 | 18,558 bytes | 257 | start | 50.161–50.621 | 31.897–33.279 | 1.548× | 1.561× | 1.547× |
| 280 | 18,558 bytes | 257 | offset | 49.691–51.362 | 31.463–32.474 | 1.613× | 1.539× | 1.566× |
| 280 | 18,558 bytes | 263 | start | 45.495–46.258 | 30.660–30.731 | 1.490× | 1.483× | 1.479× |
| 280 | 18,558 bytes | 263 | offset | 45.777–47.570 | 30.975–31.128 | 1.485× | 1.502× | 1.502× |
| 284 | 18,558 bytes | 257 | start | 49.936–51.462 | 31.505–32.115 | 1.603× | 1.574× | 1.539× |
| 284 | 18,558 bytes | 257 | offset | 48.594–50.740 | 31.286–32.276 | 1.498× | 1.543× | 1.547× |
| 284 | 18,558 bytes | 263 | start | 45.810–46.914 | 30.701–31.303 | 1.475× | 1.486× | 1.466× |
| 284 | 18,558 bytes | 263 | offset | 45.377–46.519 | 31.010–31.601 | 1.494× | 1.453× | 1.479× |
| 290 | 18,558 bytes | 257 | start | 49.710–51.916 | 31.317–33.374 | 1.539× | 1.550× | 1.492× |
| 290 | 18,558 bytes | 257 | offset | 49.232–50.258 | 31.474–31.953 | 1.552× | 1.574× | 1.567× |
| 290 | 18,558 bytes | 263 | start | 46.364–46.450 | 30.933–31.967 | 1.474× | 1.472× | 1.445× |
| 290 | 18,558 bytes | 263 | offset | 46.228–46.787 | 31.171–31.984 | 1.481× | 1.446× | 1.461× |
| 294 | 18,558 bytes | 257 | start | 49.974–51.345 | 32.261–33.490 | 1.504× | 1.572× | 1.548× |
| 294 | 18,558 bytes | 257 | offset | 49.673–51.309 | 31.897–32.029 | 1.574× | 1.561× | 1.565× |
| 294 | 18,558 bytes | 263 | start | 45.708–46.537 | 31.079–32.142 | 1.437× | 1.450× | 1.440× |
| 294 | 18,558 bytes | 263 | offset | 45.475–47.588 | 30.995–31.387 | 1.463× | 1.482× | 1.481× |

All 144 target cells reached **1.311–1.713×** pooled throughput. The lowest pooled control was 0.9543×. The 144 PR #225 target cells pooled to 0.954–1.035×. The lowest individual control median was 0.699×. Of 47,145 individual control medians, 2,181 fell below 0.95×. The minimum came from pass b, 12,378 bytes, `scan148257-all-leading-periods-start` at 63 bits. That cell pooled to 0.9917×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #225 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2391 | 0.961× | `heldlongbudget343263-offset`, 61 bits |
| 12,378 bytes | 2172 | 0.956× | `extramiss263-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 2172 | 0.954× | `heldlongbudget317263-start`, 62 bits |

## Exact verification

The final instrumented candidate selected stride 128 on all 1,584 direct target probes. Each of the 144 fitting held-long controls kept its long nomination at exactly four aligned differences, with zero or one short-seed differences. All 4,608 targeted stream decisions and 18 pipe decisions agreed with affine replay under UBSan. The deliberately over-budget controls exercised 288 proof rejections. Rejected attempts preserved the retained metadata, seeds, and unread bytes.

All 576 target streams installed and reused the verified short and long slots. Instrumentation checked one proof attempt at most per refill and 24,720 staging bytes. Each uncapped target exercised an overlapping unread move. The other caps recorded zero overlapping moves on these fixtures. The focused regression passed at each field width, along with all 53 repository and tooling unit tests.

The complete UBSan integration grids passed at 61, 62, and 63 bits. They cover the compact proof regressions, historical families, and each declared synthetic workload kind.

## Selection and replay

The sole-held branch requires enough rows for both long anchors. Even for a held stride of 257, the minimum row count is 273, leaving ten rows of overlap with stride 263. The short windows start at half the overlap and four rows from its end. Both fit before adding any supported short stride. The proof still checks the complete actual seed, and a fitting held long proof takes priority.

The nomination-only pilot fell to 1.174× in the uncapped pool, with 11 cells below 1.25×. Broadening repeated-row verification alone gave an uncapped minimum of 1.148×, with 23 cells below the threshold in the longer pilot. The final candidate uses exact in-place block replay for compact fixed-stride records when the refill has used its proof attempt and a single long seed is retained. These records can use a run following one distinct leading row. Three final paired pilots cleared all targets, with minimum ratios of 1.293×, 1.482×, and 1.391×. Full passes determine the matched results.

The final candidate and PR #225 agreed on all 20,205 historical verifier decisions and all 52 counters. The rounding-safe floors are 1.310666× for targets and 0.954303× for prior controls. All cells use 21 paired observations from seven full passes. These measurements apply to the declared synthetic inputs, field widths, and caps.

## Next checkpoint

Test a compact short proof when the long prefix has a second match. Use 280, 284, 290, and 294 rows with held strides 257 and 263. A symbolic short seed with a shared value at residues 4–8, 11–16, and 19–22 gives exactly two matching long prefixes and keeps both second anchors. A distinct row at residue 48 and two first-copy changes keep the short seed proof geometry fixed. The long mismatch counts are six for 257 and 5, 7, 9, and 9 for 263. Confirm the encoded geometry and PR #226 baseline before changing rival nomination.
