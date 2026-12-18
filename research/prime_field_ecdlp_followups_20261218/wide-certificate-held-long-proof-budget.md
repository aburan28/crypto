# A fitting short proof behind an over-budget held stride

PR #224 checks the short seed when two long periods corroborate. In its sole-held branch, the selector uses the retained long stride if two anchors match and the prefix scan finds no rival. These synthetic streams test whether that choice can exceed the four-row budget while a corroborated short proof fits.

## Declared timing cells

The grid crosses 317, 329, 343, and 359 rows per record, held long strides of 257 and 263, two placements for the short-record changes, and field widths of 61, 62, and 63 bits. Use uncapped reads and caps of 12,378 and 18,558 bytes. This gives 144 timing cells. Each cell measures seeds 133–135.

Each stream starts with three long records. Short records begin at index 3, with long records returning at indices 8 and 13. The long template uses distinct ordinary rows and two changes past the first copy. The short template repeats at stride 128. At held stride 257, the short template uses separate anchor runs at rows 4–8 and 12–16. At held stride 263, it uses a shared anchor at rows 4–7, 11–14, and 19–21. Both shapes have a distinct row at residue 48. Zero-based short-record changes occur at rows 112 and 116 or at rows 120 and 124.

Require a 1.25× pooled ratio in every target cell and a 0.95× ratio in every prior control, including the PR #224 targets. Keep full arithmetic proof, both retained slots, one attempt per refill, and 24,720 staging bytes. Verify a fitting held-long control and compare malformed records, rejected hints, overlapping unread bytes, and partial reads against affine replay under UBSan.

## Independent geometry and PR #224 baseline

All 2,304 encoded records passed independent geometry and affine replay. In the 1,584 short records, the fixed stride scan found 128, the short prefix and both corroboration windows matched, and the complete rotated seed disagreed with exactly two rows. The held stride was the sole matching long prefix and both held anchors matched. The second overlap copy disagreed with the first at six rows for stride 257 and seven for stride 263. All 1,584 direct baseline refresh probes returned the held long stride. The 720 long records had two aligned discrepancies and selected the expected long stride in cold probes.

The instrumented PR #224 UBSan reader agreed with affine replay on 576 valid stream decisions, including a 37-byte partial-read cap. Every stream installed its held long seed. Across 144 streams per cap, the baseline rejected 432 proofs uncapped, 684 at 12,378 bytes, and 432 at 18,558 bytes. Period 128 was installed zero times. Instrumentation counted 144 overlapping unread moves in the uncapped set.

Build the PR #224 verifier at `6b7532d477a6e4a238cadb1d3cfd993426857184` separately. Use the final reader returned by `compile_checks` with wide fields, reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode the fixture kinds beginning with `heldlongbudget` from this branch. The cell medians pool seed medians across 15 groups of eight decisions with rotated cap order. Timing used CPU 1 on an Intel Xeon Platinum 8573C with GCC 14.2.0 and Python 3.12.14. Use fresh paired measurements for the candidate gate.

All 144 cell medians are captured. The range is 27.825–38.921 µs per 16-record stream.

| Rows per record | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 317 | 257 | start | Uncapped | 31.288 | 34.592 | 32.180 |
| 317 | 257 | start | 12,378 bytes | 31.240 | 37.647 | 30.541 |
| 317 | 257 | start | 18,558 bytes | 28.017 | 30.120 | 27.825 |
| 317 | 257 | offset | Uncapped | 32.550 | 33.101 | 31.023 |
| 317 | 257 | offset | 12,378 bytes | 28.329 | 31.386 | 30.611 |
| 317 | 257 | offset | 18,558 bytes | 28.034 | 29.026 | 30.048 |
| 317 | 263 | start | Uncapped | 31.243 | 35.832 | 33.088 |
| 317 | 263 | start | 12,378 bytes | 30.868 | 31.987 | 29.698 |
| 317 | 263 | start | 18,558 bytes | 29.646 | 31.052 | 29.541 |
| 317 | 263 | offset | Uncapped | 36.286 | 31.381 | 32.922 |
| 317 | 263 | offset | 12,378 bytes | 32.017 | 32.076 | 30.998 |
| 317 | 263 | offset | 18,558 bytes | 30.955 | 29.763 | 28.005 |
| 329 | 257 | start | Uncapped | 34.239 | 36.370 | 34.414 |
| 329 | 257 | start | 12,378 bytes | 32.548 | 32.250 | 31.040 |
| 329 | 257 | start | 18,558 bytes | 29.749 | 31.691 | 29.117 |
| 329 | 257 | offset | Uncapped | 31.454 | 31.652 | 34.280 |
| 329 | 257 | offset | 12,378 bytes | 30.598 | 30.479 | 32.382 |
| 329 | 257 | offset | 18,558 bytes | 28.316 | 28.703 | 30.369 |
| 329 | 263 | start | Uncapped | 32.305 | 32.061 | 33.844 |
| 329 | 263 | start | 12,378 bytes | 30.968 | 33.358 | 32.850 |
| 329 | 263 | start | 18,558 bytes | 31.863 | 28.384 | 28.596 |
| 329 | 263 | offset | Uncapped | 34.278 | 33.821 | 35.046 |
| 329 | 263 | offset | 12,378 bytes | 31.262 | 31.604 | 32.442 |
| 329 | 263 | offset | 18,558 bytes | 28.273 | 30.787 | 28.726 |
| 343 | 257 | start | Uncapped | 32.107 | 35.502 | 33.901 |
| 343 | 257 | start | 12,378 bytes | 31.316 | 35.732 | 31.022 |
| 343 | 257 | start | 18,558 bytes | 28.739 | 30.233 | 29.809 |
| 343 | 257 | offset | Uncapped | 34.831 | 35.923 | 33.260 |
| 343 | 257 | offset | 12,378 bytes | 33.562 | 30.877 | 30.517 |
| 343 | 257 | offset | 18,558 bytes | 31.562 | 28.473 | 28.550 |
| 343 | 263 | start | Uncapped | 34.711 | 32.566 | 33.851 |
| 343 | 263 | start | 12,378 bytes | 31.763 | 31.783 | 31.712 |
| 343 | 263 | start | 18,558 bytes | 28.892 | 28.880 | 28.797 |
| 343 | 263 | offset | Uncapped | 34.542 | 32.211 | 32.369 |
| 343 | 263 | offset | 12,378 bytes | 33.861 | 33.217 | 33.377 |
| 343 | 263 | offset | 18,558 bytes | 28.888 | 31.404 | 30.980 |
| 359 | 257 | start | Uncapped | 34.508 | 34.141 | 34.927 |
| 359 | 257 | start | 12,378 bytes | 33.126 | 31.438 | 32.235 |
| 359 | 257 | start | 18,558 bytes | 30.319 | 28.850 | 30.862 |
| 359 | 257 | offset | Uncapped | 34.740 | 33.840 | 34.504 |
| 359 | 257 | offset | 12,378 bytes | 31.236 | 33.920 | 33.298 |
| 359 | 257 | offset | 18,558 bytes | 30.575 | 28.422 | 30.666 |
| 359 | 263 | start | Uncapped | 35.542 | 34.916 | 33.977 |
| 359 | 263 | start | 12,378 bytes | 32.896 | 38.752 | 31.685 |
| 359 | 263 | start | 18,558 bytes | 29.067 | 30.787 | 29.186 |
| 359 | 263 | offset | Uncapped | 33.626 | 38.921 | 35.342 |
| 359 | 263 | offset | 12,378 bytes | 33.654 | 35.440 | 34.432 |
| 359 | 263 | offset | 18,558 bytes | 30.724 | 32.016 | 29.074 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 0. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0, 2, and 3. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `6b7532d` separately and use this branch's fixtures for both builds. The uncapped grid uses all 797 kinds from the full synthetic workload list in `run()`, including `unique`, `cycle97`, and `cycle128`. To reproduce the 724-kind capped set, omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`. The names beginning with `longbehindshort` are included at all caps. Use `periodic_records` with seeds 133–135, encode the 16 records once each with `certificate`, and use the final read-ahead reader with the selected byte cap.

Run the complete exact grids from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The reported runs assigned one field width at a time to the same `run()` workload grid.

| Rows per record | Read mode | Held stride | Change placement | #224, µs | Mixed proof reuse, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 317 | Uncapped | 257 | start | 55.758–57.713 | 41.193–41.887 | 1.368× | 1.361× | 1.399× |
| 317 | Uncapped | 257 | offset | 55.932–57.400 | 41.026–41.992 | 1.343× | 1.366× | 1.372× |
| 317 | Uncapped | 263 | start | 56.799–58.225 | 41.090–42.564 | 1.376× | 1.379× | 1.383× |
| 317 | Uncapped | 263 | offset | 57.268–58.354 | 40.972–42.176 | 1.380× | 1.371× | 1.377× |
| 329 | Uncapped | 257 | start | 57.289–58.037 | 41.651–42.595 | 1.360× | 1.382× | 1.353× |
| 329 | Uncapped | 257 | offset | 57.733–58.636 | 41.875–42.758 | 1.373× | 1.354× | 1.393× |
| 329 | Uncapped | 263 | start | 57.844–58.336 | 42.508–43.080 | 1.363× | 1.369× | 1.361× |
| 329 | Uncapped | 263 | offset | 59.070–59.563 | 41.491–43.074 | 1.379× | 1.407× | 1.363× |
| 343 | Uncapped | 257 | start | 58.379–59.647 | 39.937–41.842 | 1.437× | 1.403× | 1.451× |
| 343 | Uncapped | 257 | offset | 58.073–58.621 | 40.888–41.962 | 1.411× | 1.427× | 1.436× |
| 343 | Uncapped | 263 | start | 59.058–59.882 | 40.943–41.456 | 1.432× | 1.430× | 1.438× |
| 343 | Uncapped | 263 | offset | 58.767–60.013 | 40.820–40.884 | 1.450× | 1.458× | 1.443× |
| 359 | Uncapped | 257 | start | 58.481–60.816 | 40.977–42.197 | 1.447× | 1.414× | 1.436× |
| 359 | Uncapped | 257 | offset | 59.181–60.854 | 40.446–41.266 | 1.461× | 1.444× | 1.444× |
| 359 | Uncapped | 263 | start | 60.191–60.753 | 41.047–41.500 | 1.446× | 1.445× | 1.442× |
| 359 | Uncapped | 263 | offset | 60.107–60.992 | 41.097–41.949 | 1.468× | 1.439× | 1.461× |
| 317 | 12,378 bytes | 257 | start | 52.315–52.717 | 30.728–31.242 | 1.676× | 1.686× | 1.631× |
| 317 | 12,378 bytes | 257 | offset | 51.638–52.680 | 31.168–31.578 | 1.712× | 1.643× | 1.683× |
| 317 | 12,378 bytes | 263 | start | 52.537–53.308 | 30.474–31.340 | 1.699× | 1.697× | 1.722× |
| 317 | 12,378 bytes | 263 | offset | 52.098–53.395 | 30.892–31.303 | 1.720× | 1.682× | 1.722× |
| 329 | 12,378 bytes | 257 | start | 55.287–55.931 | 31.540–31.761 | 1.771× | 1.732× | 1.702× |
| 329 | 12,378 bytes | 257 | offset | 54.423–56.375 | 31.347–32.526 | 1.761× | 1.730× | 1.730× |
| 329 | 12,378 bytes | 263 | start | 55.480–56.570 | 31.512–32.496 | 1.729× | 1.782× | 1.768× |
| 329 | 12,378 bytes | 263 | offset | 56.177–56.895 | 31.235–32.378 | 1.764× | 1.737× | 1.756× |
| 343 | 12,378 bytes | 257 | start | 56.494–56.853 | 30.976–31.968 | 1.760× | 1.728× | 1.772× |
| 343 | 12,378 bytes | 257 | offset | 55.302–56.353 | 31.672–32.431 | 1.775× | 1.741× | 1.752× |
| 343 | 12,378 bytes | 263 | start | 56.173–57.866 | 31.245–31.998 | 1.791× | 1.795× | 1.784× |
| 343 | 12,378 bytes | 263 | offset | 56.720–58.115 | 32.043–32.297 | 1.812× | 1.747× | 1.771× |
| 359 | 12,378 bytes | 257 | start | 56.097–57.313 | 30.981–32.144 | 1.763× | 1.768× | 1.797× |
| 359 | 12,378 bytes | 257 | offset | 55.537–57.965 | 31.283–31.638 | 1.830× | 1.773× | 1.773× |
| 359 | 12,378 bytes | 263 | start | 57.666–58.220 | 31.129–31.764 | 1.836× | 1.800× | 1.819× |
| 359 | 12,378 bytes | 263 | offset | 57.432–58.213 | 31.275–32.024 | 1.822× | 1.801× | 1.834× |
| 317 | 18,558 bytes | 257 | start | 49.921–51.751 | 31.738–32.506 | 1.522× | 1.547× | 1.545× |
| 317 | 18,558 bytes | 257 | offset | 50.693–51.311 | 31.690–33.614 | 1.539× | 1.561× | 1.520× |
| 317 | 18,558 bytes | 263 | start | 50.002–51.873 | 32.207–33.291 | 1.516× | 1.567× | 1.575× |
| 317 | 18,558 bytes | 263 | offset | 51.722–52.695 | 32.523–33.355 | 1.562× | 1.528× | 1.571× |
| 329 | 18,558 bytes | 257 | start | 51.826–52.226 | 32.634–33.848 | 1.558× | 1.532× | 1.560× |
| 329 | 18,558 bytes | 257 | offset | 51.453–52.623 | 32.201–33.193 | 1.580× | 1.551× | 1.563× |
| 329 | 18,558 bytes | 263 | start | 52.021–53.878 | 32.157–34.236 | 1.556× | 1.589× | 1.541× |
| 329 | 18,558 bytes | 263 | offset | 52.368–53.298 | 32.710–33.264 | 1.592× | 1.584× | 1.572× |
| 343 | 18,558 bytes | 257 | start | 50.519–53.484 | 31.450–34.485 | 1.577× | 1.539× | 1.561× |
| 343 | 18,558 bytes | 257 | offset | 50.708–52.651 | 31.660–33.348 | 1.574× | 1.550× | 1.557× |
| 343 | 18,558 bytes | 263 | start | 52.151–53.307 | 32.290–33.193 | 1.597× | 1.585× | 1.584× |
| 343 | 18,558 bytes | 263 | offset | 51.299–53.562 | 32.551–33.361 | 1.571× | 1.616× | 1.596× |
| 359 | 18,558 bytes | 257 | start | 52.022–53.635 | 33.302–33.518 | 1.588× | 1.562× | 1.604× |
| 359 | 18,558 bytes | 257 | offset | 52.142–54.034 | 32.398–33.870 | 1.593× | 1.579× | 1.587× |
| 359 | 18,558 bytes | 263 | start | 51.695–53.826 | 32.446–34.324 | 1.583× | 1.588× | 1.567× |
| 359 | 18,558 bytes | 263 | offset | 53.343–54.248 | 32.874–34.072 | 1.613× | 1.588× | 1.578× |

All 144 target cells reached **1.343–1.836×** pooled throughput. The lowest pooled control was 0.9516×. The 144 PR #224 target cells pooled to 0.972–1.035×. The lowest individual control median was 0.823×. Of 46,137 individual control medians, 1,346 fell below 0.95×. The minimum came from pass a, 18,558 bytes, `sweep148257-all-leading-periods-offset` at 62 bits. That cell pooled to 1.0100×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #224 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2343 | 0.961× | `eight263-all-leading-periods-offset`, 63 bits |
| 12,378 bytes | 2124 | 0.952× | `twelve257-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 2124 | 0.956× | `twelve257-all-leading-periods-start`, 61 bits |

## Exact verification

The final instrumented candidate nominated stride 128 on all 1,584 over-budget short records. A direct check on 144 four-discrepancy held controls confirmed that the held nomination keeps priority when the short seed also fits. The candidate and affine replay agreed on 4,608 stream decisions and 18 additional pipe decisions under UBSan. The deliberately over-budget stream controls exercised 288 proof rejections. Rejected attempts preserved retained metadata, seeds, and unread input.

All 576 target streams installed and reused a short slot and a held long slot at caps 0, 37, 12,378, and 18,558 bytes. The instrument checked at most one proof attempt per refill and 24,720 staging bytes. All 144 uncapped targets preserved unread bytes through overlapping moves. Each other cap recorded zero such moves in these fixtures.

The focused three-field regression suite and all 53 repository and tooling unit tests passed. The separate cross-backend Python suite requires the Rust root finder and native library. This executor lacks their build artifacts and the Rust toolchain.

The complete UBSan integration grids passed at 61, 62, and 63 bits. The runs cover the new mixed seed cases, the historical regressions, and every declared synthetic workload kind.

## Pilot and candidate

The initial nomination-only pilot cleared the target gate at both measured caps. Its lowest uncapped ratio was 1.089×, with 21 of 48 uncapped cells below 1.25×. In a mixed pair, the final candidate tries the short slot first and can reject it by its verified anchor mask. It also uses the existing run verifier for verified repeated rows when proving a short seed beside a held long seed or replaying a repeated first block in place. Three fresh paired pilots on the final source cleared every cell, with minima of 1.348×, 1.669×, and 1.512× across the three caps. The matched timing pools use the full passes.

The final candidate agreed with PR #224 on all 19,773 historical verifier decisions. Proof, retained-slot, and replay counters agreed. On 216 streams the new aligned overlap screen counted one or two differences before keeping the held long choice.

The rounding-safe floors are 1.342795× for target cells and 0.951594× for prior controls. The pools use 21 paired observations per cell across seven complete passes. Results apply to the declared synthetic inputs, field widths, and caps.

## Next checkpoint

Test a complete short seed below the 295-row overlap corroboration cutoff. The current selector keeps a corroborated sole held long stride at those lengths. A symbolic check covers 280-, 284-, 290-, and 294-row records with held strides 257 and 263, two late first-copy change placements, and a complete rotated short seed of stride 128. For held 257, place the distinguishing row at residue 20. For held 263, use a distinct row at residues 1–3. The held strides have more than four differences and still pass both anchors. Verify the encoded stream schedule and record the matched PR #225 baseline before editing the selector.
