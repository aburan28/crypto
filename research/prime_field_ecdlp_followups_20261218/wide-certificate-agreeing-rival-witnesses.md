# Exact retention when both period witnesses agree on a rival

Rows 186 and 217 uniquely nominate the same rival. Rows 202 and 171 independently match both periods or miss both. The overlooked period has four aligned row differences and the rival has more than four.

## Baseline and acceptance criteria

Independently verify 2,304 synthetic records and time 144 cells against PR #213 before changing selection. The grid crosses both shared-window outcomes independently, both period orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Prior controls include all 144 intervening later-rival cells from PR #213. Preserve the agreed nomination on both overlap ties, the full arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Require 1.25× pooled target throughput and 0.95× per pooled prior control.

## Baseline observations

All 2,304 records matched both unique rival nominations, the shared intervening windows, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, or six retained replay differences, increasing by one for each shared miss.

All 576 direct PR #213 probes selected the agreed rival despite the sole exact overlap fit. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #213 verifier at `4369e0f` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 48.691 to 63.042 µs per 16-record stream.

| Shared outcomes at rows 202 and 171 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 51.965 | 50.697 | 53.366 |
| match, match | Uncapped | 257 | offset | 56.250 | 49.766 | 50.444 |
| match, match | Uncapped | 263 | start | 52.417 | 50.627 | 50.560 |
| match, match | Uncapped | 263 | offset | 50.117 | 54.467 | 49.231 |
| match, match | 12,378 bytes | 257 | start | 57.637 | 59.444 | 58.223 |
| match, match | 12,378 bytes | 257 | offset | 63.042 | 56.472 | 57.912 |
| match, match | 12,378 bytes | 263 | start | 59.090 | 58.202 | 55.486 |
| match, match | 12,378 bytes | 263 | offset | 56.917 | 57.730 | 59.053 |
| match, match | 18,558 bytes | 257 | start | 53.070 | 54.502 | 56.411 |
| match, match | 18,558 bytes | 257 | offset | 60.375 | 53.191 | 52.295 |
| match, match | 18,558 bytes | 263 | start | 53.636 | 52.414 | 55.786 |
| match, match | 18,558 bytes | 263 | offset | 51.877 | 55.954 | 53.081 |
| match, miss | Uncapped | 257 | start | 49.888 | 49.053 | 50.401 |
| match, miss | Uncapped | 257 | offset | 50.744 | 51.739 | 52.005 |
| match, miss | Uncapped | 263 | start | 49.851 | 50.386 | 50.995 |
| match, miss | Uncapped | 263 | offset | 50.447 | 50.179 | 50.218 |
| match, miss | 12,378 bytes | 257 | start | 56.382 | 55.730 | 57.205 |
| match, miss | 12,378 bytes | 257 | offset | 56.900 | 56.960 | 54.985 |
| match, miss | 12,378 bytes | 263 | start | 58.150 | 57.376 | 57.728 |
| match, miss | 12,378 bytes | 263 | offset | 56.938 | 56.205 | 59.107 |
| match, miss | 18,558 bytes | 257 | start | 53.672 | 52.878 | 53.015 |
| match, miss | 18,558 bytes | 257 | offset | 52.550 | 53.645 | 53.772 |
| match, miss | 18,558 bytes | 263 | start | 54.719 | 53.803 | 55.247 |
| match, miss | 18,558 bytes | 263 | offset | 54.422 | 52.381 | 55.017 |
| miss, match | Uncapped | 257 | start | 51.441 | 52.015 | 49.521 |
| miss, match | Uncapped | 257 | offset | 51.399 | 49.838 | 49.840 |
| miss, match | Uncapped | 263 | start | 52.084 | 49.883 | 51.363 |
| miss, match | Uncapped | 263 | offset | 50.322 | 49.868 | 50.065 |
| miss, match | 12,378 bytes | 257 | start | 57.031 | 55.713 | 59.386 |
| miss, match | 12,378 bytes | 257 | offset | 57.313 | 55.694 | 57.939 |
| miss, match | 12,378 bytes | 263 | start | 58.369 | 57.562 | 54.034 |
| miss, match | 12,378 bytes | 263 | offset | 60.925 | 56.819 | 59.159 |
| miss, match | 18,558 bytes | 257 | start | 55.376 | 54.901 | 55.701 |
| miss, match | 18,558 bytes | 257 | offset | 56.493 | 52.065 | 53.544 |
| miss, match | 18,558 bytes | 263 | start | 52.895 | 55.312 | 53.263 |
| miss, match | 18,558 bytes | 263 | offset | 55.020 | 58.394 | 58.385 |
| miss, miss | Uncapped | 257 | start | 55.091 | 50.279 | 50.587 |
| miss, miss | Uncapped | 257 | offset | 53.653 | 53.415 | 50.089 |
| miss, miss | Uncapped | 263 | start | 48.691 | 55.113 | 49.858 |
| miss, miss | Uncapped | 263 | offset | 50.226 | 54.098 | 51.632 |
| miss, miss | 12,378 bytes | 257 | start | 61.593 | 59.465 | 56.212 |
| miss, miss | 12,378 bytes | 257 | offset | 57.086 | 58.188 | 55.020 |
| miss, miss | 12,378 bytes | 263 | start | 56.406 | 60.202 | 57.004 |
| miss, miss | 12,378 bytes | 263 | offset | 57.103 | 59.045 | 59.615 |
| miss, miss | 18,558 bytes | 257 | start | 60.633 | 52.277 | 52.605 |
| miss, miss | 18,558 bytes | 257 | offset | 55.971 | 53.275 | 54.862 |
| miss, miss | 18,558 bytes | 263 | start | 56.850 | 55.144 | 54.245 |
| miss, miss | 18,558 bytes | 263 | offset | 53.800 | 55.038 | 53.386 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `4369e0f` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, and the misleading later-rival intervening-window patterns. The uncapped grid uses all earlier workloads.

| Shared outcomes at rows 202 and 171 | Read mode | First period | Changed-row pattern | #213, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 97.311–100.986 | 48.542–49.452 | 2.067× | 1.978× | 2.021× |
| match, match | Uncapped | 257 | offset | 96.564–99.643 | 48.483–49.806 | 2.039× | 2.036× | 2.019× |
| match, match | Uncapped | 263 | start | 98.857–99.688 | 48.186–49.994 | 2.006× | 2.001× | 2.022× |
| match, match | Uncapped | 263 | offset | 97.418–101.425 | 47.519–50.304 | 1.966× | 2.058× | 2.028× |
| match, miss | Uncapped | 257 | start | 96.486–99.816 | 49.577–50.540 | 2.022× | 1.944× | 1.968× |
| match, miss | Uncapped | 257 | offset | 97.560–100.710 | 49.725–50.573 | 1.984× | 1.916× | 1.971× |
| match, miss | Uncapped | 263 | start | 98.701–100.709 | 49.717–50.585 | 1.955× | 1.985× | 1.966× |
| match, miss | Uncapped | 263 | offset | 98.694–100.882 | 50.208–51.081 | 1.967× | 1.979× | 1.972× |
| miss, match | Uncapped | 257 | start | 97.298–99.292 | 49.407–50.732 | 1.942× | 1.993× | 1.997× |
| miss, match | Uncapped | 257 | offset | 98.212–100.839 | 48.296–50.319 | 1.984× | 1.995× | 2.016× |
| miss, match | Uncapped | 263 | start | 97.750–98.607 | 49.398–50.625 | 2.008× | 1.961× | 1.933× |
| miss, match | Uncapped | 263 | offset | 97.507–99.531 | 49.130–49.897 | 1.960× | 1.978× | 2.001× |
| miss, miss | Uncapped | 257 | start | 98.457–102.552 | 49.767–50.337 | 2.037× | 1.969× | 1.999× |
| miss, miss | Uncapped | 257 | offset | 97.100–98.879 | 49.454–50.656 | 1.929× | 1.936× | 1.956× |
| miss, miss | Uncapped | 263 | start | 98.268–100.824 | 50.051–50.848 | 1.998× | 1.975× | 1.932× |
| miss, miss | Uncapped | 263 | offset | 97.015–102.331 | 49.603–51.535 | 1.956× | 1.945× | 1.941× |
| match, match | 12,378 bytes | 257 | start | 109.510–113.404 | 40.653–41.264 | 2.744× | 2.717× | 2.635× |
| match, match | 12,378 bytes | 257 | offset | 110.311–113.896 | 40.027–41.650 | 2.728× | 2.752× | 2.750× |
| match, match | 12,378 bytes | 263 | start | 110.269–113.885 | 40.425–41.629 | 2.795× | 2.697× | 2.701× |
| match, match | 12,378 bytes | 263 | offset | 109.894–113.004 | 40.573–41.882 | 2.673× | 2.715× | 2.724× |
| match, miss | 12,378 bytes | 257 | start | 110.353–114.470 | 41.827–42.865 | 2.678× | 2.613× | 2.699× |
| match, miss | 12,378 bytes | 257 | offset | 110.167–115.747 | 41.613–42.956 | 2.751× | 2.618× | 2.628× |
| match, miss | 12,378 bytes | 263 | start | 110.021–112.029 | 41.937–42.803 | 2.635× | 2.594× | 2.617× |
| match, miss | 12,378 bytes | 263 | offset | 111.387–112.278 | 41.746–42.994 | 2.650× | 2.707× | 2.599× |
| miss, match | 12,378 bytes | 257 | start | 109.072–113.407 | 41.736–42.721 | 2.653× | 2.660× | 2.654× |
| miss, match | 12,378 bytes | 257 | offset | 111.811–116.051 | 41.875–43.065 | 2.713× | 2.659× | 2.652× |
| miss, match | 12,378 bytes | 263 | start | 108.981–113.212 | 41.625–42.735 | 2.700× | 2.652× | 2.615× |
| miss, match | 12,378 bytes | 263 | offset | 110.481–112.842 | 41.544–42.940 | 2.710× | 2.659× | 2.665× |
| miss, miss | 12,378 bytes | 257 | start | 109.507–113.694 | 41.944–42.820 | 2.638× | 2.615× | 2.648× |
| miss, miss | 12,378 bytes | 257 | offset | 110.810–112.296 | 42.250–43.103 | 2.647× | 2.511× | 2.643× |
| miss, miss | 12,378 bytes | 263 | start | 110.593–113.342 | 42.714–43.666 | 2.644× | 2.633× | 2.588× |
| miss, miss | 12,378 bytes | 263 | offset | 110.661–112.503 | 42.244–42.812 | 2.607× | 2.620× | 2.645× |
| match, match | 18,558 bytes | 257 | start | 103.250–107.112 | 40.427–41.342 | 2.605× | 2.502× | 2.548× |
| match, match | 18,558 bytes | 257 | offset | 105.237–108.870 | 40.549–42.280 | 2.581× | 2.553× | 2.526× |
| match, match | 18,558 bytes | 263 | start | 104.020–107.274 | 41.339–42.370 | 2.530× | 2.533× | 2.514× |
| match, match | 18,558 bytes | 263 | offset | 103.289–107.171 | 40.865–43.091 | 2.563× | 2.571× | 2.472× |
| match, miss | 18,558 bytes | 257 | start | 101.779–104.958 | 41.355–43.459 | 2.459× | 2.470× | 2.422× |
| match, miss | 18,558 bytes | 257 | offset | 104.557–107.134 | 42.190–43.704 | 2.448× | 2.489× | 2.446× |
| match, miss | 18,558 bytes | 263 | start | 103.433–105.628 | 41.760–43.848 | 2.462× | 2.420× | 2.466× |
| match, miss | 18,558 bytes | 263 | offset | 101.153–109.533 | 41.555–43.484 | 2.478× | 2.493× | 2.437× |
| miss, match | 18,558 bytes | 257 | start | 103.127–106.687 | 41.050–42.211 | 2.551× | 2.495× | 2.429× |
| miss, match | 18,558 bytes | 257 | offset | 102.119–107.822 | 40.743–45.255 | 2.454× | 2.440× | 2.449× |
| miss, match | 18,558 bytes | 263 | start | 101.411–108.018 | 41.004–43.233 | 2.453× | 2.497× | 2.445× |
| miss, match | 18,558 bytes | 263 | offset | 101.742–109.458 | 41.612–43.376 | 2.558× | 2.509× | 2.455× |
| miss, miss | 18,558 bytes | 257 | start | 101.927–115.348 | 41.737–44.056 | 2.582× | 2.466× | 2.409× |
| miss, miss | 18,558 bytes | 257 | offset | 102.226–108.211 | 42.921–44.665 | 2.461× | 2.466× | 2.411× |
| miss, miss | 18,558 bytes | 263 | start | 101.161–110.779 | 42.178–43.348 | 2.520× | 2.387× | 2.455× |
| miss, miss | 18,558 bytes | 263 | offset | 102.171–107.768 | 42.608–43.170 | 2.483× | 2.461× | 2.374× |

All 144 target cells reached **1.916–2.795×** pooled throughput. The lowest of 5,007 pooled prior controls was 0.9588×. The lowest individual control median was 0.745×. Of 35,049 individual control medians, 2,031 fell below 0.95×. The minimum came from pass f, 12,378 bytes, `agree136263-all-leading-periods-start` at 63 bits. That cell pooled to 1.0081×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #213 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1,815 | 0.963× | `splitmiss148257-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 1,596 | 0.959× | `span148257-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 1,596 | 0.960× | `positiveearlymatchearly263-all-leading-periods-start`, 61 bits |

## Selection and exact proof

Both witnesses can nominate the same period even when it exceeds the four-change aligned overlap budget. If the agreed period fails, the selector checks the other eligible periods and returns the sole fit. If the agreed period fits or there is no sole replacement, it retains the agreed nomination. The overlapping-row comparison uses exact bytes, and the seed and changed rows still require arithmetic verification before retention.

The two templates used four, five, or six retained replay differences, increasing by one for each shared intervening miss.

## Verification and limits

All 4,032 instrumented UBSan target decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired direct probes covered the sole fit and both ties across all seeds and held periods. Instrumentation checked full seed and changed-row proof, both retained slots, one proof attempt per refill, shorter recurrences, partial and truncated pipe reads, rejection with stream state preserved, and the 24,720-byte staging array. Overlapping unread bytes were exercised at caps 0 and 18,558.

All 15,021 prior stream decisions and instrumented counters matched PR #213. All 108 prior streams that exercised seven retained replay differences continued to do so. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The timings describe synthetic 512-row streams at the tested field widths, periods, and read caps. Ratios use matching fixtures and hardware within each sweep. Absolute timings can vary between the standalone baseline and matched sweeps.

## Next checkpoint

Construct 307-, 311-, 315-, and 319-row streams where the earlier witness uniquely nominates the rival and the later witness fails the space guard. Verify that both candidates survive the initial corroboration windows, that only the intended period fits the four-change overlap budget, and that the 320-row neighbor admits the later witness. Capture the PR #214 baseline before changing selection.
