# Projective PDP F4 timeout-stage probe

Ran the two frozen cells from [PROTOCOL.md](PROTOCOL.md) on 2026-12-04. Source `e933e0274a4f7dda7623c023fd5df27755b1b46c`, release binary SHA-256 `5ec351d2a4a84993e2519d354e10ba41d93eaea4366990a8db1543f079cba8e3`. The six raw files and their hashes are in [`evidence/local-20261204`](evidence/local-20261204); its `SHA256SUMS` SHA-256 is `3516a6c9f0145e2fbf7f8735ac5067be9fbd71abae1e3701d091b94643ee1f22`. Both processes rebuilt the explicit base on the same p12289 curve and used the 64M F4 cap, 10-second cooperative F4 budget, one CPU, 4 GiB address-space limit, and 60-second process deadline. [pcc:unverified]

| Cell | Exit | Cold wall | Progress events | Last progress |
| --- | ---: | ---: | ---: | --- |
| `t=3`, cancellation, `uuqq` | 0 | 8.135 s | 642 | step 58 `eliminate_done` |
| `t=4`, cancellation, `uuqq` | 124 | 60.050 s | 316 | step 35 `reducer_start` |

The `t=3` cell returned `status=exact`, `truth=true`, and signed witness `[9,8,0,0]`, with 11,101,882,604 F4 field multiply-adds, max 8,489,100 matrix nonzeros, and peak RSS 193,860 KiB. Its witness, system shape, F4 operation count, degree, critical-pair count, max rows, max columns, max nonzeros, and no-censor status match the earlier uninstrumented t3 control exactly. The cold wall times are not a paired speed comparison. [pcc:unverified]

The `t=4` stream reached F4 step 35: 2,854 selected pairs, 39,841 rows, 63,483 columns, 2,613,326 sparse nonzeros, 36,987 reducer rows, and 610,264,311 planned dense reducer entries. Its last event came 1.776 seconds after the first F4 progress event. `eliminate` emits `reducer_start` immediately before testing the 64,000,000-entry dense cap (`src/cryptanalysis/f4_fp_tower.rs`), so the planned block exceeds the cap by 9.54× and should stop as oversize without building it. The process then produced no further progress line or JSON before its 60-second kill. There is no completed F4 ledger, decomposition verdict, or relation row for this cell. [pcc:unverified]

The probe localizes the unobserved time to the path after the dense-size guard: the F4 stop/report basis conversion, dataset artifact serialization, or oracle fallback/extraction. It does not distinguish those phases. A successor probe should emit opt-in events at the F4 stop, after active-basis conversion, after dataset serialization, and before/after fallback; if basis conversion is the culprit, an oversize response should avoid materializing an unused basis. Any such change needs its own frozen parity and cost comparison. [pcc:unverified]

`verify.py` independently replays the curve group law and the t3 signed witness, checks all six archive hashes, validates both process exits and progress record shapes, and reports `status=pass`, 642 t3 events, 316 t4 events, with the last t4 phase `reducer_start`. The no-preprocessing `p^{o(1)}` relation-oracle and required-rank goals remain open; this diagnostic neither clears the t4 F4 censoring nor supplies a growing-family bound. [pcc:unverified]
