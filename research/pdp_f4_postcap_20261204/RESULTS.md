# Projective PDP F4 post-cap probe

Ran the frozen [protocol](PROTOCOL.md) on 2026-12-04. Source commit `ec8ea000fa9c253acf424ec19271637ac2958cc5`; release binary SHA-256 `d9bd23d6ddf6305423a6eff5929e45b8bbfea2f5b05bff193b6aae4b1a1bf3e7`. The raw archive is [`../pdp_f4_progress_20261203/evidence/postcap-20261204`](../pdp_f4_progress_20261203/evidence/postcap-20261204), with `SHA256SUMS` SHA-256 `c44b09d34cf7967a79ced0b589eee36dcfdc7fc311d176e46c0bb426b3e027ec`. Both cells had one CPU, a 4 GiB address-space limit, a 60-second process limit, the 64M F4 nonzero cap, and the 10-second cooperative F4 budget. [pcc:unverified]

| Cell | Exit | Cold wall | Events | Last phase |
| --- | ---: | ---: | ---: | --- |
| p12289, `t=3`, `m=4`, `uuqq` cancellation | 0 | 8.227 s | 646 | step 58 `snapshot_done` |
| p12289, `t=4`, `m=4`, `uuqq` cancellation | 124 | 60.009 s | 321 | step 35 `snapshot_done` |

The `t=3` control again returned `status=exact`, signed witness `[9,8,0,0]`, and 11,101,882,604 F4 field multiply-adds. Its shape, stop counters, and witness match the previous instrumented run exactly; only measured wall time in the solver ledger changed. Independent replay checked the curve group law, witness, archive hashes, exits, and progress records and returned `status=pass`. [pcc:unverified]

For `t=4`, the 610,264,311 planned dense entries exceeded the 64,000,000-entry guard at F4 step 35. The new trace recorded `stop_oversize`, then `basis_start` (867 stored polynomials), `basis_done` (370 active), `f4_returned`, and `snapshot_done`. The interval from `stop_oversize` to `snapshot_done` was 26.4 ms. Thus basis conversion and the bounded censored dataset snapshot completed; the process spent the remaining time downstream and emitted no JSON before the 60-second kill. In this configuration (`descent=1`, `m=4`), the next call after the snapshot is `extract_solutions_from_basis` on the censored basis. The trace does not mark entry or exit of that call, so it does not establish its exact cost. [pcc:unverified]

No completed `t=4` decomposition, relation row, or rank panel was obtained. The censored F4 basis is incomplete, and this finite probe gives no cold `p^{o(1)}` bound. The next diagnostic should freeze callbacks around basis-root descent and its DFS specialization, with a budgeted response for censored bases; it must preserve exact witness checking and separately measure preparation and extraction. [pcc:unverified]
