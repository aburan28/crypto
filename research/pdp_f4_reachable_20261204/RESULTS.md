# Reachable reducer footprint at the projective PDP F4 cap

Ran the frozen [protocol](PROTOCOL.md) on 2026-12-04. Observation-only source commit `94916a82a2058f0d53b9aa6995bdb98299abc1ba`, release binary SHA-256 `2ce729fac370d48c10e4aa1a89bde207d5a1a404e581d037d0074503cecb98cd`, experiment commit `89fe61a0f6d5bd66c679741e1ed8631ad0e49241`. The six-file raw archive is [`evidence/local-20261204`](evidence/local-20261204); its `SHA256SUMS` SHA-256 is `fcd5e421a0fb9dd587615170e87bbc322ac53912bddab4e66f79e77381d54378`. Both fresh p12289 cells used one CPU, 4 GiB address space, 64M F4 cap, 10 s cooperative F4 budget, 60 s process deadline, and the same balanced `m=4,uuqq` pair lift. [pcc:unverified]

| Cell | Exit | Cold wall | Progress events | Last phase |
| --- | ---: | ---: | ---: | --- |
| `t=3`, cancellation | 0 | 7.969 s | 646 | step 58 `snapshot_done` |
| `t=4`, cancellation | 124 | 60.013 s | 322 | step 35 `snapshot_done` |

The t3 control returned `status=exact`, signed witness `[9,8,0,0]`, 11,101,882,604 F4 multiply-adds, and no censoring. Its witness, system shape, F4 operation count, and stop flags match the prior fixed control exactly. Independent Python group-law replay validated its target and signed witness. [pcc:unverified]

At t4 step 35, the new `reachable_probe` found **36,987 of 36,987** reducer rows reachable from the S-rows through pivot dependencies. Their summed Q-tail length was **610,264,311 of 610,264,311** planned dense entries: no reducer row or dense entry could be omitted by this dependency closure. The event occurred 20.8 ms after `reducer_start`, then the original full-size guard emitted `stop_oversize`; basis conversion, F4 return and dataset snapshot completed. The process produced no JSON before its 60 s kill. Independent replay checked every archive hash, exit, witness, and progress ordering and passed. [pcc:unverified]

This rejects **reachable-reducer pruning** as a way to clear the step-35 64M guard on this fixed cell. The code did not activate pruning or change F4 arithmetic. It does not rule out a different sparse representation, elimination order, auxiliary-curve map, or equation system. The p12289 t4 uncensored-rank gate remains closed, and this finite observation does not establish a cold no-preprocessing `p^{o(1)}` relation cost or required rank. [pcc:unverified]
