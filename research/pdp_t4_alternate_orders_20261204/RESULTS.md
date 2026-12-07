# Alternate balanced projective orders at p12289 t4

Ran the frozen [two-cell protocol](PROTOCOL.md) on 2026-12-04. Source commit `94916a82a2058f0d53b9aa6995bdb98299abc1ba`, release binary SHA-256 `2ce729fac370d48c10e4aa1a89bde207d5a1a404e581d037d0074503cecb98cd`, experiment commit `58d3f6f0a94850d2bdaad1569263dd577ac127cf`. Raw archive: [`evidence/local-20261204`](evidence/local-20261204), with `SHA256SUMS` SHA-256 `dacf191cab6cf9fbe5228e977992932f4ae635801b7da74b5f862350abb307f0`. Both processes used the same p12289 `t=4,m=4` cancellation target, balanced pair lift, 64M F4 cap, 10 s cooperative F4 budget, one CPU, 4 GiB address-space limit and 60 s process deadline. [pcc:unverified]

| Free order | Exit | Cold wall | Step-35 rows | Columns | Sparse nonzeros | Planned dense entries | Reachable reducers |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `qquu` | 124 | 60.013 s | 20,129 | 30,546 | 1,600,543 | **154,378,790** | 18,153/18,153 |
| `uquq` | 124 | 60.024 s | 36,335 | 53,998 | 2,403,308 | **447,381,316** | 33,593/33,593 |

For comparison, the pinned `uuqq` cell planned 610,264,311 entries at step 35 (`research/pdp_f4_reachable_20261204/RESULTS.md`). Thus `qquu` has the smallest attempted block on this fixed target and order screen, but it still exceeds the 64M cap by 2.41×. `uquq` exceeds it by 6.99×. In both new cells the reachability probe found every reducer row needed, then F4 emitted `stop_oversize`, completed basis conversion and the bounded dataset snapshot. Neither process produced JSON before the 60 s kill. The independent verifier checked all six archive hashes, both exits, event ordering, and reducer shapes and passed. [pcc:unverified]

No t4 order qualified the predeclared uncensored-rank panel at this cap and deadline. The smaller `qquu` block motivates one separately frozen finite cap point just above 154,378,790 entries, with the same cold target and full extraction charge. These observations do not establish a growing-family `p^{o(1)}` relation cost or oracle rank; the exact-support 10/10 rank control is a separate exhaustive diagnostic (`research/pdp_t4_support_rank_20261204/RESULTS.md`). [pcc:unverified]
