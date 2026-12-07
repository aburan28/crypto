# Frozen qquu projective PDP t4 160M cap result

The one frozen p12289 `t=4,m=4,pairlift,qquu,cancel,k=0,cap160000000` cell exited zero in **173.195 s cold wall** (Bash user 168.73 s, sys 3.26 s) on one CPU with a 4 GiB address-space limit. The release binary and source hashes were pinned in `PROTOCOL.md` before the run. Raw JSON, stderr progress, resource times, flow and hashes are in `evidence/local-20261204/`. Independent `verify.py` replay checks all five archived file hashes, 370 progress events and the curve-law witness sum. [pcc:unverified]

| Measure | Observed result |
| --- | ---: |
| F4 step 35 | Completed; 154,378,790 planned dense entries; 3,796,769,293 multiply-adds through that elimination |
| F4 step 36 | 919,763,232 planned dense entries; all 51,922 reducer rows reachable; stopped above the 160M cap |
| Solver total | 4,567,631,377 F_p multiply-adds; `budget_exceeded=1`, `oversize=true` |
| Extraction | 131,135 DFS nodes; 2,515,719,477 copied basis terms; 173.164 s solver wall |
| Output | `status=exact_with_solver_censoring`, `truth=true`, witness `[7,6,0,0]`; peak RSS 657,020 KiB |

The independently rebuilt signed base has 20 points over 10 x-columns on `y²=x³+2x+28` over F_12289. Adding its points with indices `[7,6,0,0]` gives `(8976,1843)`, the frozen cancellation target `2·base[0]`. Thus the witness is valid, but the solver stopped early at step 36 and found it through costly censored-basis extraction. Its `rank_coefficients` field is null. The protocol's **uncensored-rank qualifier failed**, so no oracle rank panel was run. [pcc:unverified]

The `qquu` order moved the first F4 oversize from step 35 at 64M to step 36 at 160M. The next planned block is 5.75 times this cap and has no unreachable reducer rows to prune in the observed probe. This finite screen gives neither a complete cold relation oracle nor a growing-family `p^{o(1)}` cost proof; the separate exact-support rank10/10 control does not close that gap. A new structural reduction of the step-36 elimination or extraction is needed before another cap increase is informative. [pcc:unverified]

Method context: Faugère 1999 (https://wstein.org/129-05/refs/faugere_f4.pdf) and Petit–Kosters–Messeng 2016 §§2–4 (https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf) do not give a cost bound for this growing projective-chain F4 or censored extraction. [pcc:unverified]
