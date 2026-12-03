# Frozen F4 progress probe for the projective PDP t4 timeout

Frozen 2026-12-03 before source edits or new solver calls. The prior `research/pdp_t4_highcap_20261129/RESULTS.md` recorded three exact p12289 `t=3` controls and six p12289 `t=4` process timeouts at 60 seconds, with no JSON or partial F4 ledger. This probe identifies the interrupted stage; it does not alter the equations, a relation verdict, or the growing-family runtime claim. [pcc:unverified]

## Source basis and change

The F4 engine in `src/cryptanalysis/f4_fp_tower.rs` already checks a cooperative deadline during symbolic scanning and at the outer dense elimination blocks, and provides completed-step and graceful-stop callbacks. The p12289 runner's 60-second process kill can occur before either callback returns an artifact. Faugère, J. Pure Appl. Algebra 139 (1999), https://wstein.org/129-05/refs/faugere_f4.pdf, describes the F4 matrix steps but gives no growing-family cost bound for this tower. The repository KB wrapper is unavailable here; no novelty claim is made. [pcc:unverified]

Add an opt-in progress callback at stage boundaries: after symbolic row formation, before and during reduced-reducer construction, and before and during S-row residue reduction. Report step number, phase, completed/total units, column count, nonzero count or dense entries where known, and a wall timestamp to stderr. The default callback is absent; no algebraic decision, row order, deadline, size cap, or arithmetic counter may change. `progress=1` is diagnostic only. [pcc:unverified]

## Fixed run and decision

Build the changed release example from a committed source SHA. Run exactly two fresh processes with the previous fixture `E/F_12289: y²=x³+2x+28`, `m=4`, q-only pair lift, order `uuqq`, cancellation target, `t=3` and `t=4`. Keep `max_nnz=64,000,000`, 10-second cooperative F4 budget, one allowed CPU, 4 GiB address space, 60-second process deadline and two-second kill grace. Preserve full stdout/stderr, exit, wall, binary/source hashes, and any completed-step JSON. The `t=3` cell must match the prior exact signed verdict and witness validity; `t=4` may time out, and an empty JSON remains censored. [pcc:unverified]

Identify the last observed stage and its matrix shape without extrapolating an unobserved completion time or work count. If progress events show a specific unbounded inner operation after the 10-second cooperative budget, inspect that code path and propose a bounded stop fix; if not, report the limit of the probe. Do not launch a rank panel unless the original frozen rank qualifier is met. The next solver change needs its own frozen comparison protocol. [pcc:unverified]
