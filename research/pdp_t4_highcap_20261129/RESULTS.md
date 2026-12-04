# Frozen p12289 projective tower-height screen

Run 2026-12-03 from source `1cb78a9b23b85a030589aa99f94675b04da4ed54` under the [precommitted protocol](PROTOCOL.md). The raw archive is [`evidence/local-20261203`](evidence/local-20261203), with 32 SHA-256 checked files. Its `SHA256SUMS` file has SHA-256 `840476f2c67da5e22ef383e9b70d42b7ece2e68946a4c368738281e12805153d`. Cold and rank binary SHA-256 values are `f7101c0be159124a4245dce4f48fdadc0c358a1e64eb1f3e4f1cab6b5321785a` and `9dfb2f6e43f1d9caa02ff8a58fb3ab9c00b568dd8fbeb5af30c83a59b67a1a33`. [pcc:unverified]

## Frozen nine-cell screen

All cells used `E/F_12289: y²=x³+2x+28`, prime group order 12373, `m=4`, the q-only balanced pair lift, a 64,000,000-entry F4 cap, a cooperative 10-second F4 budget, one allowed CPU, 4 GiB address-space limit, and a 60-second process deadline. Every call started a fresh process and rebuilt the explicit Kummer base. `t=3` has six active abscissa columns; `t=4` has ten. The three orders were fixed before the run. [pcc:unverified]

| Order | `t=3` cancellation | `t=4` cancellation | `t=4` fixed scalar |
| --- | --- | --- | --- |
| `uuqq` | exact, exit 0, 7.241 s | no JSON, exit 124, 60.019 s | no JSON, exit 124, 60.045 s |
| `qquu` | exact, exit 0, 7.523 s | no JSON, exit 124, 60.018 s | no JSON, exit 124, 60.021 s |
| `uquq` | exact, exit 0, 8.855 s | no JSON, exit 124, 60.067 s | no JSON, exit 124, 60.033 s |

Times are cold process wall from the shell resource records. The three completed `t=3` cancellation cells each returned `truth=true`, a valid four-point signed witness, `status=exact`, and no solver censor flag. Their F4 elimination ledgers contain respectively 11,101,882,604, 9,836,249,613, and 11,159,694,547 field multiply-adds; observed peak RSS values were 193,128, 185,104, and 266,572 KiB. The `t=4` cells wrote empty JSON and no F4 ledger before the deadline; their exit code 124 is a process timeout, not a negative decomposition or a completed F4 failure. [pcc:unverified]

The frozen selector found no qualifying `t=4` cancellation cell. Accordingly the 64-target rank panel did not run, and there is no measured `t=4` relation rank. The exact `t=3` cancellation controls are only three known-positive witnesses and do not establish an independent rank panel. [pcc:unverified]

## Independent replay and scope

`verify.py` reconstructs the curve group law, both Kummer bases, exact four-point reachable sets, targets and signed witnesses independently of the Rust runner. It also checks the nine expected cases, all exit codes, empty timeout records, the decision and skipped-rank records, and every archived hash. Its output was `{"cells":9,"completed":3,"hashed_files":32,"process_timeouts":6,"qualifying_t4_orders":[],"status":"pass","t3_columns":6,"t4_columns":10}`. [pcc:unverified]

This finite screen shows a completion boundary under the stated limits: the same-field `t=3` controls complete while every tested `t=4` process times out. It supplies no upper bound on growing-family F4 degree or work, and the explicit `PrimeKummerBase::build` enumerates `2^t` abscissae on every cold attempt. Thus the requested no-preprocessing `p^{o(1)}` relation oracle with required rank remains unestablished. Integrating the existing implicit-label component into a relation oracle, and bounding growing-family solver work, remain open. [pcc:unverified]
