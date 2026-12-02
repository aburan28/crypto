# Balanced projective four-summand cold panel

Producer result, 2026-11-29. This is a finite, local diagnostic, selected
after the left-chain study; it is not an independent asymptotic confirmation.
[pcc:unverified]

The balanced topology uses `S3(x1,x2,u)`, `S3(x3,x4,v)` and
`S3(u,v,xR)` with two normalized projective intermediates. Both candidate
and left-chain arms rebuilt the factor base and oracle in a separate process
for every target. The frozen inputs, limits and source references are in
`PROTOCOL.md`. The 80-attempt raw panel is under `evidence/panel-20261129-v1/`;
its source SHA is `61dd4cd91b96c1451af6933a1639c3e82dd268ea`, its binary
hashes are in `manifest.tsv`, and its `SHA256SUMS` verifies (manifest SHA-256
`c830360b88e544be4eab815beaba0ef0df9f1db6b1b5353b9f05aea8f3b601b9`).

All 80 processes exited 0. All 80 oracle outcomes agreed with the
independent group-law reachable set, and every returned signed witness
re-added to its target. Among the 16 matched topology attempts, the eight
`t=2` F4 calls were uncensored and the eight `t=3` calls were censored.
Every one of the 64 additional balanced rank attempts was solver-censored.
No process deadline was hit. These are producer checks, not independent PCC
sign-off.

| Curve and target | `t` | Balanced F4 multiply-adds | Left-chain F4 multiply-adds | Balanced extraction/fallback grid field multiplies | Left-chain grid field multiplies |
|---|---:|---:|---:|---:|---:|
| 769, cancellation | 2 | 18,836,024 | 74,596,480 | 72,404 | 48,733 |
| 769, fixed scalar | 2 | 7,765,563 | 49,120,618 | 0 | 0 |
| 12,289, cancellation | 2 | 18,836,703 | 74,826,746 | 79,213 | 55,187 |
| 12,289, fixed scalar | 2 | 7,768,904 | 49,178,139 | 0 | 0 |
| 769, cancellation | 3 | 119,661,796 | 16,085,445 | 12,810,397 | 4,696,699 |
| 769, fixed scalar | 3 | 84,618,956 | 13,061,775 | 12,783,460 | 4,686,621 |
| 12,289, cancellation | 3 | 119,738,095 | 16,094,200 | 12,883,750 | 4,736,431 |
| 12,289, fixed scalar | 3 | 84,678,540 | 13,068,636 | 12,830,198 | 4,719,235 |

At `t=2,m=4`, balanced F4 completed with fewer elimination multiply-adds in
all four matched pairs, although positive cancellation extraction consumed
more grid work. At `t=3,m=4`, balanced F4 consumed roughly 6.5–7.5 times the
left-chain elimination work and more grid work before fallback. The balanced
aborted dense reducer blocks were smaller in the size-stopped cases:
3,956,202 versus 5,456,295 entries for cancellation, and 2,521,661 versus
4,553,488 for the fixed scalar. Balanced stopped at degree 6 while the left
chain reached degree 7. One balanced `p=769` cancellation call hit the
250 ms cooperative solver deadline before the dense guard; its separately
retained smoke hit the dense guard at the same elimination count. Both
outcomes remain censored. The other `t=3` matched calls stopped at the dense
guard. Trace and process timings are local diagnostics; the full process
interval includes base construction, preparation and the independent
reference check. Their phase timings are recorded separately. The native F4
count covers elimination only, and grid work is reported separately.

The independent rank replayer rebuilt the base, checked all stored target
coordinates, signed witnesses and coefficient rows, and found 27 relations
among 64 known-scalar targets, with rank 5/5 over the five base columns.
The first 32 targets had 13 hits and rank 4/5, matching the earlier sample.
All 27 accepted rows came from F4-censored calls and therefore establish
fallback-assisted rank only. The focused modular-rank example test passed;
the root library chart unit test did not run because its test binary exceeded
the local memory envelope during compilation.

This candidate improves the measured `t=2` F4 component but does not yield
an uncensored `t=3` F4 relation collector under the frozen limits. The panel
does not establish `p^{o(1)}` per-attempt cost or the required rank from
uncensored F4 relations. A new auxiliary map would need an exact chart
control, a separate cold cost panel and an asymptotic solver argument.
