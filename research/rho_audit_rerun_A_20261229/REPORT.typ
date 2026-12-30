#set document(title: "Plan A rerun of audit row 32")
#set page(paper: "a4", margin: 1.8cm, numbering: "1")
#set text(size: 9.5pt)
#set par(justify: true)
#show table.cell.where(y: 0): strong

#align(center)[
  #text(size: 15pt, weight: "bold")[Row 32 against an honestly strong rho: multi-target IC, batched and unbatched, at 2^(24) and 2^(28)]\
  #v(2pt)
  `research/rho_audit_rerun_A_20261229` · 2026-12-29 · Plan A of `research/rho_reference_audit_20261121/AUDIT.md` (revision 5)\
  frozen protocol `PROTOCOL.md` + `seeds.json`, hashes in `FROZEN.sha256`, source commit `155640d2`
]

*Why.* Row 32 of the audit is the rematch result that multi-target index calculus is at or below the
best rho at 2^(24) to 2^(28), IC-B over best rho 0.872 to 0.964 [pcc:unverified]. That rho panel
contained no batched walk; at 2^(32) to 2^(36) the IC's lead vanished once rho was batched
[pcc:unverified]. This rerun adds the batched distinguished-point walk `rhodpb` and asks whether the
row survives.

*Method.* One binary, `examples/mt_fieldops.rs` at HEAD built as a standalone crate, pinned to one
CPU with `taskset`; 53 keys per cell (8 IC arms, `rho2xksp`, `rhodpup`, their untuned controls, 24
`rhodpb` lane-and-offset arms, and a byte-identical A/A twin), 2 sizes by 3 target counts by 4
instances by 3 repeats, interleaved in one fixed-seed order: 3,816 executions, 0 errors, 0
unverified solves [pcc:unverified]. The primary metric is counted and host-independent,
cost per target in GAE = [(c#sub[I] I + M + S)/(c#sub[I] + 3) + h (H + L + N)]/T, with h over the
section 5a band 0, 0.1 and 1 and the inversion price c#sub[I] = 10 primary, 3 and 30 as sensitivity.
Wall time is secondary. Before the main phase, three rematch rows reproduced their counted fields
exactly, so the build route is verified rather than assumed [pcc:unverified].

#figure(image("fig_planA.svg", width: 100%), caption: [Left: best IC over best rho in counted GAE at
c#sub[I] = 10, bars are cell medians with 95% bootstrap intervals and dots the four instances.
Right: the batched walk against the retention walk. The dashed line is parity.])

*Verdict: UNRESOLVED* [pcc:unverified]. All six cells read `cheaper` at the primary inversion price,
which excludes REVERSED; SURVIVES additionally requires the wall-time control, and that control
fails in all six cells; NOT DECIDED BY BATCHING is excluded because the batched walk does beat the
retention walk [pcc:unverified].

#table(columns: 10, align: (left,) + (right,) * 9,
 [cell], [c#sub[I] 3, h 0], [h 0.1], [h 1], [c#sub[I] 10, h 0], [h 0.1], [h 1], [c#sub[I] 30, h 0], [h 0.1], [h 1],
 [2^(24), T 1024], [1.156], [1.037], [0.742], [0.903], [0.817], [0.644], [1.020], [0.853], [0.632],
 [2^(24), T 4096], [1.106], [1.018], [0.759], [0.937], [0.846], [0.661], [1.025], [0.888], [0.628],
 [2^(24), T 16384], [1.071], [1.010], [0.786], [0.968], [0.883], [0.700], [1.033], [0.918], [0.653],
 [2^(28), T 1024], [1.185], [1.037], [0.727], [0.886], [0.808], [0.671], [1.028], [0.831], [0.661],
 [2^(28), T 4096], [1.165], [1.031], [0.735], [0.894], [0.806], [0.660], [0.998], [0.834], [0.649],
 [2^(28), T 16384], [1.126], [1.015], [0.738], [0.912], [0.820], [0.649], [1.002], [0.849], [0.637],
)
#text(size: 8.5pt)[Best IC over best rho, counted GAE per target, median of the four instances. At
c#sub[I] = 10 every entry is one-sided on 4 of 4 instances; at c#sub[I] = 3 and 30 each cell is
unranked, because the sign flips inside the band [pcc:unverified].]

*What the run shows* [pcc:unverified]:
- The batching lever does exist at these sizes, contrary to the plan's doubt: `rhodpb` costs 0.83 to
  0.92 of `rho2xksp` at h = 0 in all six cells, 4 of 4, and is the cheapest rho in 24 of 24
  instance-cells there.
- Held at the arm row 32 was measured with, the IC loses: post-hoc, IC-B over best rho is 1.19 to
  1.48 at h = 0 and 1.07 to 1.23 at h = 0.1, matching the plan's projection of about 1.1 to 1.25.
- What keeps the row alive at c#sub[I] = 10 is that the IC side batches its inversions too
  (`ic5b ... flatf B bi pf`), an arm the rematch did not run. The row's survival is a property of a
  different IC arm from the one it was measured with.
- The sign depends on the inversion price: at c#sub[I] = 3 the IC is 7.1 to 18.5 percent dearer at
  h = 0, at c#sub[I] = 30 it is 0.2 percent cheaper to 3.3 percent dearer.
- Wall time on this shared 4-vCPU container is unusable: the A/A twin of an identical command
  deviates from parity by a median of 0.256 and a maximum of 1.034, so the control's failure
  (medians 1.147 to 1.801 against the published 0.872 to 0.964) is evidence about the host, not
  about the rematch.

*Distance remaining.* At c#sub[I] = 10 the IC is 3.2 to 11.4 percent cheaper than the strengthened
rho at h = 0 and 30.0 to 35.6 percent cheaper at h = 1; at the band's worst corner for the IC,
c#sub[I] = 3 and h = 0, it is 7.1 to 18.5 percent dearer, and that is the distance remaining
[pcc:unverified].

*Row 18 (re-read at no extra cost).* It stays NOT-A-CLAIM: unranked at c#sub[I] = 3 and 30, and the
panel here is not the published one, which had neither batched inversions on the IC side nor a
batched walk on the rho side [pcc:unverified].

*Limits.* One host, L0, unverified wall time. Repeats are deterministic replays, not independent
replication; the independent axis is the four instances per cell. Commit `3a53f555ba`, named by an
earlier attempt, is not reachable in this checkout, so HEAD's source file was used and tied to the
rematch by exact counted-field reproduction. research-kb was unavailable, so no source ids are
recorded. A batched retention walk still does not exist in this repository and remains the untested
lever [pcc:unverified].
