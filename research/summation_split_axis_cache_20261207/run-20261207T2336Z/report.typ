#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
= Modeled cache risk in Rust tensor loop order

On eight fixed larger S4 grids, the reordered tensor loop recorded fewer instructions but more simulated L1 data misses in every case. At widths 32–58 the modeled L1 miss ratio was substantially higher. The repeated baseline counts matched. This is an unreviewed producer-written simulation, not a hardware timing result. [pcc:unverified]

#image("chart.svg", width: 95%)

For example, at prime 4099 and width 58 the baseline recorded 219520 modeled L1 data misses and the candidate 5487657, about 25.0 times as many. The baseline repeat also recorded 219520. All eight full basis results matched. Each case uses one precheck and two calls per arm; inputs in each field share the same polynomial and original roots. [pcc:unverified]

== Model and checks

Callgrind 3.26.0 simulated a 32 KiB instruction L1, 48 KiB data L1 and 1 MiB unified last-level cache with the recorded line sizes and associativities. The model omits the physical L3 and processor timing effects. The displayed L1 count is `D1mr + D1mw`; the raw profiles also retain `Ir` and unified-cache misses. Memory-address placement can affect simulation. [pcc:unverified]

A Rust orchestrator checked complete basis equality, per-call digests, sample coverage, cache geometry and function labels. A separate producer-written verifier re-read all 96 case inputs and raw files; changing one recorded count in a copy was rejected. The fixture SHA-256 is `4121d7e592b69796b576c8e4561eddb0feb22bde036308e2f241266c18cc7e81`. The fixed plan was committed in draft PR 7232 before the run. Independent review and a signed replay remain pending. [pcc:unverified]

== Decision boundary

The benchmark binary used sibling source modules and hash-pinned prebuilt helpers whose complete source revision was not independently pinned. The AMD Ryzen Threadripper PRO 9975WX host was contended; retained clock fields and command wall time cannot support a timing comparison. This cache model identifies a locality risk, not proof of a real-world slowdown. A bounded fallback and an isolated timing comparison merit evaluation before making broader performance claims. [pcc:unverified]

The Rust sources, generated inputs, profiles, logs, verifier and benchmark record accompany this report. Canonical ECDLP scoreboards and curve diagrams remain unchanged because this is a polynomial-kernel model without a full-query or matched-reference result.
