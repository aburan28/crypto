#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
= Prefix-local Rust power table: modeled tradeoff

A bounded coordinate-power table allowed prefix-local tensor processing and reduced simulated L1 data misses versus the reordered loop in seven of eight previously inspected larger S4 cases. It used more instructions on all 20 small cases: 20,695,805 versus 18,931,896, a 9.32% aggregate increase. These are producer-written simulations, not hardware timing or independent review. [pcc:unverified]

#image("chart.svg", width: 100%)

All 28 full basis results matched saved references. Repeated baseline instruction and simulated cache counts matched in all cases. A separate producer-written Rust verifier reconciled 420 case files and rejected a mutated result. The candidate does not clearly dominate and is not integrated on this evidence. [pcc:unverified]

== Scope and model

Callgrind 3.26.0 simulated a 32 KiB instruction L1, 48 KiB data L1 and 1 MiB unified cache. The model omits physical L3 and processor timing; address placement can affect misses. The power-table design and these 28 tuning inputs were selected after prior results. Larger cases within each field share a polynomial and original roots, so they are correlated. [pcc:unverified]

The Rust benchmark used hash-pinned prebuilt helpers whose complete source revision was not independently pinned. The shared host was contended, so recorded clocks cannot support a speed comparison. A clean source build, independent review, and isolated wall-time experiments remain necessary. [pcc:unverified]
