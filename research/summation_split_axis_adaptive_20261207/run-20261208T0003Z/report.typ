#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
= Conditional Rust tensor blocking: modeled tradeoff

The conditional candidate reduced simulated L1 data misses versus the reordered loop in five of eight previously inspected larger S4 cases. On the largest-field width-58 case it still recorded about 23 times the original loop's modeled misses. It used more instructions than the reordered loop on all 20 inspected small cases: 19,143,351 versus 18,922,311, a 1.17% aggregate increase. These are producer-written simulations, not hardware timing or independent review. [pcc:unverified]

#image("chart.svg", width: 100%)

All 28 full basis results matched saved references. Repeated baseline instruction counts matched in all 28 cases; simulated L1 and unified-cache counts matched in 27 of 28 cases, with a small difference on the other case. A separate producer-written Rust verifier reconciled 420 raw files and rejected a mutated result. The conditional candidate does not clearly dominate and is not integrated on this evidence. [pcc:unverified]

== Scope and model

Callgrind 3.26.0 simulated a 32 KiB instruction L1, 48 KiB data L1 and 1 MiB unified cache. The model omits physical L3 and processor timing; address placement can affect misses. The conditional rule and these 28 tuning inputs were chosen after prior results. The larger cases within each field share a polynomial and original roots, so they are correlated. [pcc:unverified]

The benchmark used hash-pinned prebuilt helpers whose complete source revision was not independently pinned. The shared host was contended, so recorded clocks cannot support a speed comparison. A clean source build, independent review, and isolated wall-time experiments remain necessary. [pcc:unverified]
