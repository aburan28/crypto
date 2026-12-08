#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
= Bounded Rust tensor loop: modeled tradeoff

A prefix-blocked candidate reduced simulated L1 data misses compared with the reordered loop on all eight previously inspected larger S4 grids. It still had 3.7%–12.5% more simulated L1 misses than the original prefix-major loop. This is a producer-written model, not hardware timing or independent review. [pcc:unverified]

#image("chart.svg", width: 100%)

On the 20 previously inspected small grids, the blocked candidate used 18,981,858 instructions versus 18,922,311 for the reordered loop in this same-binary comparison: 0.31% more in aggregate. Twelve cases had fewer blocked instructions and eight had more; the largest per-case increase was 17.21%. On larger grids over the 4,294,967,291 field, the blocked loop also used considerably more instructions than the reordered loop. The candidate therefore does not clearly dominate and is not proposed for production on this evidence. [pcc:unverified]

== Model and verification

Callgrind 3.26.0 simulated a 32 KiB instruction L1, 48 KiB data L1 and 1 MiB unified cache. The model omits physical L3 and processor timing; address placement can affect misses. All 28 complete bases matched their saved references. Each case has one precheck and two calls per arm, plus a repeated baseline profile; baseline instruction, modeled L1 and modeled unified-cache counts matched on all repeats. A separate producer-written verifier re-read 420 case files and rejected a mutated result. [pcc:unverified]

The threshold was selected after examining the same workloads; neither panel is a fresh holdout. Larger cases within each field share a polynomial and original roots. The Rust benchmark uses hash-pinned prebuilt helpers whose complete source revision was not independently pinned. The shared host was contended, so recorded clocks cannot support a speed comparison. A clean source build, independent review, and isolated wall-time experiments remain necessary. [pcc:unverified]
