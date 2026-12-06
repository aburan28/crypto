#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Round72 tails and row multipoint
Source checkpoint · 2026-11-30 · follows #5814, #5822, #5824

Four native coordinate-input arms test paired clipped-tail handling and a
FLINT row multipoint backend independently and together. A single product
tree is reused within each query. The direct leaf scan, label checks, signed
witness verification and final scalar check are preserved.

#image("source-flow.svg", width: 100%)

== Development evidence
F11 k=0..3 in both layouts, with clipping prefixes 1 and 6: 96 cross-arm
result comparisons and 64 surface-transcript comparisons passed. The initial
build failed because FLINT declarations require explicit headers. The repaired
build passed without warnings. Failed and successful build logs are retained.

== Prospective complete execution
All original small-curve, P192 prefix and CM controls remain. Additional
F211 and P192 clipping controls check out-of-range zeros. Whole-query native
CPU and wall timing includes setup, conversion, destruction, transcripts and
exact result comparison. Nine paired rounds include A/A replicas; the fixed
thresholds and failure-preserving stop rules are in PROTOCOL.md.

At this source checkpoint the full suites and timing matrix have not run.
The source, fixtures, shared libraries and separately copied executable are
hashed before publication and execution. The predecessor stays immutable.

== Scope and sources
This is standard row-wise univariate multipoint evaluation, not KU MME.
FLINT internal arithmetic is opaque and not priced as a single field operation.
Read: Round71 signed surface proof, complete predecessor source/results, and
FLINT v3.1.3 evaluate_fmpz_vec.c/tree.c at a300f5a741b8f12cf9b6d4236631f62260f805a4.
CM transport is a complete coordinate control; no cheap P192 CM cycle is supplied.
Full-order extraction remains open. Local/Git custody applies; no S3 or L2
admission is asserted.
