# Round72 tail and row-evaluation source checkpoint

The four native arms implement explicit/paired clipped tails crossed with
classical/FLINT row multipoint evaluation. Development F11 k=0..3 passed:
96 cross-arm result comparisons and 64 exact surface-transcript comparisons.
The first build failed on missing FLINT declaration headers; the corrected
build passed without warnings. Both build logs are retained.

![Four-arm construction](source-flow.svg)

The complete small/P192 and CM controls and timings have **not run** at this
source checkpoint. The fixed next workload, accounting, A/A thresholds and
stop rules are in [PROTOCOL.md](PROTOCOL.md). Source and copied qualifier are
frozen before full execution. This is a standard row multipoint method; the
KU backend and full-order P192 extraction remain open.

FLINT tree setup, conversion and teardown are included in the whole-query
boundary. Its internal field operations are opaque; interface counts are
not a total arithmetic price. The predecessor exact stage profile motivates
this change and remains immutable. Primary source links and the retained CM
context are recorded in the protocol. [SOURCE.pdf](SOURCE.pdf) is the rendered
checkpoint. This report is not rewritten after the scientific run.
