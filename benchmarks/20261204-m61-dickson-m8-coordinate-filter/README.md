# E40 m8 Dickson coordinate-filter diagnostic

Date: 2026-12-04 UTC. Browsing copies from the
[source-frozen study](../../research/m61_dickson_m8_coordinate_filter_20261204/REPORT.md)
and its [run record](../../research/m61_dickson_m8_coordinate_filter_20261204/reports/run-20261204T0511Z/RUN.md).

The native p8191/B32 control tested 14,976 explicit middle joins across 18
fixed partitions, yielding 25 distinct eight-column rows with rank 18/18
over `F_59`. A coordinate-only held-out target descended after 256 query
joins. The producer call took 18.596 ms wall and 16.767 ms user CPU at
6,692 KiB peak RSS; independent verifier call took 26.018 ms wall and
23.965 ms user CPU at 7,684 KiB. Host: shared Linux Cloud CPU, AMD EPYC
9V74, without dedicated isolation; 10 s and 512 MiB child caps. These are
one-host diagnostic timings, not a matched-rho comparison. The extractor
explicitly enumerates `Θ(B⁴)` middle pairs; no `Õ(B²)` method follows.

[Results PDF](REPORT.pdf) · [Run PDF](RUN.pdf) ·
[SVG diagram](coordinate-filter.svg) · [150-dpi PNG](coordinate-filter.png) ·
[Rust visual source](../../research/m61_dickson_m8_coordinate_filter_20261204/visual/src/main.rs)

The [native visual receipt](../../research/m61_dickson_m8_coordinate_filter_20261204/visual/visual_receipt.json)
pins its producer, verifier and panel inputs, plus the SVG and PNG hashes.
The benchmark record is
[`20261204T0511Z-m61-m8-coordinate-filter-p8191-b32-confirmation`](../records/20261204T0511Z-m61-m8-coordinate-filter-p8191-b32-confirmation.json).
This diagnostic does not add an admitted performance row or `VALIDATION.json`.
