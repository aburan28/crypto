# Native120 compact arithmetic and measured local scalar panel

Native Rust direct compact addition passed **1089 sums, 32 inverse cases and 32 norm-preserving invalid-fiber rejections**, with full cubic/root/norm validation. The conditional scalar panel completed **4032 batches** across **32 matched points, nine unreduced scalars and seven rounds**, including one warmup. Each source/compact cell executed eight actual scalar calls. Independent GP confirmed all288source and288compact reference coordinates.

For scalar2147483647, median eight-call batch time was **52.696143ms source affine** and **104.810143ms direct compact affine**, with192observed batches per model. Full table/ranges are in [table.csv](table.csv), [chart](scalar.svg), [report](report.pdf) and [Rust audit](audit.json). The compact implementation uses two field inversions per ordinary addition, source uses one. Same recorded BigUint field backend; no fastest-external-tool comparison.

The separate native audit requires all4032unique ordered rows,288complete reference keys, exact output-coordinate equality, stable per-cell counters across rounds, zero Miller steps inside timed operations and agreement with all18producer summary bins. Every stage/wrapper exit0; scientific stderr empty. No successful numerical rerun. Shared local host on CPU2, one q32subgroup with related points; medians pool32points times6observed rounds. Setup/full decoder/reference generation/output verification are excluded. Context-construction time and combined context/input-validation counters are retained; reference outputs are retained, but reference-generation/verification phase costs were not separately instrumented. This falls short of the intended full cost ledger. These are local warm-operation diagnostic timings, invalid as high-fidelity or end-to-end speedup evidence; no A/A stability or exclusive-host claim.

Exact source7e377b3ff1146f169969d7a31a721e508bc799ba, pinned Rust1.100.0 and byte-identical GP2.17.2. Whole raw/source/input/binary/postprocessing archive617600bytes, SHA256c43bc77b66be6a0849c82d24d0add2360666e96bc360a85856d66f0941f59191. Every member hash passes; fresh extraction and deterministic tar/xz repack byte-identical. Post-command open-record snapshot is intentional; final closed record separate. Whole Git custody authorized; no S3 upload claimed. Extract fresh and run sha256sum -c SHA256SUMS inside diagnostic-b. Deterministic tar uses --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner with the same directory prefix.

The exact degree1329227995784915872903164452570400763is120bits; q=2489023279is32bits. This qualifies native compact arithmetic and the stated local scalar panel. **Independent global End review, conventional large target coefficients, matched120ECDLP/index calculus and multiple-field panels remain open.** The original certified80-bit conductor crossing is not complete. [pcc:unverified]

Sources checked (KB unavailable fallback): recorded native constructor and native-small/GP120cocycle controls; parent primary-source receipts Galbraith–Smith2006sections2–3 and MIT2022Lecture23; verified-tooling SKILL/registry read2026-12-08. Existing finite controls are not a global normalization/endomorphism-order proof.

| Requested requirement | Evidence status |
| --- | --- |
| Native Rust arithmetic at large prime degree | Qualified at this120-bit candidate:1089pairs/32inverses/32invalid fibers |
| Dozens of points, repeated scalar comparison | Complete32-point/9-scalar/7-round panel in one field; shared-host diagnostic |
| Several fields at this level | Not run at120bits |
| Matched120ECDLP and index calculus | Not run in this component |
| High-fidelity/full accounting | Open: shared host, A/A calibration and phase-cost ledger incomplete |
| Certified prime End-conductor gap at least80bits | Open: independent global End review and conventional target coefficients pending |
