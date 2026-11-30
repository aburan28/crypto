# Fixed80-bit prime: two additional fields qualified

Both additional fields passed exact prime/order/CM5/nonstability checks, unchanged Rust constructor evaluation of32nonkernel points per field, and independent GP replay of100Miller steps/32returned tuples/64altered roots per field. Their matched benchmark input panels also passed unchanged native point validation and independent GP reconstruction. The isogeny-prime parameter remains604462909808096348171963 (80-bit integer), and the benchmark subgroup remains2489023279 (32bits).

| Property | Field1 | Field2 |
|---|---:|---:|
| Prime-field bits |239|244|
| Constructor coordinate queries |32|32|
| Independently replayed Miller steps |100|100|
| Constructor altered roots rejected |64|64|
| New random benchmark targets |32|32|
| New origin queries |1|1|
| New random-target altered roots |64|64|
| Full native/GP point-harness queries, including unchanged controls |1025|1025|
| Full native/GP altered-root checks, including controls |1920|1920|

Only case65 is replaced in each65-context point fixture; the other64contexts are reused unchanged controls. The query totals are not counts of new curve instances. See the [inspected two-page qualification PDF](reports/qualification/report.pdf), [field-width graph](reports/qualification/field-widths.svg), and [literal evidence](reports/qualification/qualification-evidence.json). Field widths are not conductor-gap sizes: ell and q stay fixed.

The full 239-bit-field endpoint panel is now complete: 6762 rows, 1372 verified recoveries, 301056 scalar calls and 100352 compact lifts. Independent GP endpoint replay passes 6174 checks; compact replay passes 1601 checks. The qualified Rust analyzer confirms 672 solver and 1568 scalar paired cores. Each arm's rho and BSGS recover 192/192 measured targets; bounded generic signed-two-sum IC B32/cap10000 recovers 0/192. See the [completed report and timing table](reports/run-20261130T1807Z/REPORT.md), [inspected three-page PDF](reports/run-20261130T1807Z/report.pdf), and [exact provenance](reports/run-20261130T1807Z/endpoint-evidence.json). These are descriptive L0 clocks, not admitted timing or a causal conductor comparison.

The original segment remains immutable CENSORED record1706 at its declared1800-second cap: native124,4080complete rows and expected interruption stderr. The successor validates and retains3864rows from rounds0--3, preserves216partial rows without reuse, and repeats the entire incomplete round. All remaining three measured rounds and both GP checks pass. The panel pools observations across two processes; no uninterrupted runtime is invented. See the unchanged [censored-run PDF](reports/run-20261130T1706Z/report.pdf). Field2 remains prepared/qualified and not yet measured; its full workload follows under a separately published longer resource cap.

The completed original-field endpoint panel is [preserved unchanged](../rust-compact-endpoints-20261130/reports/run-20261130T1539Z/REPORT.md). The source-linked [global normalized-cover/dual/End argument](../rust-compact-global-certificate-20261130/REPORT.md) awaits independent mathematical review, and conventional80-bit target Weierstrass coefficients remain uncomputed. The canonical completed conventional crossing/endpoints milestone remains44bits. No certified80 gap, admitted timing, PCC, world-record or full-goal completion is asserted.

Whole raw archives retain qualification, the failed multiline-loader preparation, corrected input qualification, and the resource-censored benchmark. Hashes, byte counts, source/binary/case pins, exact commands/UTC/status, all internal member checks and deterministic repack receipts accompany them. The administrative preflight refusal is included in the failed preparation archive. Owner-authorized whole Git custody is used; no S3 upload is claimed. Python only copies literals/encodings/file identities or lays out figures; all curve arithmetic is GP/Rust and final statistics must use the qualified Rust analyzer.

Reproduce with the frozen [qualification protocol](PROTOCOL.md), [full endpoint protocol](ENDPOINT-PROTOCOL.md), versioned preparation/run scripts and manifests. Extract each whole archive into a fresh common parent and check its internal SHA256SUMS. The report preparers copy exact existing observations; layouts compute no statistical estimates. New fields use j=1mod80, A=(j²+19)/4, p=Aell²−jell+1; source counts and CM-stability are checked rather than inferred from a discriminant alone.

Sources checked (KB unavailable: MCP absent, wrapper127): prior source/native/point/endpoint artifacts, [Sutherland2022 Lecture13 Theorems13.6/13.8](https://math.mit.edu/classes/18.783/2022/LectureNotes13.pdf), and the linked PR6045 global proof's primary sources. No novelty claim.
