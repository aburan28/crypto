# Native degree-311 resultant diagnostic

The exact short-Weierstrass FLINT resultant passes P-192 qualification,
but is slower at degree 311: on the admitted six-point panel its paired
CPU time is 34.324512 times GMP rational and 22.827680 times PARI (n=9).
All 432 measured batches complete; 30/48 A/A controls pass. All failures
are retained. This is a local component diagnostic outside admitted IC
tables, with no matched-rho or L2 claim. [pcc:unverified]

- [Full report](RESULTS.pdf) and [Markdown](RESULTS.md).
- [Study, native source, exact raw data and audit](../../research/p192_fp5_velu_20261129/resultant/).
- [Prospective protocol](../../research/p192_fp5_velu_20261129/resultant/PROTOCOL.md).
- [Benchmark record](../records/20261130T0055Z-p192-degree311-resultant.json).

These are copies generated from the study; the source-freeze report and
prior matrix remain immutable. No speed result is inferred for other
degrees or a complete E4 walk. Round-72 extraction remains open.
