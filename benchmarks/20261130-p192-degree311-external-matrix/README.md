# Matched native degree-311 evaluator matrix

[Report](REPORT.pdf), [source study and raw records](../../research/p192_fp5_velu_20261129/external/REPORT.md).

Seven map implementations, four affine-addition references, three reuse panels,
nine paired rounds: 594 batches complete, 40 signed fixtures match, 55/66 A/A
controls pass. Every failed timing control remains visible. Signed40 CPU
medians: GMP rational108.751 us, PARI167.550 us, Rust polynomial174.383 us.
Paired GMP/PARI0.651259 and Rust/PARI1.040784, n=9. [pcc:unverified]

Local Xeon8573C CPU0, partial host observability, no L2 or attack-level
admission. Setup and output guards/encoding are explicitly accounted.
No matched-rho reference exists because this is an evaluator component.
