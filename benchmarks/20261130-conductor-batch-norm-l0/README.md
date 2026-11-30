# Batched conductor norm control

Both native strategies reproduce the complete33-point degree33555419 map
against its prior independent PARI reference. Inverse calls34→1; batch adds99
modular products and34 denominator reductions. Both frozen18/470/8 panels
pass; nonunit fallback is exercised. Fixed-order single-run observations
8.207/6.597seconds are L0 unadmitted, not an established speed ratio.
Original80-bit evaluated crossing remains open. [pcc:unverified]

[Source report](../../research/prime_conductor_gap80_20261031/reports/run-20261130T0607Z/REPORT.md)
· [PDF](report.pdf) · [protocol/source/raw](../../research/prime_conductor_gap80_20261031/rust-batch-norm-20261130/README.md).
The native implementation remains Rust/Mont4/FLINT2.9. Different primitive
costs and all setup/memory/excluded checks are described in the report.
This diagnostic sits outside the admitted IC/performance tables.
