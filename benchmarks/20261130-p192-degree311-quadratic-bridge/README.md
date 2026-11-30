# Degree311 quadratic-input compatibility

All 48 toy extension-field points agree with direct Vélu. The actual Round72
shift and signed translations pass the P192 coordinate checks. Actual-shift
calls: 947 multiplication, 938 addition, one inversion, including curve guards.
Call types have different costs; these are not group-addition equivalents.
Fresh O2 semantic replay passes and four deliberate mutations reject.

[Results PDF](RESULTS.pdf), [run report](RUN.pdf),
[study and raw data](../../research/p192_degree311_quadratic_bridge_20261130/README.md).
Xeon8573C, local CPU0, no dedicated occupancy monitor, no L2 admission.
Timing is descriptive only; supplied-kernel discovery is unpriced.
This component record makes no admitted IC-ratio or endpoint-extraction claim.
Public transport and source/codomain Round72 extraction remain the next work.
