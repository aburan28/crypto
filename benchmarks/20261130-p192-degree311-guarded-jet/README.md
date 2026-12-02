# Guarded polynomial-jet coordinate results

Actual P192 R6 base-core calls changed from938M/934A/1I to645M/632A/1I,
with full-y scaling and both guards retained separately. The tiny toy regressed:
finite14M/10A to29M/16A and poles2M/2A to4M/4A. These are arithmetic calls,
not an equivalent CPU-cost ratio.

All three original/fresh coordinate modes and strict comparisons passed; all
eight corrupted-copy comparisons rejected. An extra wrong-derivative R6 image
stayed on the codomain and failed exact signed equality. It costs645M/633A/1I
plus its scale, guards, generic reference and separately declared controls.
Five actual CM carrier points retain the scalar/matrix square; full-order
scalar extraction and cheap same-curve action remain open.

- [Results and full costs](../../research/p192_degree311_guarded_jet_20261130/RESULTS.md)
- [Results PDF](RESULTS.pdf) and [reproduction PDF](RUN.pdf)
- [Run instructions](../../research/p192_degree311_guarded_jet_20261130/RUN.md)
- [Native output/archive hashes](../../research/p192_degree311_guarded_jet_20261130/publication/RESULT_INPUTS.sha256)
- [Record1815Z](../records/20261130T1815Z-p192-degree311-guarded-jet.json)

External performance comparison was not run. Timings are descriptive workflows,
with no A/A, L2, GAE or matched-rho admission. Shared arithmetic and opaque
internals remain explicit. Local/Git custody applies; artifact credentials fail.
