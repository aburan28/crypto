# 40-bit conductor crossing: native endpoint diagnostics

The evaluated prime End-conductor ratio is841409508619 (40bits). Three actual forward images and three normalized dual compositions pass separate PARI checks. Local Rust panel:32 matched targets, three models, seven rounds (one warmup), seven scalar values and64 repetitions per scalar batch;1372 independently replayed recoveries and4704 checked batch outputs. Original80-bit evaluated crossing remains open. [pcc:unverified]

[Source report and exact curve identities](../../research/prime_conductor_gap80_20261031/reports/run-20261130T0457Z/RESULTS.md) · [PDF](report.pdf) · [whole raw archive and receipts](../../research/prime_conductor_gap80_20261031/rust-local-20261130/README.md).

This is an L0 diagnostic outside the admitted IC table. CPU/memory PSI and PMU/frequency/IPC admission are unavailable. Median rho wall observations109.988/108.357ms and BSGS175.526/178.842ms on E/C are unadmitted comparisons; scalar group/field operation counts match across all three models. IC runs exhaust their fixed relation cap on the main subgroup; all40 finite-control targets solve and replay. No fastest-tool, conductor-causal or complete bit-work claim. [pcc:unverified]

Files here are copies of the study report/graphs; generate them from the native analysis and plotting sources under rust-bench-20261130/analysis. No separate research values are computed here.
