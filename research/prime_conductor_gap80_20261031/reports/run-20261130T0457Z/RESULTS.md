# Completed 40-bit crossing and endpoint diagnostics

Prime End-conductor ratio **841409508619 (40 bits)**. Actual quotient, three forward images and three normalized dual compositions pass independent PARI checks. Original80-bit evaluated crossing remains open. [pcc:unverified]

The figures and PDF use native Rust summary.json; analysis source/lock and all raw records are retained. Warmup/A/A are excluded from the table; each row has192 measured calls (32targets ×6rounds). All wall values are **L0 unadmitted**. IC exhausted calls are included. [pcc:unverified]

| Model | Method | Recovered /192 | Native adds+doublings median | Wall ms median (L0) |
|---|---|---:|---:|---:|
| E maximal | rho | 192 | 42,887.0 | 109.988 |
| E maximal | BSGS | 192 | 64,040.5 | 175.526 |
| E maximal | bounded IC | 0 | 334,966.0 | 857.203 |
| C nonmaximal | rho | 192 | 42,586.5 | 108.357 |
| C nonmaximal | BSGS | 192 | 64,040.5 | 178.842 |
| C nonmaximal | bounded IC | 0 | 334,970.0 | 855.182 |
| E isomorphism | rho | 192 | 45,945.0 | 117.229 |
| E isomorphism | BSGS | 192 | 64,040.5 | 176.675 |
| E isomorphism | bounded IC | 0 | 334,964.5 | 854.472 |

[Report PDF](report.pdf) · [solver plots](solver-diagnostics.svg) · [scalar counts](scalar-counts.svg) · [crossing diagram](volcano.svg).

Counts are native implementation ledgers, with semantic counters for unpriced work. Missing PSI and unestablished PMU/frequency/IPC prevent high-fidelity wall admission. No conductor-causal, complete bit-work, fastest-tool or online unknown-target transfer claim. Models1/2 were generated from the checked generator image using known public scalars; the new32 targets were not individually passed through the expensive isogeny evaluator. Full details and inputs are in the protocol at ../../rust-local-20261130/README.md. [pcc:unverified]

The original202-bit field/80-bit prime/33-point source passed independent validation, but the optimized60second map attempt exited124 without quotient/images. Prior failures are retained; no impossibility claim. [pcc:unverified]

Curve identities (unchanged production ICV1 generator; End conductors supplied separately by the companion certificate):

- `maximal`: `ICV1:fp-3539849805971493766927187:841409508617:3539849805970652357418571:3539849805971493766042451:unk:unk:r:f80ae717da15`; End conductor `1`.
- `nonmaximal`: `ICV1:fp-3539849805971493766927187:841409508617:3539849805970652357418571:3330217813859291170076336:unk:unk:r:c1a76cc6e78f`; End conductor `841409508619`.
- `maximal_iso2`: `ICV1:fp-3539849805971493766927187:841409508617:3539849805970652357418571:3539849805971493766042451:unk:unk:r:cfddba17df2a`; End conductor `1`.

Canonical IC leaderboard/time rankings remain unchanged: these are L0 diagnostics. The dedicated progress metric tracks the actually evaluated40-bit End-ratio separately from parameter-only Frobenius conductors. Git checkpoints are owner-authorized; no local S3 upload is asserted.

Sources and raw evidence: ../../rust-local-20261130/conductor40-certificate.json; endpoint-bench-a.tar.xz and extraction/repack receipts; rust-bench-20261130 source/lock/manifests; separate PARI check scripts. Independent replay uses a different arithmetic engine on the same host, not a separate external auditor. [pcc:unverified]
