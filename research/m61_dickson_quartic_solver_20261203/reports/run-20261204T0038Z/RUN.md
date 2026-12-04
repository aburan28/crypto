# Native Dickson quartic run, 2026-12-04 00:38 UTC

The frozen native coordinate-input F4 panel completed all 13 targets under
its resource caps. Six planted targets each produced one replayed four-column
witness, and seven absent targets produced none. Five absent targets reached
F4 inconsistency; two `B=4` cases refused geometrically because the base had
fewer than four rational columns. The independent Rust verifier ended
`VERIFIER_OK cases=13 censored=0 partial=0`. The frozen B8 planted/miss
partial gates passed before either B16 pair ran.

![Recorded native expanded-input work and charged F4 row equivalents on the
eleven nongeometric targets.](../../figures/native-costs.png){width=85%}

[Editable plotting source](../../figures/plot_costs.py) ·
[SVG graph](../../figures/native-costs.svg) ·
[Raw summary](../../evidence/native_panel/panel_summary.json) ·
[Frozen input manifest](../../PROTOCOL.md) ·
[Native source](../../producer/src/main.rs) ·
[Independent verifier](../../verifier/verify.rs)

## Run identity and envelope

The command form was `python3 run_panel.py <producer> <verifier> <output>`,
using the native release producer, `/tmp/m61_dickson_quartic_verify`, and this
study's `evidence/native_panel` directory. The source froze at `4bac02f36a`.
The producer and verifier SHA-256 values begin `0a405e9de811992b` and
`44c19981d85c3595`, respectively; the full hashes are in the raw summary.
The summary schema is `m61-dickson-quartic-panel/v1`, beginning
`2026-12-04T00:38:37.117422Z` and ending `00:38:41.271368Z`. The workload
is the 13 ordered public coordinate targets in the protocol, with no random
seed. Every child had a 2 GiB address-space limit and a 120 or 180-second
wall cap. The local cloud host exposed five AMD EPYC 9V74 vCPUs, without
CPU pinning or a calibrated timing environment. Rust was 1.100.0.

## Recorded costs and checks

For the `B=8` completed F4 cases the expanded inputs had 201 or 351 terms,
parameter degree 10, and symbolic construction cost 564 or 1,903 recorded
Fp multiplications. The B16 cases had 2,474–3,308 terms, parameter degree 26,
and 51,825–155,654 symbolic Fp multiplications. Their F4 charged row-span
multiplication-equivalent counters were 2,205,871,303–2,208,038,241, with
maximum 2,300 columns and 798–2,193 rows. These counters do not include all
F4 arithmetic, preprocessing, root extraction or substitution. The four B16
producer process wall times were 0.669–0.764 seconds, CPU 1.08–1.28 seconds,
and peak RSS 135–140 MiB. These are descriptive single-process readings, not
a distribution or matched-rho speed ratio. The two geometric B4 refusals
have zero symbolic and F4 work.

All per-target JSON, TSV, raw stdout/stderr, resource/cap receipts, partial
B8 gates and full verifier stream are under
[`evidence/native_panel`](../../evidence/native_panel/). The verifier
independently enumerated exact signed distinct-column four-sums on every
toy base. A separate saved mutation changed one planted witness field; the
same verifier rejected it with `quartic coefficients disagree with (a,b,v)`
([receipt](../../evidence/mutation/verifier_receipt.json)). The same-target
[2+2 run](../run-20261204T0015Z/RUN.md) gives the exact comparator, and
[the results report](../../REPORT.md) states the bounded cost conclusion.
