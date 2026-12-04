# Exact 2+2 baseline run, 2026-12-04 00:15 UTC

The frozen 13-coordinate-target pair-table baseline completed with 13 accepted
child receipts, no timeout or refusal. Six planted controls each yielded one
independently replayed four-column witness; seven absent controls yielded none.
The two geometric `B=4` cases had fewer than four rational columns, so their
table and query work was zero. These are selected finite controls, not
relation-yield samples.

![Recorded baseline table and query probes. Each dot is a target; repeated
targets on one base overlap.](../../figures/baseline-probes.png){width=75%}

[Editable plotting source](../../figures/plot_costs.py) ·
[SVG graph](../../figures/baseline-probes.svg) ·
[Raw summary](../../evidence/baseline_panel/baseline_summary.json) ·
[Frozen input manifest](../../PROTOCOL.md) ·
[Standalone baseline](../../baseline/baseline.rs)

## Run identity and envelope

The command form was `python3 baseline/run_all.py <binary> <output>`, with the
arguments `/tmp/m61_dickson_2plus2_baseline` and this study's
`evidence/baseline_panel` directory. The source was frozen at `adad420585`,
and the capped wrapper at `d69c0492a1`. The executable SHA-256 begins
`6a32823adf7adc03`; its complete value is in every raw runner receipt.
The runner receipt is `m61-dickson-quartic-2plus2-runner/v1`, beginning
`2026-12-04T00:15:48.724839Z` and ending `00:15:49.115060Z`. The workload is
the 13 ordered IDs in the protocol, with fixed public target coordinates and
no random seed. A 2 GiB address-space limit and per-child 120/180-second wall
caps applied. This was a local cloud-container run, without CPU pinning or a
calibrated timing environment; operation counts are the principal comparison.

## Recorded costs and checks

For every nongeometric target the program built all signed pair sums, then
probed every signed pair complement, including after finding a witness. The
recorded pairs `(p,B) → (table entries, query probes)` are
`(367,4)→(24,24)`, `(8191,8)→(40,40)`, `(8191,16)→(144,144)`,
`(131071,8)→(24,24)`, and `(131071,16)→(112,112)`; both larger-prime `B=4`
bases are `(0,0)`. Multiple targets on a base have the same deterministic
count. The table and query each cost, respectively, 408, 1,080, 3,888, 840
and 3,920 recorded Fp multiplications on those five nongeometric bases,
including multiplication work inside affine inverse exponentiation. These
are phase counts, and the table is reusable once per base. The baseline's
group-order validation scan is a separate receipt phase. One target per
fixture means no interval or timing distribution is estimated.

All 13 raw per-target JSON, TSV, stdout/stderr, `wait4` resource and exit
receipts are under [`evidence/baseline_panel`](../../evidence/baseline_panel/).
The independently frozen Rust verifier later checked the exact signed
distinct-column truth of all 13 target coordinates. A separate scratch
enumerator also matched every saved baseline tuple and receipt. The native
solver's matching target panel is reported in
[the later run](../run-20261204T0038Z/RUN.md); the study's cost conclusion is
in [the results report](../../REPORT.md). No matched-rho cost or complete
ECDLP run is present.
