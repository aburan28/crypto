# Native five-column supplied-section control run

Run `20261204T0309Z-m61-dickson-m5-controls` completed on 2026-12-04 UTC.
The single local panel produced eight independently replayed toy control
receipts: four planted five-column sums and four absent-target **truth
controls**. The separate verifier accepted all eight receipts and its own
eight geometry controls. Five one-field transcript mutations were refused
for the intended target, verdict, section, quintic or leaf mismatch.
These are supplied-section and exhaustive-toy-truth checks. No solver was
given only target coordinates to find section parameters or certify a miss.

**Historical diagnostic status.** The native arithmetic ran through
`run_controls.py`, a Python experiment harness. This violates the
repository's [implementation-language rule](../../../../AGENTS.md), which
prohibits Python orchestration for cryptographic research. Preserve the
source-frozen raw receipts and independent replay as diagnostic evidence,
but do not admit this run as a compliant native measurement or use its
timings and counters for an algorithmic performance claim. A fresh run
with a source-frozen native runner, the same paired inputs and independent
checks remains pending; it needs its own benchmark record and receipts.

## Frozen source, command and host

The [protocol](../../PROTOCOL.md) and the committed
[producer](../../control/producer.rs), [independent verifier](../../control/verifier.rs)
and [runner](../../run_controls.py) were source-frozen at
`720d8c8414b53b02973466f1c75d35c153defb05` before this run. Their
SHA-256 values are pinned in the [raw panel summary](../../evidence/native_controls_local_20261204T0310Z/panel_summary.json).
The release binary digests were:

```text
producer d6b80f30fb8ea920fdced3f24797f438fe08eecf76947a91fd21e4218fa98a38
verifier 9e395c9ca84043ac3d37bbdf834521be58ab5d1cb4a810cc4a053dbcfe154b82
```

Both were compiled with Rust 1.100.0, `rustc -O -D warnings`.

The open-before-run [benchmark record](../../../../benchmarks/records/20261204T0309Z-m61-dickson-m5-controls.json)
launched one fixed panel through:

```text
python3 research/m61_dickson_m5_20261204/run_controls.py \
  /tmp/m5-section-producer /tmp/m5-section-verifier \
  research/m61_dickson_m5_20261204/evidence/native_controls_local_20261204T0310Z
```

The record reports a 2.36 s wrapper wall time and exit zero. The host was a
shared 5-vCPU AMD EPYC 9V74 Cloud machine running Linux 6.18.64; this was a
local EKS-backend deviation, so process wall and CPU values are diagnostics.
Each child had a 2 GiB `RLIMIT_AS`, one Rayon/OpenMP thread, and a 120 s
deadline at B8/B16 or 180 s at B32. Control, verifier and mutation calls
used 600 s deadlines. There was one process per cell, no repeated timing
sample and no measured uncertainty interval. The deterministic norm-one
torus Cayley seeds were `a=4` at p8191 and `a=5` at p131071; each receipt
records one seed trial. No random stream or adaptive fixture selection ran.

## Exact controls and charged phase counters

The producer generated the Dickson base from the torus and enumerated every
signed five-distinct-column tuple for the frozen targets. The separate
verifier scanned x values directly, counted the group order, enumerated
truth with a Jacobian law, reconstructed the supplied section independently, and
formed its quintic as the product of five leaf-root factors. Its
`--controls` mode also rejected the repeated-column construction and
checked the direct-base branch. The exhaustive x scan belongs to
**validation**, not to the proposed coordinate-query algorithm.

| Field `p`; Dickson `B` | Rational columns `L` | Signed tuples checked per target | Distinct nonidentity target sums | Root/base Fp mul calls per cell | Exhaustive truth Fp mul calls per cell |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8191; 8 | 5 | 32 | 32 | 424 | 3,972 |
| 8191; 16 | 9 | 4,032 | 3,488 | 644 | 499,972 |
| 131071; 16 | 8 | 1,792 | 1,792 | 760 | 279,556 |
| 131071; 32 | 11 | 14,784 | 14,370 | 1,256 | 2,306,308 |

For each base, the planted target had exactly one signed five-column
tuple and the paired absent target had zero. Their root and exhaustive
truth counters agreed because the enumerator did not stop at the planted
witness. The absent-target check is an exact small-field truth census,
not a measured complete coordinate-search miss.

| Planted cell | Supplied section and replay Fp mul calls | Dickson quotient Fp mul calls | Producer wall, ms | Paired absent producer wall, ms |
| --- | ---: | ---: | ---: | ---: |
| p8191/B8 | 522 | 135 | 7.240 | 21.264 |
| p8191/B16 | 527 | 180 | 46.734 | 24.752 |
| p131071/B16 | 599 | 180 | 7.169 | 6.315 |
| p131071/B32 | 604 | 225 | 24.432 | 24.470 |

The multiplication figures are recorded producer `Field` calls, including
multiplications inside exponentiation and inversion. The corresponding
addition and inversion counts remain in each [raw TSV](../../evidence/native_controls_local_20261204T0310Z/).
The editable [graph source](../../figures/plot_controls.py) plots
multiplication phases in the [quantitative graph](../../figures/control-costs.svg).
The plotted values have one process per cell and no error interval. The
`truth_group_calls` field counts five calls per enumerated tuple;
`section_replay` makes further group calls that are **not** exposed as a
separate group-call counter, although its field work is within
`section_*`. Thus this receipt is not a complete group-operation ledger.
The producer's `order` field is a frozen expected value checked by the
verifier's O(p) scan, rather than a producer-metered order census.

![Recorded control phases. Left: root/base setup and exhaustive toy truth;
right: supplied-section and quotient work for planted cells. Each bar is
one local process, with no repeated-trial interval. Run
`20261204T0309Z-m61-dickson-m5-controls`.](../../figures/control-costs.png){ width=94% }

## Independent rejection and interpretation

The raw [panel summary](../../evidence/native_controls_local_20261204T0310Z/panel_summary.json)
records ten successful control/case calls, eight successful verifier
replays, and five mutation calls with return code 1. The mutation stderr
files identify the intended refusals: changed target x, changed verdict,
changed section b, changed quintic q0 and changed first witness x. Source
and binary digests, per-call stdout/stderr hashes, 2 GiB caps, one-thread
settings and all case deadlines reconcile with the frozen receipts.
The [experiment export](../../evidence/native_controls_local_20261204T0310Z/experiment-export.json)
records eight planned, attempted and completed control cells; no cell was
excluded or censored. The open-before-run benchmark record pins the run ID
and the raw-file custody.

The graph compares setup, exhaustive validation and supplied-section
components only. The frozen next experiment must build a **coordinate-only**
four-parameter quintic solver, include failures, and compare it with the
matched exact 2+3 baseline. No per-query `Õ(B)` law, M61 search, relation
rank, target descent or matched-rho cost was measured here.
