# Measured endpoint panel on the checked 42-bit crossing

[pcc:unverified] The native endpoint panel and independent PARI replay completed on the actual checked isogeny endpoints. Prime endomorphism-conductor ratio 3124112184107 (42 bits); field 86 bits, chosen subgroup order 2172037831 (32 bits). The original 80-bit crossing remains open.

[pcc:unverified] All table rows contain 192 separate target solves: 32 distinct public targets across six measured rounds. Warmup and A/A controls are preserved outside this table. Bounded IC exhaustions remain included. Native counts are implementation ledgers; wall observations are L0 unadmitted.

| Model | Method | Recovered | Calls | Adds + doublings median | Wall ms median (L0) | Wall ms IQR (L0) |
|---|---|---:|---:|---:|---:|---|
| E (f=1) | rho | 192 | 192 | 41,946.5 | 113.568 | 72.483–174.054 |
| E (f=1) | cold BSGS | 192 | 192 | 67,870.0 | 207.093 | 185.070–232.852 |
| E (f=1) | bounded IC | 0 | 192 | 335,650.0 | 926.054 | 907.384–955.854 |
| C (f=3124112184107) | rho | 192 | 192 | 37,853.0 | 108.808 | 76.344–171.983 |
| C (f=3124112184107) | cold BSGS | 192 | 192 | 67,870.0 | 205.422 | 183.460–231.595 |
| C (f=3124112184107) | bounded IC | 0 | 192 | 335,648.5 | 925.943 | 905.294–951.851 |
| E isomorphism control | rho | 192 | 192 | 44,306.0 | 124.266 | 77.702–176.701 |
| E isomorphism control | cold BSGS | 192 | 192 | 67,870.0 | 203.758 | 184.971–230.233 |
| E isomorphism control | bounded IC | 0 | 192 | 335,649.5 | 925.559 | 908.876–956.518 |

Scalar multiplication medians from the same native analyzer (192 batches per model/scalar, 64 repetitions per batch):

| Public scalar | E adds + doublings | C adds + doublings | Isomorphic E adds + doublings |
|---|---:|---:|---:|
| 1 | 0.0 | 0.0 | 0.0 |
| 2 | 1.0 | 1.0 | 1.0 |
| 3 | 2.0 | 2.0 | 2.0 |
| 17 | 5.0 | 5.0 | 5.0 |
| 65537 | 17.0 | 17.0 | 17.0 |
| 1073741823 | 58.0 | 58.0 | 58.0 |
| 2172037830 | 45.0 | 45.0 | 45.0 |

Full raw totals include 6762 rows, 2058 solver calls, 1372 native recoveries, 4704 scalar batches and 301056 scalar executions. PARI replays saved solver results and each scalar batch’s final output; it does not separately record every repetition.

Independent replay receipt:

```text
PASS independent endpoint replay: models=3 targets_per_model=32 recovered=1372 scalar_outputs=4704 IC_calls=686 checks=6174
```

Protocol: frozen Rust ce540 backend, actual benchmark checkpoint 0135ce515a, one warmup and six measured rounds, three rotated models, matched seeds and duplicate A/A controls; scalar values read from the actual fixture. Rho uses the unchanged native negation walk; BSGS is cold per target. Classical signed two-sum index calculus samples a random-x factor base, projects by the ambient cofactor, retains relation/rank/sampling work and a fixed base size 32 / trial cap 10000. Finite order-41 qualification recovered all 40 nonzero targets with all three methods and passed independent replay (505 checks). Main-panel exhaustions remain failures, not recovered logarithms.

Each main cold solver interval includes target-independent solver setup charged in full to that one target, target work and native recovery verification. Process launch, fixture loading, source instance validation/known-answer construction and separate PARI replay are excluded and preserved separately. This panel does not measure online isogeny transfer of an unknown target: the 32 coordinate cohorts are scalar-derived from the actually checked generator/image pair.

Host AMD EPYC 9V74, local cgroup, CPU4 selected by production isolation helper. Missing CPU/memory PSI caused quiet preflight refusal; PMU/frequency/IPC controls and high-fidelity wall comparison remain unestablished. Native field/group counters and semantic sampling/lookups/rank ledgers are not a full bit-work price. No conductor-causal effect, fastest external solver claim or admitted speed ratio.

[Report PDF](report.pdf), [solver graph](solver-diagnostics.svg), [scalar graph](scalar-counts.svg), [native summary](summary.json), [actual fixture](fixture.json), [curve identities](curve-identities.json), [full checked crossing](../../rust-candidate42-20261130/conductor42-certificate.json). Whole endpoint and analysis archives are beside the study with extraction/hash/exact-repack receipts. Historical certificates and candidate flags remain unchanged snapshots; endpoint evidence is separate. Owner-authorized Git custody; no local S3 upload is asserted.

Sources checked: frozen production rho/BSGS/Mont4 and classical IC source, independent GP checker, prior CM ordinary-order references linked in the study README. Native Rust analyzer computes quantiles at p*(n-1); Python only lays out those recorded values. KB unavailable as recorded; no new novelty or formal proof claim. Full-root release checks remain unestablished. Canonical admitted IC rankings remain unchanged. [pcc:unverified]
