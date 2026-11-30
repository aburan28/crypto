# Measured endpoint panel on the checked 44-bit crossing

[pcc:unverified] The native endpoint panel and independent PARI replay completed on the actual checked isogeny endpoints. Prime endomorphism-conductor ratio 12201618579739 (44 bits); field 90 bits, chosen subgroup order 2499571427 (32 bits). The original 80-bit crossing remains open.

[pcc:unverified] All table rows contain 192 separate target solves: 32 distinct public targets across six measured rounds. Warmup and A/A controls are preserved outside this table. Bounded IC exhaustions remain included. Native counts are implementation ledgers; wall observations are L0 unadmitted.

| Model | Method | Recovered | Calls | Adds + doublings median | Wall ms median (L0) | Wall ms IQR (L0) |
|---|---|---:|---:|---:|---:|---|
| E (f=1) | rho | 192 | 192 | 46,078.0 | 128.355 | 86.685–186.486 |
| E (f=1) | cold BSGS | 192 | 192 | 72,622.5 | 220.757 | 200.203–246.787 |
| E (f=1) | bounded IC | 0 | 192 | 335,409.0 | 949.060 | 933.285–976.152 |
| C (f=12201618579739) | rho | 192 | 192 | 42,723.0 | 123.385 | 88.628–183.986 |
| C (f=12201618579739) | cold BSGS | 192 | 192 | 72,622.5 | 222.546 | 200.806–248.413 |
| C (f=12201618579739) | bounded IC | 0 | 192 | 335,410.5 | 947.122 | 931.908–967.953 |
| E isomorphism control | rho | 192 | 192 | 45,756.5 | 128.302 | 76.786–178.715 |
| E isomorphism control | cold BSGS | 192 | 192 | 72,622.5 | 223.301 | 201.957–249.325 |
| E isomorphism control | bounded IC | 0 | 192 | 335,408.0 | 950.086 | 933.278–976.628 |

Scalar multiplication medians from the same native analyzer (192 batches per model/scalar, 64 repetitions per batch):

| Public scalar | E adds + doublings | C adds + doublings | Isomorphic E adds + doublings |
|---|---:|---:|---:|
| 1 | 0.0 | 0.0 | 0.0 |
| 2 | 1.0 | 1.0 | 1.0 |
| 3 | 2.0 | 2.0 | 2.0 |
| 17 | 5.0 | 5.0 | 5.0 |
| 65537 | 17.0 | 17.0 | 17.0 |
| 1073741823 | 58.0 | 58.0 | 58.0 |
| 2499571426 | 48.0 | 48.0 | 48.0 |

Full raw totals include 6762 rows, 2058 solver calls, 1372 native recoveries, 4704 scalar batches and 301056 scalar executions. PARI replays saved solver results and each scalar batch’s final output; it does not separately record every repetition.

Independent replay receipt:

```text
PASS independent endpoint replay: models=3 targets_per_model=32 recovered=1372 scalar_outputs=4704 IC_calls=686 checks=6178
```

Protocol: frozen Rust ce540 backend, actual benchmark checkpoint 1ccee0a62d, one warmup and six measured rounds, three rotated models, matched seeds and duplicate A/A controls; scalar values read from the actual fixture. Rho uses the unchanged native negation walk; BSGS is cold per target. Classical signed two-sum index calculus samples a random-x factor base, projects by the ambient cofactor, retains relation/rank/sampling work and a fixed base size 32 / trial cap 10000. Finite order-41 qualification recovered all 40 nonzero targets with all three methods and passed independent replay (505 checks). Main-panel exhaustions remain failures, not recovered logarithms.

Each main cold solver interval includes target-independent solver setup charged in full to that one target, target work and native recovery verification. Process launch, fixture loading, source instance validation/known-answer construction and separate PARI replay are excluded and preserved separately. This panel does not measure online isogeny transfer of an unknown target: the 32 coordinate cohorts are scalar-derived from the actually checked generator/image pair.

Host AMD EPYC 9V74, local cgroup, CPU4 selected by production isolation helper. Missing CPU/memory PSI caused quiet preflight refusal; PMU/frequency/IPC controls and high-fidelity wall comparison remain unestablished. Native field/group counters and semantic sampling/lookups/rank ledgers are not a full bit-work price. No conductor-causal effect, fastest external solver claim or admitted speed ratio.

[Report PDF](report.pdf), [solver graph](solver-diagnostics.svg), [scalar graph](scalar-counts.svg), [native summary](summary.json), [actual fixture](fixture.json), [curve identities](curve-identities.json), [full checked crossing](../../rust-candidate44-20261130/conductor44-certificate.json). Whole endpoint and analysis archives are beside the study with extraction/hash/exact-repack receipts. Historical certificates and candidate flags remain unchanged snapshots; endpoint evidence is separate. Owner-authorized Git custody; no local S3 upload is asserted.

Sources checked: frozen production rho/BSGS/Mont4 and classical IC source, independent GP checker, prior CM ordinary-order references linked in the study README. Native Rust analyzer computes quantiles at p*(n-1); Python only lays out those recorded values. KB unavailable as recorded; no new novelty or formal proof claim. Full-root release checks remain unestablished. Canonical admitted IC rankings remain unchanged. [pcc:unverified]

Full conventional crossing: actual quotient/three forward images and all three normalized dual compositions/inverse transfers pass independent GP. Source/quotient/dual equations, prime End-conductor certificate and full native/GP archives are linked by the [crossing certificate](../../rust-candidate44-20261130/conductor44-certificate.json). Construction process observations are main2538.466s/probe1359.769s/dual2609.918s, each n1 L0 unadmitted; dual counters1inverse/9products/4reductions/16Newton/48leading cancellations/0general-GCD-fallback. The report includes the [sampled volcano](volcano.svg). Whole endpoint archive218212B exceeds64KiB; existing owner-authorized Git fallback used, no splitting/raw rewriting/upload claim. Shared CI artifact-store mirror access remains unresolved. [pcc:unverified]
