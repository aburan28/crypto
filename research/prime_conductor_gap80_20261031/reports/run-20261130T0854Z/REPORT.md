# Qualified reciprocal reduction: six full-map controls

[pcc:unverified] All6240 native generic/preinverse polynomial outputs agree and pass independent PARI replay across8 prime fields, including61/86/127/202-bit coefficients. Each of four reduction/normalization modes passes the frozen18-map/470-point-input/8-negative panel. Six full33-image controls agree exactly with the previously independently checked PARI reference. Generic remains default; CONDUCTOR_POLY_REDUCTION=preinverse enables the opt-in implementation.

| Run, fixed order | Reduction | Observed process seconds (L0) | User seconds | System seconds |
|---|---|---:|---:|---:|
| 1-preinverse | preinverse | 5.868 | 5.651 | 0.190 |
| 2-generic | generic | 6.875 | 6.551 | 0.288 |
| 3-generic | generic | 7.027 | 6.746 | 0.218 |
| 4-preinverse | preinverse | 6.423 | 6.098 | 0.248 |
| 5-preinverse | preinverse | 6.059 | 5.825 | 0.174 |
| 6-generic | generic | 7.094 | 6.824 | 0.222 |

Six observations,3 per mode; no admitted ratio or confidence interval. AMD EPYC9V74,5 online CPUs, local cgroup, PSI/PMU/frequency/IPC admission unestablished. One-time process construction/evaluation/output is timed by Bash; comparator is outside that interval. Fixed order is retained, no discarded warmup. This panel measures degree33555419 construction over p5629830687772387,33 images, scale2/window-block4096/projective-batch64/batch normalization. It does not time an endpoint ECDLP or unknown-target transfer. Original80-bit crossing criterion stays open.

Every run has1 inverse,99 batch modular products,34 denominator reductions and zero GCD/fallback. Each preinverse run records136 Newton divisions/136 monic leading cancellations/zero explicit generic remainders; each generic run records34 explicit general remainders/zero Newton calls. These implementation ledgers do not price full bit work. FLINT2.9 generic remainder already uses divide-and-conquer. Reciprocal reuse does not establish a new asymptotic bound or fastest-tool result.

Native polynomial control includes original3120 small-field cases plus3120 cases over61/86/127/202-bit primes,24 expected API-precondition rejections,2013 Newton calls/2784 generic calls/1852 leading cancellations/1440 initially trivial inputs. Categories are not a disjoint partition. Independent replay-a exits2 because installed GP has no polrem; full failed raw retained. Corrected replay-b uses A%H on exactly the same6240 vectors and unchanged predicates, exits0. All four complete-map modes, generic/preinverse crossed with batch/individual normalization, exit0 with actual mode metadata checked. Six-repeat comparator reuses a prior independently checked reference; no fresh GP run per repeat is claimed.

Source snapshot bf8c54f3bad6e06bbdd564ba9de522d4713cbfc5; panel checkpoint2c5833e47c4fad3e8e94dfb6265d888e0a5578f4. Constructor070c43b78ec3dae493201b7080757c89570174a338e0f9b733e634601597a0c2. Same native bridge094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf. Source/manifests/commands/host/UTC/all stderr/exits/counters and full result coordinates remain in whole raw archives with extracted hashes and exact repacks. BuildA/B/C and focused Clippy with warnings denied pass; full-root release test/runner gate remains unestablished. Owner-authorized Git custody, no local S3 upload claimed.

[Qualified control evidence](../../rust-preinverse-reduction-20261130/qualified-controls.json), [whole panel raw](../../rust-preinverse-reduction-20261130/panel26-a.tar.xz), [all stage archives and source references](../../rust-preinverse-reduction-20261130/README.md), [graph](construction-times.svg), [PDF](report.pdf). Historical proposal PDF remains a pre-execution snapshot.

Sources checked: FLINTv2.9.0 header inline dispatch, mulmod and divrem_newton_n_preinv, linked in the study README/build-custody archive; retained independent PARI and finite-map controls. KB unavailable (wrapper127) as recorded, no novelty claim. New quantitative graph renders recorded process clocks only; canonical IC leaderboard/rankings remain unchanged because timing is unadmitted and the workload is construction.
