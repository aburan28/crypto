# Quartic codomain order check on the full census (all 1973 non-degenerate kernels, p = 53 to 97): validation report

Role: validator agent. Date 2026-12-16. Branch `claude/g3-quartic-full-census-179738322510410`, draft PR #8430. Every number is `[pcc:unverified]`: one session, one implementation of the builder, no second reader. Public toy parameters only (the 1000 census curves, 53 <= p <= 97). This report extends `REPORT.md` (600 sampled kernels, 2026-12-05) and is read with `DESIGN.md` and `DESIGN_FULL.md` (frozen before the run).

Commits: design `098afec30f` (frozen, pushed before any run); pre-run amendment `f84c2d3e56` (the run executed at this head: `results_full/provenance.txt` `git_head`, `git_status_crate_porcelain_lines: 0`); primary results `1962926d37`; rerun artifacts `1f226c9a18`. Binary sha256 `33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1`: copied and hashed at dispatch before anything rebuilt it, equal to the 600-kernel run's recorded binary, and a rebuild from the committed sources into a scratch target directory gives the same sha256. `sha256sum -c SOURCES_FULL.sha256` reports 29 of 29 files OK (source, scripts, manifests). `[pcc:unverified]`

## 1. Disposition

**validated, for all 1973 non-degenerate census kernels, for the codomain Jacobian's characteristic polynomial only.** The plane quartic X over F_p built by the crate has `P_X = P_J` on 977 of 977 kernels with census label jac (+1) and `P_X = P_J(-T)` on 996 of 996 kernels with label twist (-1). Build failures 0, gate failures 0, uninformative kernels (`P_J = P_J(-T)`) 0, mismatches 0. The 600 kernels of the earlier run reproduce byte-identically (600 of 600 lines); the other 1373 kernels are new data and pass 1373 of 1373. The rerun is byte-identical on 41 of 41 compared items. `[pcc:unverified]`

Separately, the 27 kernels labelled `degenerate` (`val = 0`): the unchanged builder returns the status `vanishing_even_theta (hyperelliptic codomain)` on 27 of 27 and builds no quartic (section 4). Recorded verbatim; not read as a label error and not scored pass or fail.

Scope limit kept: codomain order only. No isogeny was evaluated on any point or divisor, the crate has no map from J(C) to Jac(X), nothing was transferred, and no step needed one. `[pcc:unverified]`

## 2. Result

Rows below are recomputed by `full_report.py` from the raw rows (Python, own Newton identities) and agree with the crate's `analyze` summary on 20 of 20 per-stratum lines and with `check.py` per prime. All 1973 kernels are informative.

| p | p mod 4 | jac n | jac pass | twist n | twist pass | built | mismatch |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 53 | 1 | 101 | 101 | 94 | 94 | 195 | 0 |
| 59 | 3 | 108 | 108 | 89 | 89 | 197 | 0 |
| 61 | 1 | 100 | 100 | 97 | 97 | 197 | 0 |
| 67 | 3 | 105 | 105 | 93 | 93 | 198 | 0 |
| 71 | 3 | 79 | 79 | 118 | 118 | 197 | 0 |
| 73 | 1 | 85 | 85 | 112 | 112 | 197 | 0 |
| 79 | 3 | 96 | 96 | 102 | 102 | 198 | 0 |
| 83 | 3 | 101 | 101 | 98 | 98 | 199 | 0 |
| 89 | 1 | 104 | 104 | 93 | 93 | 197 | 0 |
| 97 | 1 | 98 | 98 | 100 | 100 | 198 | 0 |
| all | | 977 | 977 | 996 | 996 | 1973 | 0 |

Strata (informative, pass, mismatch): primary primes 53, 59, 61: 589, 589, 0; extension primes 67 to 97: 1384, 1384, 0; p = 1 mod 4 (factor chi_p(-1) = +1, not exercised): 984, 984, 0; p = 3 mod 4 (factor chi_p(-1) = -1, exercised): 989, 989, 0. Under the opposite convention kappa = +1 every label at the five p = 3 mod 4 primes would flip and fail, so 989 of 989 kernels there would not pass (the swap control restricted to those primes). `#Jac(X)(F_p) = P_X(1)` equals the label's prediction on 1973 of 1973 kernels (jac: `#J`, prime on 977 of 977; twist: `P_J(-1)`, prime on 210 of 996). `nsign` is 64 on 1973 rows and `nstab` is 1 on 1973 rows. Distinct curves 1000. `[pcc:unverified]`

Bounds on the per-kernel label error rate (mismatches among informative kernels; zero observed, so the upper end is the statement). The run covers the whole census, so on these 1973 kernels the count is exact; the intervals are indicative for other draws of the same procedure, and the two kernels of a curve and the curves of one prime are not independent. `[pcc:unverified]`

| subset | mismatches / n | Clopper-Pearson 95% | Wilson 95% |
|:--|--:|:--|:--|
| all ten primes | 0 / 1973 | [0, 0.00187] | [0, 0.00194] |
| label jac | 0 / 977 | [0, 0.00377] | [0, 0.00392] |
| label twist | 0 / 996 | [0, 0.00370] | [0, 0.00384] |
| p = 1 mod 4 | 0 / 984 | [0, 0.00374] | [0, 0.00389] |
| p = 3 mod 4 | 0 / 989 | [0, 0.00372] | [0, 0.00387] |
| 1373 new kernels alone | 0 / 1373 | [0, 0.00268] | [0, 0.00279] |
| each prime (n = 195 to 199) | 0 / n | [0, 0.01837] to [0, 0.01874] | [0, 0.01894] to [0, 0.01932] |

The 600-kernel report gave 0.0061 (Clopper-Pearson upper) from 600 kernels; the full census gives 0.00187. The per-prime table is `results_full/report/full_tables.txt`.

## 3. Replication arm, gates and controls

- **Replication arm (600 kernels).** The committed `results/run_p*.jsonl` lines (600) compared with this run's lines for the same kernels: 600 byte-identical, 0 different, 0 absent. The per-kernel streams are fixed, so this tests determinism across a rebuilt manifest and a different run layout, not the label.
- **Coverage.** Rows = the 1973 non-degenerate census kernels, each once: 0 missing, 0 extra, 0 whose label, `val`, `c` or `t` differ from the census.
- **Gates** (status ok, C recount equal to census N, `nJ` equal to census and prime, `c = f(t)`, label recomputed from `val` equal to census, `aa` true, X integral and inside the Weil bound): all satisfied on 1973 of 1973. Replay build (fresh streams, second sigma, `t' = t + 1` or `t + 2`): status ok and same N1, N2, N3 as the primary build on 1973 of 1973.
- **Self-tests and known answers (re-run in this run).** `selftest`: 68 passed, 0 failed. `ka47`: 39 of 39 recorded builds reproduced (N1..N3 and `P_X`), 40 of 40 kernel keys. `kacount`: 311 of 311 recorded quartics (p = 17 to 47) give the recorded N and `P_X`.
- **Swapped labels.** 0 of 1973 informative kernels pass under the opposite label (Rust `analyze` and `full_report.py` agree).
- **Perturbed quartic.** 0 of 1973 perturbed quartics reproduce `P_J` or `P_J(-T)`; the label test passes on 0 of 1973. (The perturbed quartic is inside the Weil bound on 1965 of 1973; this is not a gate.)
- **Independent checker** (`check.py`, Python and numpy, no shared code, unchanged, `--n2-every 1`): 0 findings on 1973 rows; `P_J` equals the census-derived characteristic polynomial and `nJ` on 1973; N1 recount by brute force over F_p equal on 1973; N2 recount over F_{p^2} equal on 1973 of 1973 (`results_full/check_py_by_prime.txt`, ten blocks). Mutation tests of the checker (`results_full/checker_mutation.txt`): on the committed rows and on the first 12 new p = 53 rows, a changed coefficient is flagged by the N1 recount, a flipped label by the census-label and label-test findings, a changed N3 by the `P_X` recomputation assertion; 3 of 3 flagged in each set.
- **Compact rows bound to raw rows.** `verify_compact.py`: 1983 checks passed (1973 rows and 10 raw files), 0 failed.
- **Byte-identical rerun.** `results_full/rerun_compare.txt`: IDENTICAL on `run_p*.jsonl` (10), `ka47_builder.jsonl`, `kacount.txt`, `selftest.txt`, `summary.txt` and on the 27 degenerate-arm kernels (exit code, run row, untimed stderr): 41 identical, 0 different. See section 6 for the container restart during this rerun.
- **Sec. 5a band.** Not applicable: no rho, index-calculus or cost comparison is made. `[pcc:unverified]`

## 4. Degenerate arm: what the builder does on the 27 `degenerate` kernels (verbatim)

Each kernel ran in its own process of the unchanged binary (`degenerate_arm.sh`, one single-kernel manifest each). All 27: process exit code 0; builder status `vanishing_even_theta (hyperelliptic codomain)`; `nsign` 0, `nstab` 0; no quartic G, no counts, no replay or perturbation (those need a built quartic); stderr holds only the timing line. The C-side recount is consistent on all 27 (`NC_equals_census`, `nJ_equals_census`, `nJ_prime`, `J_integral`, `J_weil`, `c_ok`, `aa`, and `label_recomputed = degenerate`: 27 of 27 each). They are 27 distinct curves: p = 53: 5, 59: 3, 61: 3, 67: 2, 71: 3, 73: 3, 79: 2, 83: 1, 89: 3, 97: 2. The full per-kernel record (prime, curve, kernel L, exit code, stdout, stderr and the row) is `results_full/degenerate_verbatim.txt`; the rerun gives the same exit codes, rows and untimed stderr on 27 of 27. The builder reads no label; the status text is its own. No pass or fail is assigned and nothing here is interpreted as a label error: a `degenerate` label (`val = 0`) makes no prediction about `P_X` that a point count could test. `[pcc:unverified]`

## 5. Requirements and evidence

| Requirement of the dispatch | Result | Evidence (under `validation/quartic-codomain/`) |
|:--|:--|:--|
| Frozen design addendum committed and pushed before the first run | done: `098afec30f`, amendment `f84c2d3e56` before the run (run start 2026-12-16T01:17:49Z) | `DESIGN_FULL.md`, `results_full/provenance.txt` |
| Sample = all 1973 non-degenerate kernels | done: 977 jac + 996 twist, 0 missing | `sample_full/`, `results_full/report/full_tables.txt` |
| 27 degenerate kernels reported separately, verbatim | done: 27 of 27 status `vanishing_even_theta (hyperelliptic codomain)` | `results_full/degenerate_verbatim.txt` |
| Reuse or recompute the 600; replication arm | recomputed all; 600 of 600 byte-identical | `results_full/report/full_tables.txt` |
| Self-tests, gates, swap and perturbation controls, independent checker, byte-identical rerun | done; counts in section 3 | `results_full/selftest.txt`, `ka47.txt`, `kacount.txt`, `summary.txt`, `extra.txt`, `check_py_by_prime.txt`, `checker_mutation.txt`, `rerun_compare.txt` |
| Any mismatch reported and localised before conclusions; exact and Wilson bounds | no mismatch to localise; bounds in section 2 | `results_full/report/full_tables.txt` ("failures, mismatches and build failures": none) |
| Codomain order only; no isogeny on points | kept | section 1; crate unchanged |
| Large files below 64 KiB; hashes listed | done: raw rows gitignored, sha256 below, compact rows committed | `results_full/report/compact_p*.tsv`, `raw_files.sha256` |
| Resume checkpoint in S3 before the run | not done: blocked (section 6) | `DESIGN_FULL.md` section 9 |
| Tag numbers `[pcc:unverified]`, `lint-prose`, session log, normal pushes | done (lint output in the final summary) | `docs/session-logs/2026-12-16.md` |

## 6. Deviations and disclosures

- **Container restart during the rerun.** The session's container restarted at about 03:37 UTC on 2026-12-16 while the rerun was on p = 83; that background task was lost. `resume_rerun.sh` finished p = 83, 89, 97 with the same binary check, `run` command lines and `analyze`, then the degenerate arm was rerun whole. The primes 53 to 79 of the rerun and the controls were written before the restart. Evidence: `results_full/rerun_provenance.txt` (resume note), `results_full/rerun_wall.txt`; the partial p = 83 stderr log is kept locally and is gitignored. The primary run was not affected.
- **Branch merge.** `origin/main` was merged into the branch (merge commit `16d4483110`, normal merge, no force push) so that the same-day session log, which another session had already created on main, is shared history rather than an add/add conflict; the one conflict, in `docs/ACTIVE.md`, was resolved by keeping both sides (the merged file equals main's plus this task's line).
- **Pre-run amendment.** `run_full.sh` first counted its own `provenance.txt` as an untracked file in the dirty-tree line; fixed before any run (commit `f84c2d3e56`, noted in `DESIGN_FULL.md` section 9).
- **Added after the freeze** (not in `SOURCES_FULL.sha256`): `mutation_test_full.sh` (the mutation test with the path of the new rows), `resume_rerun.sh`, `verify_compact.py`. None of them touches the binary, the manifests or the run scripts.
- **Large files.** Not committed (gitignored): `results_full/run_p*.jsonl` (about 142 KB each), `results_full/pp/`, `results_full/degenerate/`, `results_full_rerun/`. The artifact store was not used (no upload credentials in this session). sha256 of the raw files (primary run and rerun equal):

```
99c53b36673a26ae9d73b692e3841a67a6710991bd74c87ba9b9f3eb7bc4b59c  run_p53.jsonl
6c377fdd4e254c3ef0a5d555236ffafd127b80a3b63821fad516bf4378ab375f  run_p59.jsonl
d50a1cf003cffaffc995acfe57b8da852405384b256ed59792b65c3a346f0b01  run_p61.jsonl
20a9af1282f453749feabadf1a4c78985a945fea39817808315ba797ea560ea8  run_p67.jsonl
24abd2983af42520d5db1608ef8fcc3048ec96977c8e1e3655178f2dac57bdad  run_p71.jsonl
3e721e8325055fef8e8f273f0d718f95b5ed57efa0340cd797f438c33f972f87  run_p73.jsonl
0339ea1f08ca9ef1881c7ee1fa254db222c46c2a0810371fa3718e1c8f041f9f  run_p79.jsonl
ebf76e0008cc0088427fa7a42ec696984d61bf4ab9a60b5503a58513e1a47b13  run_p83.jsonl
b99af56584230c34fefaded59f01dbfec26ec4b3cdbe3236d936672071c4b2cd  run_p89.jsonl
337e2283bdb5a2fb4c74ad14e7f115111f11ab6c4bd09761bb070d48edbde9e6  run_p97.jsonl
```

  Regenerate with `./run_full.sh results_full primary` (about 74 minutes of `run` on 4 cores; the ten per-prime wall times sum to 4432 s, `results_full/wall.txt`; no timing claim is made).
- **Resume checkpoint not made.** `scripts/checkpoint.sh gate`: "checkpoint: no way to upload: no AWS profile 'ecc-challenges-new', no CHECKPOINT_UPLOAD_TOKEN, no /root/.config/checkpoint/upload-token". `.resume/RESUME.md` in this worktree belongs to another task and was left untouched; the handoff is `DESIGN_FULL.md` plus the session log, committed and pushed before the run. No benchmark record (validation computation, no timing claim).
- **Prior knowledge.** The 600-kernel run was known to pass 600 of 600 when this design was written; the 1373 kernels not in it are the new test.

## 7. Shared-specification caveat and what was not checked

Common-mode with the lab and the census: the theta product table, Jacobi derivative table, Riemann relation table, kernel S = 001000, the sigma relabelling, the even model, the stable-key order defining kernel index L, and Riemann's quartic. A mistake in any of these that still gives an F_p quartic with `P_X` in {`P_J`, `P_J(-T)`} would not be seen. Independent here: the Rust code, the language, the field arithmetic, the point counter, the Python recount of N1 and N2, and the measured outcome (a point count that never reads the label). `[pcc:unverified]`

Not checked: smoothness of each quartic over the algebraic closure; that Jac(X) is the quotient by the intended kernel and not another isogenous variety (red-team R11; `P_X = P_J` is necessary, not sufficient); N3 by a second implementation (the checker recounts N1 and N2 only; N3 enters `P_X` and is reproduced by the replay build and by the byte-identical rerun); the census curves are one population (irreducible septic, prime order), so nothing is said about other curves, about primes above 97, about the 5-3 Frobenius type, or about the map on points. The census labels' own derivation (`chi_p(-1)` convention, red-team R5) is supported at the five p = 3 mod 4 primes of this census and is not derived here. `[pcc:unverified]`

## 8. Relation to the red-team findings and suggested ERRATA entry

R4: the explicit-quartic detector now covers every non-degenerate census kernel at 53 <= p <= 97, and the labels pass it on 1973 of 1973. R5: the `kappa_p = chi_p(-1)` convention is supported at 989 of 989 kernels at the five p = 3 mod 4 primes; nothing derives it and nothing is said above p = 97. R7: this tests a consequence of the labels, not the `val` values (that is `validation/sl-replay/`). R11 unchanged. `[pcc:unverified]`

Suggested text for `research/g3_affine_isogeny_points_20261202/ERRATA.md` (not applied here; the file is outside the task scope and may be pinned): "E6 (2026-12-16): E5's sample is extended to the full census. `validation/quartic-codomain/REPORT_FULL.md` (`[pcc:unverified]`): the explicit plane-quartic point count (codomain order only; no isogeny on points) matches the census label on 1973 of 1973 non-degenerate kernels (977 jac give `P_X = P_J`, 996 twist give `P_X = P_J(-T)`), 1000 curves, ten primes; the 1373 kernels outside the earlier sample pass 1373 of 1373; the 600 sampled kernels reproduce byte-identically. The 27 degenerate kernels return the builder status `vanishing_even_theta (hyperelliptic codomain)` (recorded, not scored). The limits of E5 stand: lab-common specification, and `P_X = P_J` being necessary but not sufficient for the intended quotient (R11)."
