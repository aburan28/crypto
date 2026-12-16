# Design addendum (frozen before the first full-census run): quartic codomain order check on all 1973 non-degenerate census kernels

Standing: every number and statement here is `[pcc:unverified]` (one session, one implementation of the builder, no second reader of the builder). Role: Validator. Date 2026-12-16. Branch `claude/g3-quartic-full-census-179738322510410`, draft PR #8430. This file extends `DESIGN.md` (frozen 2026-12-05) and changes none of its sections except section 5 (the sample), as stated below. Public toy parameters only (the 1000 census curves, 53 <= p <= 97).

## 0. Hard scope limit (unchanged from DESIGN.md section 0)

Codomain order only: point counts of the explicit plane quartic over F_p, F_{p^2}, F_{p^3} and comparison of Frobenius characteristic polynomials. No isogeny is evaluated on any point or divisor, no map J(C) -> Jac(X) is built, no discrete logarithm is transferred. If a step would need that, the task stops and reports. `[pcc:unverified]`

## 1. Question and what is new

`DESIGN.md` tested the census labels on 600 sampled kernels (30 per prime per label; 0 mismatches). This addendum asks the same question on every non-degenerate kernel of `research/g3_affine_isogeny_points_20261202/data/census_main.jsonl` (sha256 `6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584`): 1973 kernels = 977 label `jac` + 996 label `twist`, 1000 curves, ten primes 53..97. It also records, separately and without a pass/fail verdict, what the builder does on the 27 census kernels labelled `degenerate` (`val = 0`).

## 2. Frozen sample = the full census

Population: 1000 curves x 2 kernels = 2000 kernels = 977 jac + 996 twist + 27 degenerate. Selection: every kernel with label jac or twist, in census file order (census row ascending, then L ascending), no randomness. Written by `make_full_manifests.py` (Python, independent of the crate's `sample` command) to `sample_full/manifest_p{p}.json` (one file per prime so that each stays under 64 KiB) and `sample_full/degenerate.json` (27 kernels). Per prime (jac / twist / degenerate): 53: 101/94/5; 59: 108/89/3; 61: 100/97/3; 67: 105/93/2; 71: 79/118/3; 73: 85/112/3; 79: 96/102/2; 83: 101/98/1; 89: 104/93/3; 97: 98/100/2. Manifest sha256 (also printed into the run provenance by `run_full.sh`):

```
4d72c5532e454b25d9433dd56d2e6e24288982e6af86cd15c7d9923e0d61ddbe  manifest_p53.json  (195 kernels)
5fae49f5e5204c193d5f01b3e8559cc212ccc2a22ec159a9ca904fd213610d1b  manifest_p59.json  (197)
08bc9cee6714d1a533b03100b8f2a619dd546f185c8f206286e92e1362659392  manifest_p61.json  (197)
b0e156298e9d5e984c5cc03204fd3c8eaf95982bdca3a9aa89ccdf0ebe0d4808  manifest_p67.json  (198)
4726eb770526293cab6e7673f6b92a2c54576559f984837943b4097ccb39e988  manifest_p71.json  (197)
41e74e6b98a6a37c81f48fbeb44676a9cdc0f3a1c28121715531c460e88cf137  manifest_p73.json  (197)
3bbc30466357211b9df4ea3bfbfe95c7bb9038ece44d6c9f309b03c3d5ac6278  manifest_p79.json  (198)
528cc4d7faef1fcb9c8a0079df6b75072ae15126fc6550ef59eaaffbd6471958  manifest_p83.json  (199)
5d8c1d7063b6c722715b2a455008badda4cd8d2b34ac2ba6b2e9f42315b5e75c  manifest_p89.json  (197)
387c3c0da39612e3f94c98bcc0d472d1d850b2fc21665f2d14dd45a5d306f8de  manifest_p97.json  (198)
a2b1ff49824c62e48fbc3c655ea4f2a679533eb9879f3cb419c4816e60192fae  degenerate.json    (27)
```

Cross-checks done before the freeze (no quartic built): the crate's own `sample` command regenerates the committed 600-kernel `sample_manifest.json` byte-identically (sha256 `d70cba4b...`), its eligible counts per (prime, label) equal the counts above for all 20 strata, and all 600 sampled kernels are in the new manifests (600 of 600). The 600 are the replication arm; the other 1373 kernels are new data.

Seeds and streams (all fixed inside the unchanged binary, none drawn in this addendum): `SEED = 20261272`, SplitMix64 (`0x9E3779B97F4A7C15` stream); per-kernel logical streams `stream(SEED, [p, curve, L, 1])` for the primary build, `[p, curve, L, 2]` for the replay build (second sigma, `t' = t + 1` or `t + 2`), `[p, curve, L, 3]` for the perturbation negative control; finite fields `deterministic_field::<N>(p, 0x51ED)`. A kernel's row therefore does not depend on which other kernels are run, on the thread count or on the order, which is what makes the 600-kernel replication arm and the byte-identical rerun meaningful.

## 3. Binary and code (frozen)

No source file of the crate changes. The binary used is the one the 600-kernel run used: sha256 `33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1`, copied and hashed at dispatch before anything rebuilt it (it equals `results/provenance.txt` `binary_sha256` of the committed run), and a rebuild from the committed sources with `cargo build --release --locked` into a separate target directory (rustc 1.97.0 (2d8144b78 2026-07-07)) gives the same sha256. `run_full.sh` and `degenerate_arm.sh` abort if the binary's sha256 differs. `check.py`, `extra.py`, `mutation_test.sh` and `rerun.sh` are reused unchanged. New files (hashes in `SOURCES_FULL.sha256`, committed with this design): `make_full_manifests.py`, `run_full.sh`, `degenerate_arm.sh`, `compare_rerun.sh`, `full_report.py`, `degenerate_report.py`, `sample_full/*`. The analysis scripts `full_report.py` and `degenerate_report.py` were smoke-tested before the freeze on the committed 600 rows and on fabricated scratch data (not evidence); if either is found wrong after the run it is fixed and the diff is disclosed in the report, while the binary, the manifests and the run scripts stay frozen.

## 4. Arms

- **A. Controls (re-run in the full run).** `selftest` (68 checks, must be 68 passed 0 failed), `ka47` (39 of 39 recorded builds at p = 47), `kacount` (311 of 311 recorded quartics, p = 17..47).
- **B. Primary run.** The unchanged `run` on `manifest_p{p}.json` for each prime in turn, 4 threads: build the quartic X, count N1, N2, N3, derive P_X, replay build, perturbation control, as in `DESIGN.md` sections 4 and 6. Then the crate's `analyze` on the collected files, the independent Python checker `check.py --n2-every 1` per prime (recounts N1 and N2 of every quartic by brute force over F_p and F_{p^2}, P_J from the census N, P_X, classification), `extra.py` (gate tallies), and `full_report.py` (own recomputation, coverage, bounds, replication, agreement with `analyze`).
- **C. Replication arm.** The 600 kernels of the committed `results/run_p*.jsonl` are in the manifests; their rows in this run are compared line by line (byte equality) with the committed lines. The expected outcome, because the per-kernel streams are fixed, is 600 of 600 identical. Any difference is reported by prime and kernel with the differing keys, and is a determinism or environment finding, not a label finding.
- **D. Degenerate arm.** Each of the 27 kernels of `degenerate.json` is run in its own process of the same binary (`degenerate_arm.sh`, one single-kernel manifest each, 1 thread), so that a crash of one cannot hide another. Recorded verbatim by `degenerate_report.py`: exit code, stdout, stderr, the builder's named status, and if a quartic was built its counts, P_X, classification against P_J and P_J(-T) and the checker's recount. No pass/fail, no verdict on the label: a `degenerate` label (`val = 0`) makes no prediction about P_X to test. The result is not interpreted as a label error.
- **E. Negative controls.** Swapped labels (every informative kernel re-evaluated under the opposite label; expected 0 passes), perturbed quartic (one coefficient changed, recounted; expected 0 hits of P_J or P_J(-T)), both as in `DESIGN.md` section 6; checker mutation test: `mutation_test.sh` unchanged on the committed rows, and the same three single-fault mutations on the first 12 rows of the new `run_p53.jsonl` (a changed coefficient, a flipped label, a changed N3), each must be flagged.
- **F. Byte-identical rerun.** The same `run_full.sh` and `degenerate_arm.sh` into a second directory; `compare_rerun.sh` compares sha256 of every `run_p*.jsonl`, `ka47_builder.jsonl`, `kacount.txt`, `selftest.txt`, `summary.txt`, and for the degenerate arm exit codes, run rows and untimed stderr. Timings are not compared.

## 5. Gates (frozen; same as `DESIGN.md` section 6, plus one)

A kernel counts as measured iff: build status `ok`; X integral and inside the Weil bound; the C recount equals the census `N`; `nJ` equals the census value and is prime; `c = f(t)`; the label recomputed from `val` equals the census label; `aa` true; replay build `ok` with the same N1, N2, N3. New gate: the rows are exactly the 1973 non-degenerate census kernels, each once, with label, `val`, `c`, `t` equal to the census. A kernel failing a gate is reported as `invalid_measurement`, by prime and kernel, and is neither a pass nor a mismatch.

## 6. Decision rule (frozen)

- Definitions as `DESIGN.md` section 7: informative iff `P_J != P_J(-T)`; pass iff label jac and `P_X = P_J`, or label twist and `P_X = P_J(-T)`; a mismatch is a built, informative kernel that does not pass.
- **Any mismatch is reported verbatim and localised before any conclusion is drawn**: prime, p mod 4, label, curve, kernel L, `P_X`, `P_J`, `P_J(-T)`, which of them `P_X` equals, the replay result of that kernel, the other kernel of the same curve, and whether the kernel is among the 600 replicated or among the 1373 new. No conclusion about the label function is stated until that list is printed. No mismatch is dismissed, and none is re-run to make it disappear (a rerun is reported next to it). Pooled tables never replace the per-prime table.
- A build failure on a non-degenerate kernel is reported by prime and kernel as a failure of the builder or of the label; it is not a pass, and the denominators are given both as "of 1973" and "of built".
- Uninformative kernels are counted and excluded from the pass denominator.
- Bounds: exact Clopper-Pearson and Wilson 95% intervals for mismatches among informative kernels, pooled, per label, per p mod 4, per prime; for zero mismatches also the closed form `1 - 0.025^(1/n)`. The run covers the whole census, so on these 1973 kernels the count is exact; the intervals are indicative for other draws of the same procedure, and kernels of one curve (two per curve) and curves of one prime are not independent.
- Disposition `validated` (for the 1973 non-degenerate census kernels, for the characteristic polynomial of the codomain Jacobian only) iff all of: 1973 of 1973 built; gates 1973 of 1973; replay same N1, N2, N3 on all; 0 mismatches; replication arm 600 of 600 identical; `check.py` 0 findings and the mutation test flags all three mutations; swap-label passes 0; perturbation hits 0; rerun byte-identical on every compared file; `selftest` 68 of 68; `ka47` 39 of 39; `kacount` 311 of 311. A failed certificate (control, replay, recount, replication, rerun) makes the run `invalid_measurement` for what it covers. Otherwise the mismatches and failures are the result, reported as they are.
- No statement about the degenerate arm beyond the verbatim record.

## 7. Large files

Committed files stay under 64 KiB. The raw per-prime rows (`run_p*.jsonl`, about 145 KB each) and per-prime logs are gitignored; committed are compact per-kernel rows (`results_full/report/compact_p{p}.tsv`, with the sha256 of each raw line), the sha256 of every raw file (`raw_files.sha256`, also in the report), the checker, `analyze` and `full_report.py` outputs, and the byte comparison. The rows are regenerable bit-for-bit with `run_full.sh` (about 70 minutes on 4 cores). The artifact store (`tools/artifacts`) is not used: no upload credentials exist in this session, and the dispatch asked for hashes instead.

## 8. Shared-specification caveat (unchanged from DESIGN.md section 2)

The builder is a from-scratch Rust re-implementation of the lab's algorithm, reading as specification the lab's theta product table, Jacobi derivative table, Riemann relation table, kernel S = 001000, the sigma relabelling, the even model, the stable-key order that defines the kernel index L, and Riemann's quartic. These are common-mode with the lab and the census: a mistake in any of them that still gives an F_p quartic whose `P_X` is in `{P_J, P_J(-T)}` would not be seen. Independent here: the Rust code, the language, the field arithmetic, the point counter, the Python recount, and the measured outcome (a point count that never reads the label). `P_X = P_J` is necessary, not sufficient, for Jac(X) to be the quotient by the intended kernel (red-team R11); smoothness of each quartic over the algebraic closure is not checked.

## 9. Reproduction, resume, disclosures

Commands: `cd validation/quartic-codomain; ./run_full.sh results_full primary` (then `python3 -I extra.py results_full > results_full/extra.txt`, `./degenerate_arm.sh results_full`, `python3 -I full_report.py results_full <census> results results_full/report`, `python3 -I degenerate_report.py results_full <census> sample_full/degenerate.json results_full/degenerate_verbatim.txt`), then `./run_full.sh results_full_rerun rerun`, `./degenerate_arm.sh results_full_rerun`, `./compare_rerun.sh results_full results_full_rerun`. A fresh session can resume from this file, `results_full/` and the session log of 2026-12-16.

Resume checkpoint: `scripts/checkpoint.sh gate` reports "checkpoint: no way to upload: no AWS profile 'ecc-challenges-new', no CHECKPOINT_UPLOAD_TOKEN, no /root/.config/checkpoint/upload-token" and "checkpoint: cannot upload, so nothing was checkpointed". The S3 checkpoint therefore does not exist for this run; `.resume/RESUME.md` in this worktree describes another task and was left untouched. The handoff is this file plus the session log, both committed and pushed before the run. No benchmark record is made (validation computation, no timing claim).

Amendment before the first run (commit after the freeze commit `098afec30f`, nothing had been run): `run_full.sh` computes the dirty-tree count of the crate before it creates its first output file (the first version counted its own `provenance.txt` as an untracked file); `SOURCES_FULL.sha256` is regenerated. No other file changed.

Done before this freeze, all without building a quartic from a census kernel in this addendum: hashed and copied the existing binary; rebuilt it from the clean sources into a scratch target directory (same sha256); regenerated the committed 600-kernel manifest with the unchanged `sample` command; generated the manifests; timed `check.py` on the 60 committed p = 97 rows (committed data, scratch copy). The producer of the 600-kernel run reported all 600 as passing, which this session knew when designing: the 1373 new kernels are the test, the 600 the replication.

## 10. What this does not show

No isogeny on points, no map J -> Jac(X), no DLP transfer, nothing at cryptographic size, nothing about curves outside the irreducible-septic prime-order census population, primes above 97 or the 5-3 Frobenius type, and nothing about the 27 degenerate kernels beyond the verbatim record. `[pcc:unverified]`
