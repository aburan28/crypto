# Red-team review of the genus-3 affine-(2,2,2) line

Role: Red Team (did not produce this work). Date: 2026-12-04. Standing: every number below is `[pcc:unverified]`
(one reviewer session, no second reader). This file challenges; it does not rule. Status changes, claim
verdicts and fixes belong to the Coordinator and Validator. I changed no existing file. I added this file and
the small `redteam/` directory (sources, scripts, captured outputs; section 10).

## 0. Frozen reference and scope

- Reference: branch `aburan28/zen-curie-krcrbw`, HEAD `9c23ac707f` (2026-12-04 05:56). `git diff --stat` for the
  study directory is empty, so every file I reviewed below equals its committed content. History in this checkout
  is three commits and all study files arrive in merge `10350fc8ae` (PR #6777).
- Reviewed (all tracked): `THEORY.md`, `COVERAGE.md`, `OBSTRUCTION.md`, `LITERATURE_CHECK.md`, `ERRATA.md`,
  `REPORT.md` (and `.typ`, `.pdf` by `pdftotext` spot check), `REPORT_CHI18.md` (and `.typ`, `.pdf`), `PROTOCOL.md`,
  `PLAN_NATIVE_CHI18.md`, `README.md`, `lean/*.lean`, `lean/PROOF_MAP.md`, `lean/RECEIPT*.md`, `lean/receipt*/`,
  `native/PROTOCOL_CHI18_CENSUS.md`, `native/seed_manifest_chi18.json`, `native/chi18/src/{main,census}.rs`,
  `data/*`, `validation/*.md`, `pcc/claims/PCC-20261202-e9c501.json`, and the earlier studies
  `research/g3_affine_twist_20261121/RESULTS.md` and `research/g3_affine_isogeny_20261123/RESULTS.md` where the line
  depends on them.
- Excluded as working-tree-only (not durable evidence): `TWIST_ONLY.md`, `native/twist-only/`,
  `native/smith-control/{REPORT.md,results/,src/main.rs}` (all `??` in `git status`; sibling tasks are still
  writing them). HEAD's own commit message calls the Smith port a "work-in-progress snapshot". Nothing below relies
  on them.
- Not done, by role or by environment: no experiment rerun (no census rerun, no Lean build: `lake` and `lean` are
  not on PATH here, so `pcc verify` on the claim returns `not_covered`, standing `unverified`), no literature
  re-fetch, no re-derivation of the `chi_18` formula, no audit of `native/chi18/src/field.rs` (tower, fourth roots)
  or of the validator's 2142-line crate. `research-kb` was not queried: the dispatch was a frozen-artifact review and I make no novelty or
  literature claim of my own (the study's `LITERATURE_CHECK.md` records that `research-kb` was unreachable for it).
- Not applicable: the m=83 rule and ICV1 curve naming (no ECC2K-130 instance), the section 5a pricing band and the
  fastest-external-implementation comparison (no cost or speed comparison is made anywhere; see R12 for the
  exponent wording that would need them).

## 1. One-paragraph assessment `[pcc:unverified]`

The line contains three solid pieces: Prop 1 (a correct but elementary group fact, formalised in Lean as a
group-level lemma with all geometry as hypotheses), the P1 point-count arithmetic at `p = 47` (I recomputed
`s = (7, -57, 355)`, `e = (7, 53, 375)`, `#J = 90523` prime, `N_1(C) = 41` by hand), and a census whose raw rows are
internally consistent (every tally, `#J`, primality and label I recomputed from the rows agrees). The headline
claims built on top are weaker than worded. "About 75.8% of prime-order curves" is a statement about one Frobenius
cycle type that is only about two thirds of prime-order curves; the other third has no rational `(2,2,2)` kernel at
all. The "18.6% to 75.8% lift" compares different populations and the baseline on the census population is zero.
The census decision rule is passed by independent fair-coin labels, so the census cannot support "a usable kernel
exists" beyond the formula's output; correctness of the label rests on a `p <= 47` check and an extrapolated
`kappa_p`. The README title says "constructive transfer" while the map on points is the stated open step.

## 2. Findings (ordered by severity)

Severity: **blocking** = a headline claim as worded cannot stand on the frozen evidence; **important** = fix or
qualify before the line is cited or extended; **minor** = wording, consistency, provenance. Kind: *wrong*,
*unsupported*, *unpriced*.

| ID | Sev | Kind | Where | Finding and why it matters | Cheapest fix or falsifying test |
|:--|:--|:--|:--|:--|:--|
| R1 | blocking | wrong (scope) | `README.md:11-12,16`; `THEORY.md:26,32-33,40`; `COVERAGE.md:20,73-74`; `OBSTRUCTION.md:14,21-22`; `REPORT_CHI18.md:27,80` (the qualifier "odd model, irreducible septic" is at `REPORT_CHI18.md:10` and `native/PROTOCOL_CHI18_CENSUS.md:7-9` but not in the headline sentences) | "75.8% of prime-order genus-3 curves" is measured only on `f` monic irreducible septic (Frobenius = 7-cycle on the 8 Weierstrass points, type (7,1)). A prime `#J` forces `J(F_p)[2] = 0`, and only the cycle types (7,1) and (5,3) have that (section 3, table A). Type (5,3) (no rational Weierstrass point) has **0 of 135** Frobenius-stable Lagrangians: `J[2]` is `F_4 + F_16` as a Frobenius module and has no 3-dimensional submodule. In my sample of random squarefree degree-8 curves with prime `#J`, type (5,3) is 502/1500 = 0.335 [0.311, 0.359] at p = 31 and 199/601 = 0.331 [0.295, 0.370] at p = 53 (class-size heuristic 2688/8448 = 0.318). So about one third of prime-order curves have no F_p-rational `(2,2,2)` kernel, and coverage over all prime-order curves is about 0.67 x 0.736 = 0.49 with the measured share (0.52 with the heuristic share and the earlier 0.758), not 0.74 to 0.76. "The rest is twist-only" (`OBSTRUCTION.md:14`, `REPORT_CHI18.md:80`) is false for that third. `THEORY.md:33` "(#J odd)" next to "odd-model" suggests the two were conflated. | Restate every headline as "prime-order curves with a rational Weierstrass point (irreducible septic)" and add the (5,3) class. Falsify or confirm: `redteam/lagrangians.rs` (exact, seconds) and `redteam/cycle_types.rs` (p = 53, about 70 s); or add a (5,3) arm to the census (same code, degree-8 model). Caveat on my sample: uniform over degree-8 forms with leading coefficient nonzero, which over-weights (5,3) by (p+1)/p (at most 3%); it is not isomorphism-class weighted. |
| R2 | blocking | wrong (comparison) | `README.md:13`; `THEORY.md:212-215` ("coverage lift (18.6% to 75.8%), verified"); `OBSTRUCTION.md:14` | The 18.57% is Smith's heuristic expectation under Hypotheses 1-4 for random genus-3 curves (`LITERATURE_CHECK.md:19`, `ERRATA.md` E2(b)); the 75.8% is measured on prime-order irreducible-septic curves. On that class Smith's pair-type kernel set is empty (using the study's own reading of Smith's tractable subgroup, a Frobenius-stable partition of the 8 points into 4 pairs, `LITERATURE_CHECK.md:18`): both stable Lagrangians are affine, 0 are pair-type (table A, row (7,1)). The like-for-like baseline is 0, not 18.6, and the affine rate on random curves was never measured. "Lift" and "verified" are unsupported. | Delete the comparison, or state both numbers with their populations and say no like-for-like exists. Test: `redteam/lagrangians.rs` row (7,1). |
| R3 | blocking | unsupported (title) | `README.md:1` "(constructive 75.8% transfer)" | The study's declared open step is the map on points (`README.md:14-17`, `THEORY.md:48-52`, `REPORT.md:65-70`). Nothing constructive was delivered: no `Phi` on points, no quartic model in this study, no transfer run. "75.8%" in the title also inherits R1. The title is what indexes and handoffs quote. | Retitle: "coverage of affine-(2,2,2) codomains; map on points open". |
| R4 | important | unsupported (control missing) | `REPORT_CHI18.md:24-28`; `README.md:103-107`; `COVERAGE.md:24-31`; `native/PROTOCOL_CHI18_CENSUS.md:34-43`; `native/chi18/src/main.rs:598-602` | The frozen decision rule has no power against "the label is noise". Independent fair-coin labels with the observed degenerate rate predict r = 0.5, at-least-one 0.743, agreement 0.5; observed 0.495 [0.473, 0.517], 0.736 [0.708, 0.762], 0.507 [0.475, 0.538]. All three rule conditions pass under that null (section 3, table C). So "a usable kernel exists for about three quarters of curves in this range" (`REPORT_CHI18.md:27`) is only "the frozen formula with `kappa = chi_p(-1)` returns +1 on about three quarters". The intrinsic noise detectors were not run at p > 47: label invariance in the model parameter `t` (checked 80/80 at `p <= 47` in the earlier study; the census uses one `t` per curve, `main.rs:442`) and the explicit-quartic point-count check (311/311 kernels, 20 curves per prime, `p <= 47`). What does carry information at p > 47: `S_L` lies in `F_p` on 2000/2000 kernels (a non-stable kernel fails this, validator NC3). | Reword to "the label function returns +1 on 0.736". Test (native, minutes): evaluate each census curve at a second independent `t` and require equal labels; a noise label agrees with probability 1/2 per curve, so 1000 agreements is 2^-1000. Add a scrambled-label arm to the decision rule. |
| R5 | important | unsupported (hidden assumption) | `native/PROTOCOL_CHI18_CENSUS.md:17-24`; `REPORT_CHI18.md:63-68`; `research/g3_affine_twist_20261121/RESULTS.md` (calibration section) | `kappa_p = chi_p(-1)`: (a) provenance is misdescribed in the census documents: they say "fitted after the fact" (`REPORT_CHI18.md:65`, `PROTOCOL_CHI18_CENSUS.md:17-19`), but the earlier study measured `kappa_p` at each of 8 primes (1569 of 1569 compared kernels decided) and had preregistered `kappa_p = chi_p(u)` for one fixed `u` in {-1, 2, -2} as an acceptable alternative to P0 `kappa = +1` (`research/g3_affine_twist_20261121/PROTOCOL.md:60-73`); only the derivation of `u = -1` ("i^18 = -1") is labelled post hoc. So the evidence is better than the census text says, and the census text should say so; (b) the extrapolation still needs `kappa_p` to be `chi_p` of one fixed rational, and the control population (split even models, all `u_i` in `F_p`, Frobenius trivial, Smith pair-type kernels; earlier `PROTOCOL.md:60-63`) differs from the target (7-cycle, affine kernels, larger p) in three ways at once, bridged by a "universal constant D" derived and checked numerically on one real configuration (`RESULTS.md`, method step 2); the 311/311 quartic count check supports the label on the target type only at `p <= 47`; (c) the headline is blind to it. Because r is about 1/2, flipping all labels at p = 3 mod 4 leaves pooled fractions unchanged (736 vs 740) while per-prime at-least-one counts move a lot (p = 71: 63 vs 83; p = 59: 82 vs 71; p = 67: 80 vs 73). So "0.740 under kappa = +1" is cancellation, not robustness, and the "kappa-independent" quantities (agreement, degenerate share) are exactly those that cannot test kappa. Which kernel is usable, the thing P2 needs, does depend on kappa. (d) The report's "lowest r at p = 71, 73" (`REPORT_CHI18.md:47`) is kappa-dependent for 71 (0.401 vs 0.599). (e) Protocol asked for Wilson intervals under both conventions per prime and pooled (`PROTOCOL_CHI18_CENSUS.md:34-37`); only point estimates for kappa = +1 are in `data/census_analysis.txt`, no pooled kappa = +1 r. | Ground truth at p > 47 and p = 3 mod 4: explicit-quartic point counts for a few kernels at p = 59 or 71 (needs a native model builder), or the Smith pair-type control (the sibling port is untracked, not reviewed). Report both conventions per prime with intervals. |
| R6 | important | unsupported (provenance) | `data/census_manifest.json`; `native/PROTOCOL_CHI18_CENSUS.md:3-5`; `native/chi18/.gitignore` | (a) The manifest hashes `native/chi18/target/release/chi18`, a git-ignored build product. Its mtime (19:24:19) is after `census_main.jsonl` (19:24:00); the log says the run took 1409.5 s, so it began about 19:00:30; `src/main.rs` was modified at 19:02:01, after the run began; the A/A run (86.8 s, ended 19:25:46) started exactly at the binary's mtime. So the hashed binary was built after the run; that it equals the binary that produced the main panel is not shown (a rebuild from unchanged sources can be byte-identical, which the validator reports for its own crate, but `main.rs` changed during the run). (b) No committed file records the census command line (seed, primes, curve count, formula path); the seeds are only in the protocol text. (c) The protocol, frozen at 19:00:17, says gates G1, G2, G4, G5 "already passed", but `data/chi18_g1.*` and the count-check log are timestamped 19:26-19:27, after the census (regenerated, or run later). (d) With three commits of history, "frozen before data" rests on mtimes only: protocol 19:00:17, run start about 19:00:30 (13 s margin). | Rebuild from HEAD sources, rerun the p = 53 stream (100 curves) with seed 20261203 and compare bytes with the committed rows; record the three command lines and the binary hash used in the manifest at launch. |
| R7 | important | unsupported (no replay of the census values) | `REPORT_CHI18.md:51-60`; `validation/CHI18_REPLAY.md:11,163-166,197-208` | The independent replay (G3) reproduces the 1680 recorded evaluations of the earlier study at `p <= 47`; the validator "did not read or run" the native code and states "nothing here says anything about larger p". The 2000 census labels at 53 to 97 come from one implementation, with no same-seed rerun (experiment-seeds policy asks for a representative replay). The validator saw 97 equalities in its NC1 control against 57.6 expected by chance (+5.3 sigma) and "did not analyse why". The shared specification (formula file, `u_i` model, `sigma` rule, labelling) is common-mode by the validator's own account. | Point the validator binary at 100 census rows (p >= 53) and compare `val`; rerun one prime (R6). Analyse the NC1 excess: tabulate the distribution of `val` (non-uniform values would explain it, and would matter for the label). |
| R8 | important | wrong (protocol defect) | `PROTOCOL.md:9-12,55-57,62-65`; `THEORY.md:151,198,202` | G4 (positive control: Smith pair-type kernel, G3 must pass end to end) is a conjunct of "route advances" but cannot be run on the stated objects: `C` has prime odd `#J`, so type (7,1) or (5,3), and neither has a pair-type stable kernel (table A). A control must come from a different population (a Frobenius with a stable pair partition, which forces even `#J`), where Prop 1 applies to a prime-order subgroup rather than to `J(F_p)`, and where the odd-model and `kappa` links to the target population do not carry over. As frozen, the decision rule can never be met. | Amend `PROTOCOL.md` (by erratum, not edit) to name the control population and which hypotheses it shares with the target; or drop G4 from the conjunction and say what replaces it. |
| R9 | important | unsupported (formal content) | `README.md:46-57`; `lean/PROOF_MAP.md:87-94`; `lean/TwoPointReduction.lean:75-86` | The Lean theorems are correct as stated, but for the census instance (G = A = J(F_p), odd order) the hypothesis `hK : forall x, phi x = 0 -> 2 . x = 0` on rational points already says `ker phi = 0` (an odd-order group has no element of order 2), which is the conclusion. The geometric content (`ker Phi` inside `J[2]` over the algebraic closure, `Phi` rational) is entirely hypothesis, as `PROOF_MAP.md:91` says. Fidelity row (1) lists "K cap G = {0}" and "isomorphism onto a subgroup" but no theorem states either (only `Set.InjOn` and a cardinality equality). Row (3) ("Phi need only be evaluated on two classes") is mapped to `dlog_transfer_iff`, whose hypothesis quantifies over every `x`; the row admits only "logical form", but the table cannot show evaluation locality. "Kernel-checked" and `kind: theorem` in the pcc claim read as support for the route; they support Lagrange's theorem. | Say so in `README.md` and `PROOF_MAP.md` by erratum: "elementary group lemma; geometric inputs unformalised; no content on evaluation cost". Add a fidelity row for the `hK` equivalence. |
| R10 | important | wrong (Lean overstatement) | `lean/P1Arithmetic.lean:1-10,68-73`; `lean/RECEIPT_P1ARITHMETIC.md:8-15` | `counts_agree : forall k in {1,2,3}, NX k = N k` is a tautology: `NX` is defined with the same literals as `N`, so `decide` proves nothing about `X`. The header and the receipt list it under "what is formally verified: C and X share (N_1, N_2, N_3)". Only `N_1` of both curves is tied to the actual polynomials (`count_C_k1`, `count_X_k1_affine`, `count_X_k1_infinity`); `N_2` and `N_3` are inputs (admitted in the same file). The L-polynomial equality for X also needs smoothness and the functional equation for X, not formalised. `PROOF_MAP.md` has no rows for `Composition`, `Counterexample` or `P1Arithmetic` (their receipts exist; the pinned map cannot be edited). | Drop `counts_agree` from the verified list, or replace it by two theorems that count `X` over `F_{47^k}`. |
| R11 | important | unsupported (necessary, not sufficient) | `README.md:42-43`; `REPORT.md:12`; `validation/P1_REPLAY.md:33-35,106-110`; `ERRATA.md` E1 | "The transfer target is confirmed sound" overstates P1. `P_X = P_J` gives an `F_47`-isogeny of unspecified degree (Tate), not that `Jac(X)` is the quotient by the order-8 kernel `K`, nor that the isogeny degree is coprime to the group order. `f` and `X` were parsed from the earlier study's published text; the replay is independent of the counting only. One instance, one kernel. (The E1 edit of a run's JSON is disclosed in `ERRATA.md`, values unaffected.) | Reword to "necessary condition P_X = P_J holds on one instance". Stronger test: the lab's 2-torsion dictionary (`J[2]/K` against `B[2]` as Frobenius modules) for the same kernel. |
| R12 | important | unsupported + unpriced (wording) | `COVERAGE.md:72-74`; `THEORY.md:24,90-95,130-132`; `lean/PROOF_MAP.md:94`; `REPORT.md:32` | "Exponent 1 for about three quarters of curves in the tested range if P2 can be completed" mixes an asymptotic exponent with a toy-range sample, omits the (5,3) third (R1), and leaves P2's cost unpriced: the kernel points lie over `F_{p^7}` and the working field was `F_{p^56}` (`THEORY.md:130-132`); "poly(log p)" for evaluating `Phi` is asserted, not measured; line-sieve linear-algebra memory and constants, and any crossover against rho or GTTD, are unpriced. Also inconsistent: `THEORY.md:24` says Diem's exponent is "proven under" a totally-split-line hypothesis, `THEORY.md:90-92`, `PROOF_MAP.md:94`, `REPORT.md:32` say "heuristic", and the hypothesis is absent at `THEORY.md:90-95`. No speed claim is made, but these sentences can be read as one. | Replace with: "if P2 is completed at polylogarithmic cost, Diem's exponent 1 would apply to the covered class; no cost has been measured". Make the three sources agree on proven-with-hypothesis. |
| R13 | important | unsupported (scope substituted, not flagged) | `OBSTRUCTION.md:14,19-25`; `REPORT_CHI18.md:63-75`; `PLAN_NATIVE_CHI18.md:45-49` | `OBSTRUCTION.md:21-24` states the test of persistence as "p about 10^3 to 10^4, native with independent replay"; the census ran 53 to 97 with replay only of `p <= 47` rows. `REPORT_CHI18.md` says "toy sizes" but never says the pre-stated range was not reached, and `OBSTRUCTION.md` was not updated (line 24 still says "Item 3 is blocked"; the O4 kill test is not marked answered or unanswered). | Add an erratum line to `OBSTRUCTION.md` (or the report): range reached 53 to 97; O4 and the falsifiable prediction remain open at 10^3 and above. Test: native run at p about 10^3 (the plan estimates hours). |
| R14 | minor | unsupported (labels) | `THEORY.md:32-41`; `COVERAGE.md:40-42` | `[exact_computation]` is attached to sampled proportions with Wilson intervals (800 random curves, one `t` each). `THEORY.md:39` "Because the two kernels are independent" asserts what `COVERAGE.md:40-42` calls "an observation, not a proof". Conversely "exactly two kernels" is tagged `p <= 47` but is a Frobenius-module fact for the whole (7,1) class (table A). Independence test: agreement 493/973 = 0.507 [0.475, 0.538]; because r is about 1/2 this is a full test of zero correlation (implied 0.013 +/- 0.063), but a coin-flip label passes it too (R4). | Retag `[comp]` for sampled rates, `[der]` for the module fact; soften `THEORY.md:39`. |
| R15 | minor | wrong (arithmetic wording) | `REPORT_CHI18.md:80` and `.typ`/`.pdf`; `COVERAGE.md:30`; `THEORY.md:173` | "Twist-only quarter (both kernels twisted) is about 26%": both-twist is 252/1000 = 25.2%; no usable kernel is 264/1000 = 26.4% (12 curves have a twist plus a degenerate kernel). Earlier study: both-twist 174/800 = 21.8%, no usable 194/800 = 24.3%. Also `THEORY.md:173` titles section 4 "genuinely out of reach by this route" for a class that is about 26% only inside the (7,1) population. | Use "no usable kernel (26.4%), of which both-twist 25.2%". |
| R16 | minor | unsupported (stale pinned text, no erratum) | `lean/PROOF_MAP.md:8-9`; `lean/RECEIPT.md:3-4`; `ERRATA.md` | Both pinned files say "no pcc claim binds" this; claim `PCC-20261202-e9c501` pins both (recomputed sha256 `e155ddba...`, `1c9b242b...` equal the claim). `ERRATA.md` has only E1 and E2, no entry for this (ledger lesson L-8d86e8fc352c: corrections to pinned files go to a sibling ERRATA). `REPORT.md:14` says "Local `pcc verify` exit 0"; in this environment `pcc verify` returns `not_covered` (no `lake`/`lean`), standing `unverified`. | Add E3 to `ERRATA.md`. Quote the environment in which `verify` exits 0. |
| R17 | minor | wrong (repo rule) | `THEORY.md` lines 32, 90, 134, 188; `PROTOCOL.md` line 42 | `python3 tools/pcc/pcc.py lint-prose` reports 4 findings in `THEORY.md` and 1 in `PROTOCOL.md` ("verified", "solves" with no `[pcc:unverified]` tag). Every other reviewed `.md` reports 0. | Add the tag in those paragraphs (by erratum if the file is pinned). |
| R18 | minor | unsupported (stale headline) | `README.md:11,111`; `COVERAGE.md:20` | The headline stays at 0.758 (p <= 47) after the census gave 0.736 at 53 to 97; pooled over both studies it is (606+736)/(800+1000) = 0.746 [0.725, 0.765]. The degenerate share fell from 2.75% to 1.35% (z = 3.0, my two-proportion test), consistent with a codimension-one locus but unremarked. The ten per-prime Jacobian fractions are heterogeneous at chi-square 14.96 on 9 df (p about 0.09), so "no test beyond the frozen rule" (`REPORT_CHI18.md:47-48`) is defensible; the pooled interval treats primes as homogeneous. | Quote the pooled and per-study numbers together. |
| R19 | minor | provenance | `lean/.lake`; `src/*.py`, `figures/*.py`, `validation/chi18-replay/crosscheck.py` | `lean/.lake` is a symlink into a session scratchpad path (git-ignored, dangling for anyone else). Python files remain in the tree; the docs disclose this (`REPORT.md:60-64`, `REPORT_CHI18.md:73-74`), the census itself is native. HEAD is a "work-in-progress snapshot" commit whose tracked `native/smith-control` has no `main.rs` (untracked), so that crate does not build from the tree. | None for the reviewed claims; list in the handoff. |
| R20 | minor | unsupported (literature) | `LITERATURE_CHECK.md:8-10,17,35-40`; `OBSTRUCTION.md:11` | Diem JTNB 2013 was read as an abstract only, GTTD through a secondary source, `research-kb` unreachable (no `source_id`), search coverage "standard mode, a handful of queries", so the "NOT FOUND" verdicts (rows 5a, 5b) are weak evidence of absence. O1 says prime `#J` makes `J` simple "so split, cover and Weil-restriction routes are closed": `#J` prime gives simplicity over `F_p`, not geometric simplicity, and Weil-restriction routes are geometric; this is carried from another study, not shown here. | Mark O1 and the "NOT FOUND" rows as inherited and weak. |

## 3. Evidence for the blocking and key findings `[pcc:unverified]`

**Table A: Frobenius cycle type on the 8 Weierstrass points, `J[2]` = even subsets mod complement, Weil pairing
`|S cap T| mod 2` (output `redteam/lagrangians.out`, exhaustive over all 1395 three-dimensional subspaces, 135
Lagrangians, 105 pair-type, 30 affine; all other cycle types have `|J[2]^sigma| >= 2`, hence even `#J`).**

| cycle type | class size / 8! | `|J[2]^sigma|` | stable Lagrangians | pair-type | affine-type | odd `#J` possible |
|:--|:--|--:|--:|--:|--:|:--|
| (7,1) (census population) | 5760/40320 = 0.1429 | 1 | 2 | 0 | 2 | yes |
| (5,3) (no rational Weierstrass point) | 2688/40320 = 0.0667 | 1 | 0 | 0 | 0 | yes |
| (8) | 0.1250 | 2 | 1 | 1 | 0 | no |
| identity (split model) | 1/40320 | 64 | 135 | 105 | 30 | no |

**Table B: sampled share of type (5,3) among curves with prime `#J`** (`redteam/cycle_types.rs`; random degree-8
`y^2 = f(x)`, any nonzero leading coefficient, squarefree; types from distinct-degree factorisation; `#J` from
`N_1..N_3`; the program asserts `#J` odd for every counted curve of both types; sampled cycle-type frequencies
match the `S_8` class sizes, e.g. (7,1) 0.146 against 0.143).

| p | prime-`#J` curves, type (7,1) | type (5,3) | (5,3) share (Wilson 95%) | `S_8` heuristic |
|--:|--:|--:|:--|--:|
| 31 | 998 | 502 | 0.335 [0.311, 0.359] | 0.318 |
| 53 | 402 | 199 | 0.331 [0.295, 0.370] | 0.318 |

**Table C: the frozen rule against independent fair-coin labels** (observed degenerate rate 27/2000 = 1.35%).

| statistic | fair-coin null | observed (census 53 to 97) | rule condition | passes under the null |
|:--|:--|:--|:--|:--|
| Jacobian fraction r | 0.500 | 0.4952 [0.473, 0.517] | none (A/A overlap only) | yes |
| at least one usable | 0.743 | 0.7360 [0.708, 0.762] | overlaps [0.727, 0.786] | yes |
| two kernels agree | 0.500 | 0.5067 [0.475, 0.538] | consistent with independence | yes |
| A/A main vs reseeded panel | same | 0.533 [0.484, 0.582] vs 0.462 [0.394, 0.532] | intervals overlap | yes |

**kappa blindness** (from `data/census_analysis.json`, recomputed by `redteam/census_recheck.sh`): p = 1 mod 4,
r = 0.496 [0.465, 0.527]; p = 3 mod 4 under `kappa = chi_p(-1)`, r = 0.494 [0.463, 0.526]; under `kappa = +1`,
0.506 [0.474, 0.537]. Per-prime at-least-one counts, `chi_p(-1)` against `+1`: p = 59: 82 / 71; 67: 80 / 73; 71: 63 / 83;
79: 72 / 75; 83: 75 / 74. Pooled 736 against 740.

## 4. Lean statements against `lean/PROOF_MAP.md` `[pcc:unverified]`

I opened all four `.lean` files and compared the theorem statements with the map and the receipts. I did not build
them (section 0: no `lake` here); the receipts' PASS and axiom lists are taken as reported.

| Map or receipt row | Lean statement actually present | Match | Comment |
|:--|:--|:--|:--|
| statement table L0 to L3, `coprime_two_annihilator`, E1, E2 (`PROOF_MAP.md:44-50`) | `eq_zero_of_coprime_nsmul`, `injOn_of_coprime`, `dlog_transfer_iff`, `card_map_of_coprime`, `coprime_two_annihilator`, `dlog_transfer_iff_two_odd`, `card_map_two_odd` (`TwoPointReduction.lean`) | yes | names, hypotheses and conclusions agree; proof-chain lemma names agree; no `sorry`, `native_decide`, `set_option` or axiom in any file (grep) |
| "7 theorems" (`RECEIPT.md`) | 7 `theorem` in `TwoPointReduction.lean` | yes | whole project: 2 + 3 + 10 + 7 = 22, as `receipt-p1arithmetic/audit.log` |
| fidelity row (1): "K cap G = {0}", "Phi restricted to G is an isomorphism onto a subgroup of order r" | `Set.InjOn phi G`; `Nat.card (G.map phi) = Nat.card G` | partial | no theorem states `ker cap G = bot`, none builds an `AddEquiv`; "order r" is `Nat.card G` odd (map discloses the generalisation, not these two gaps) |
| fidelity row (2): `D_2 = [k] D_1` iff `Phi(D_2) = [k] Phi(D_1)` | `d2 = k . d1 <-> phi d2 = k . phi d1`, `k : Z` | yes | `hK` is over all of `A`; when `G = A` has odd order it is equivalent to injectivity (R9) |
| fidelity row (3): "Phi need only be evaluated at D_1, D_2" | `dlog_transfer_iff` | no formal content | the map says "logical form only"; the hypothesis `hK` uses `phi` at every `x` |
| fidelity row (4): Diem `O~(p)`, "heuristic" | none | n/a | disagrees with `THEORY.md:24` (proven under a hypothesis), R12 |
| `P1Arithmetic.counts_agree` | tautology (`NX` and `N` share literals) | no | R10 |
| `P1Arithmetic` other 9 theorems | `N_1` of C and X; Newton, `#J = 90523`, primality, Weil bound on `s_1` | yes | I recomputed by hand: `s = (7,-57,355)`, `e = (7,53,375)`, `#J = 90523` (`factor`: prime), `N_4` predicted 4881515 = validator's count |
| `Counterexample.lean` | zero map on `ZMod 2`: kernel is 2-torsion, not injective, transfer fails | yes | group level only; shows odd order is needed, not relevant to the odd-order instance |
| `Composition.lean` | `ker_torsion_comp`, `dlog_transfer_iff_comp` | yes | not used by any argument in `THEORY.md` |

## 5. Numbers cross-checked `[pcc:unverified]`

Recomputed from raw rows or by hand (`redteam/census_recheck.sh`, `redteam/per_prime_recheck.sh`, awk and jq):

- All 1000 main rows: `nJ` equals the value from `N_1..N_3` by Newton and the functional equation, `nJ` prime
  (trial division), `c = f(t) mod p`, `f` monic of degree 7 with no root in `F_p`, no duplicate `(p, f)`, every
  recomputed label `chi_p(-1) chi_p(c) chi_p(val)` equals the recorded label, every `aa` true, no `none`. A/A rows
  (100): same, all pass.
- Per-prime table of `REPORT_CHI18.md` (jac, twist, degenerate, at-least-one, agree/both): all ten rows equal the
  raw-row tallies. Pooled 977 / 996 / 27; 736; 493/973; both-nondegenerate 973 = 1000 - 27.
- Wilson intervals recomputed and equal to the quoted ones: 803/1556, 606/800, 977/1973, 736/1000, 740/1000,
  493/973, A/A 209/392 and 92/199. `1680 = 1600 + 80` rows with two evaluations; `311 + 9 = 320` rows in the 2026-11-23
  quartic check (159 Jacobian + 152 twist + 9 degenerate); 44/1600 = 2.75%; 27/2000 = 1.35%; wall times as logged.
- Manifest: all 19 sha256 entries in `data/census_manifest.json` match the files on disk, including the git-ignored
  binary as it now exists (R6 concerns which binary ran, not whether the hash matches the file).
- Pinned files: sha256 of `PROOF_MAP.md`, `RECEIPT.md`, `TwoPointReduction.lean`, `data/verify_p47.json` equal the claim,
  receipt and replay pins.
- Disagreements found: R15 (26% label), R18 (stale 0.758 headline), R10 (`counts_agree`), R16 (stale standing text).
  No numeric disagreement between `.md`, `.typ` and `.pdf` of `REPORT_CHI18` (spot check); `REPORT.md` and `.typ` agree on PR
  numbers.

## 6. Protocol adherence and missing controls `[pcc:unverified]`

Followed as frozen: primes, 100 curves per prime, seeds and the two per-prime streams (`main.rs:419,432` match
`PROTOCOL_CHI18_CENSUS.md:28-29`), irreducible septic with prime `#J`, charpoly integrality and Weil gates,
`S_L` in `F_p` gate, second evaluation with new roots (`aa`), the A/A panel (seed 20261204, p in {53, 59}, 50 each),
the decision rule exactly as coded (`main.rs:598-602`), and the stated limits (toy size, `kappa` extrapolation).

Deviations and gaps: R5(e) both-convention intervals; R6(a) to (d) instrument identity, command line, gate timing,
freeze order; R7 no replay of census values; R13 range substitution. Controls missing: a scrambled or
coin-flip null for the decision rule (R4); label invariance in `t` at p > 47 (R4); explicit quartic at p > 47 (R5);
same-seed rerun (R6, R7); a (5,3) arm (R1). The A/A is a reseeded sample, as the protocol defines it; it detects
sampling instability, not label noise.

## 7. A skeptic's questions, answered

| Question | Answer from the frozen evidence |
|:--|:--|
| Is "75.8% of prime-order curves" right? | No, as worded (R1). It is 0.74 to 0.76 of the irreducible-septic class, about two thirds of prime-order curves; the rest have no rational `(2,2,2)` kernel. |
| Does Smith's 18.6% make the lift meaningful? | No (R2). Different population; baseline on the census class is 0. |
| Is the `kappa_p` extrapolation harmless? | For the pooled fractions yes, trivially, because r is about 1/2; for which kernel is usable, unknown (R5). The data cannot test it. |
| Are the two kernels independent? | The label outputs are uncorrelated within 0.013 +/- 0.063; a noise label gives the same (R4, R14). No mechanism is offered. |
| Is the `sigma` convention safe? | Value invariance under another `sigma` in the same coset holds on 1680/1680 (study G4) and in five validator A/A runs; the census itself rechecks only root choices (`main.rs:452-454`). The convention is shared by study and replay, and is checked only through the `p <= 47` quartic counts. |
| Does the odd-model assumption matter? | Yes, it is R1. Inside it, "exactly two stable Lagrangians, both affine" is a theorem of the Frobenius module (table A), not a `p <= 47` observation. |
| Does the Lean file prove the reduction? | It proves Lagrange's theorem in the shape Prop 1 needs; the geometry is hypothesis (R9). |
| Does any report imply a speed or exponent gain? | Not explicitly; every report disclaims it. `README.md:1`, `COVERAGE.md:72-74`, `THEORY.md:90-95` and `:212-215` can be read as one (R3, R12). |
| Do numbers agree between documents and data? | Yes except R15, R18, R10, R16 (section 5). |

## 8. Headline claims: what survives and what must be softened (red-team assessment, not a ruling)

Survives, with its stated scope `[pcc:unverified]`:

- Prop 1 as mathematics, and its Lean statement as a group-level lemma with the geometric inputs as hypotheses;
  the counterexample showing the odd-order hypothesis is needed.
- P1 at `p = 47` as a necessary condition: `#C = #X = 41, 2267, 103469`, `#J = 90523` prime, `P_X = P_J`, X smooth (validator, two methods); I
  recomputed the arithmetic and `N_1`.
- The census as data: raw rows are internally consistent and every table and interval in `REPORT_CHI18.md`
  reproduces from them. As a statement about the formula's output on the irreducible-septic class at 53 to 97 under
  `kappa = chi_p(-1)`: r = 0.495 [0.473, 0.517], +1 on 736/1000 curves, agreement 0.507, `S_L` in `F_p` on 2000/2000.
- "No isogeny on points, no quartic model, no exponent or speed claim" in `REPORT_CHI18.md`, `README.md:107`,
  `COVERAGE.md:6`, `OBSTRUCTION.md:4`.
- The two-kernel structure inside the (7,1) class (exactly two stable Lagrangians, both affine) as a theorem.

Must be softened or restated before citation:

- "About 75.8% (0.736 now) of prime-order curves": restrict to irreducible-septic prime-order curves (about two
  thirds of prime-order curves); state that the (5,3) third has no rational `(2,2,2)` kernel (R1).
- "Coverage lift 18.6% to 75.8%", "verified" (R2). Drop.
- "A usable kernel exists for about three quarters of curves in this range" (R4, R5): the label function returns +1 there; its
  correctness at p > 47 is untested and `kappa` is extrapolated.
- "Transfer target confirmed sound" (R11); "kernel-checked" as support for the route (R9); `counts_agree` as formal evidence (R10).
- The title "constructive 75.8% transfer" (R3).
- "Exponent 1 for about three quarters of curves in the tested range if P2 can be completed" (R12); "the rest is
  twist-only" and "twist-only quarter, both kernels twisted, about 26%" (R1, R15); OBSTRUCTION's O4 kill test and
  falsifiable prediction as answered by the census (R13). `[pcc:unverified]`

Not citable as established: any transfer, speed, exponent or constructivity statement. P2 (evaluation of `Phi` on two classes as
divisors on `X`) is untouched, and Prop 1(3) does not make it easier: locality of evaluation needs the isogeny
machinery at one arbitrary class.

## 9. Blockers, limits, and what would change my assessment

- The coverage numbers in R1 depend on my sample and on equidistribution of cycle types; the group-theoretic
  half (table A) is exact. The (5,3) share would be settled by one census arm using the existing code with a degree-8
  model.
- `insufficient_evidence` for: correctness of the `chi_18` label at p > 47 (needs R4's `t`-invariance run and an
  explicit-quartic or Smith control), identity of the main-run binary (needs R6's rerun), and Lean build status
  here (no `lake`).
- Obstruction recorded in `problems/`? Not created: this review only reads; the named obstruction is "no ground
  truth for the twist label above `p = 47`" (R5). The Coordinator can open `problems/<slug>.md` if wanted.
- Lessons ledger: not written (dispatch forbids editing existing files; the ledger is append-only in `docs/lessons/`).
  Candidate lessons, for the Coordinator to record under scope `red-team`: (1) when a coverage census samples one
  Galois cycle type but the headline says "all prime-order curves", enumerate the cycle types that allow the
  group-order hypothesis and the stable kernels per type before accepting the headline; (2) when a census decision
  rule compares a measured fraction with a prior interval, simulate the rule under an i.i.d. fair-coin label before
  accepting it as a test of the label; (3) when a manifest hashes a git-ignored build product, compare its mtime
  with the data and the source mtimes.

## 10. Reproduction of the red-team computations (no Python; scratch outputs are captured, not rerun by the study)

Files in `redteam/` (new, small, untracked): `lagrangians.rs`, `cycle_types.rs`, `census_recheck.sh`,
`per_prime_recheck.sh`, and captured outputs `lagrangians.out`, `cycle_types_p31.out`, `cycle_types_p53.out`,
`census_recheck.out`, `per_prime_recheck.out`.

```
rustc -O redteam/lagrangians.rs -o /tmp/lagr && /tmp/lagr                      # table A, exact
rustc -O redteam/cycle_types.rs -o /tmp/ctypes
/tmp/ctypes 31 1500 20261205 4 ; /tmp/ctypes 53 600 20261206 4                 # table B (4 threads; totals vary by a few)
sh redteam/census_recheck.sh research/g3_affine_isogeny_points_20261202        # sections 3 (table C) and 5
sh redteam/per_prime_recheck.sh research/g3_affine_isogeny_points_20261202
```

The (5,3) shares printed here (0.335 and 0.331) are from the saved outputs; a rerun with the same seeds can differ in
the third decimal because the stop test is shared between threads.
