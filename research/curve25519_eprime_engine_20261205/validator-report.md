# Validator report: E' engine check (research/curve25519_eprime_engine_20261205)

**Standing: pass_with_errata.  Disposition: validated.**

Validated commit: febaf1d39d (study tree da1771e6b978b74eb281b5be27a3c4bfa43a13ea); freeze commit dc7ebbfb4946b6c50f6af0eace76b07d30b73536, committer time 2026-12-05T22:59:17+00:00. The same study tree is at origin/main dd171daa92 and at the shared worktree's HEAD both before (6996ad0344) and after (e2e6b7efa2) the caller switched branches mid-run; Every computation used a `git archive` extraction or git objects; the worktree itself was read only for AGENTS.md, a first-pass reading of the study text (same tree), the binary hash and the working-tree FREEZE hashes the dispatch asked for.

## Two-part validation

This validation ran in two parts by two agents.

- Part 1 (earlier agent, stopped on a model limit, no report): wrote validate.py (checks of binary sha, started_utc, frames and seeds, completeness, isogeny arithmetic, analysis recomputation, README numbers), census_recompute.py (exact m = 2 recount on 81 census cells, 0 mismatches), ran the three P7 control cells on a hash-verified copy of the binary (p7/), regenerated fig/, extracted report_pdf.txt, and left checks.json. It wrote no report and recorded no FREEZE check.
- Part 2 (this validator): This validator (2026-12-13): read validate.py critically and re-ran both scripts (results byte-identical); did the FREEZE check; judged the recorded erratum; applied the verdict rule independently (verdict_own.py, B = 20000); extended the census recount from 81 to all 5400 cells; replayed 22 F4 cells with the hash-verified binary; certified every one of the 60,000 yield targets against an independent coverage set; audited every README block for [pcc:unverified]; regenerated the figure in scratch; checked l3_baselines.json against its L3 source; listed what was not checked.

## Checks

| id | check | result |
|---|---|---|
| C0 | Frozen artifact set and binary binding | pass |
| C1a | Re-run validate.py; compare with checks.json | pass |
| C1b | Re-run census_recompute.py; compare with census_recompute.json | pass |
| C1c | Read validate.py before trusting checks.json: what it tests, and its limits | pass_with_errata |
| C2 | FREEZE check: five frozen files, hashes, and every cell after the freeze commit | pass |
| C3 | Frames, seeds and commands for every census, cost and yield cell; completeness | pass |
| C4 | Isogeny arithmetic: E' = E/<T0>, #E' = #E = 8r, transport charge | pass |
| C5 | Certificate discipline for coverage: exact m = 2 recount on ALL 5400 census cells | pass |
| C6 | Replay of recorded F4 cells with the hash-verified binary | pass |
| C7 | Per-target certificate for the yield cells (hit <=> target is a sum of two base points) | pass |
| C8 | P7 instrument control and binary binding | pass_with_errata |
| C9 | Predictions P1-P7 recomputed three ways | pass |
| C10 | Verdict rule applied (PROTOCOL.md 'Verdict rule') | pass |
| C11 | Erratum judgment: README 'cost ratio within 1e-5 all 9' (earlier validator: medium) | fail_on_this_sentence |
| C12 | README quoted numbers vs analysis.json and raw data | pass_with_errata |
| C13 | [pcc:unverified] on every result sentence | pass_with_errata |
| C14 | Figure eprime_engine.png matches the analysis | pass |
| C15 | L3 baselines (P1 reference) vs their source | pass |
| C16 | Reporting contract: boundary, table, ratio, unit, arms priced; m = 83 / ECC2K-130 | pass |

### C0  Frozen artifact set and binary binding  ->  pass

- git rev-parse febaf1d39d:research/curve25519_eprime_engine_20261205 = da1771e6b978b74eb281b5be27a3c4bfa43a13ea; the same tree at origin/main dd171daa92, at 6996ad0344 (HEAD at dispatch) and at e2e6b7efa2 (HEAD after the caller switched branches mid-run)
- git diff --stat ef6b86f87c febaf1d39d -- study: only eprime_engine.svg and figure.py differ (the earlier validator's frozen/ tree was ef6b86f87c, tree 7cb994d2; file-hash diff of frozen.sha256 against my extraction shows exactly those two files)
- sha256 /home/user/crypto/target/release/curve25519_family = a7d8ee6a3c83983f5d25a225447c756a6c538c792f87683aca174a11f66aead4 (now, and in p7/binary_sha256_at_dispatch.txt, and in ext.bin_sha256 of all 5557 cells)
- src tree (git rev-parse 2de7c113d3:src = dc7ebbfb49:src = febaf1d39d:src) = a9c9a252f9ce...; binary NOT rebuilt (see not_checked)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/v2.sha256; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/frozen.sha256; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/p7/binary_sha256_at_dispatch.txt

### C1a  Re-run validate.py; compare with checks.json  ->  pass

- python3 validate.py <tree> out.json report_pdf.txt on the earlier frozen/ tree (ef6b86f87c) and on my extraction of febaf1d39d: both outputs are byte-identical to checks.json (sha256 58fb5dd38769089162a4dfe90cf084b3fa7ca75fc16faffd8a020d52dead2e05; recursive diff: 0 differences)
- validate.py's inputs are unchanged between the two trees (the SVG and figure.py are not read); report_pdf.txt equals pdftotext -layout of the final REPORT.pdf
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/checks_on_frozen.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/checks_on_final.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/checks.json

### C1b  Re-run census_recompute.py; compare with census_recompute.json  ->  pass

- 81 cells (j <= 2): census_recompute.json reproduced byte-identically (sha256 c63f97d5e9763b166964800817a1f53a903056a76d3fe5da3e3892c8bd3601a1); log identical apart from timing lines
- its definition checked against subcensus() in src/bin/curve25519_family.rs (L1994-2043): signed base over V = [lo, lo+2^t), exactly-two-point sums, distinct R != O with [r]R = O: equal to the script's m2
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/census_recompute_rerun.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/census_recompute.json

### C1c  Read validate.py before trusting checks.json: what it tests, and its limits  ->  pass_with_errata

- Tests what it claims: splitmix64 rewritten from the reference constants reproduces ext.lo of 5554 cells; every record key it reads is indexed with [] (no .get), so a missing key would raise KeyError; the isogeny model, orders, 2-torsion and phi are recomputed with its own EC code (50/50 random points map onto E2, orders equal and = 8r, phi(order-r point) has order r); P1-P6 are recomputed from raw cells with its own bootstrap (B = 2000, seed 20261205), decisions equal analysis.json in every cell
- Limits found: (a) its P7 reads control_check.json['ok'] (the producer's file), so P7 independence rests on the p7/ replays, which I compared myself (C9); (b) FREEZE_COMMIT_TIME is hard-coded (I recomputed it from git: 2026-12-05T22:59:17Z, equal) and compared as strings (fine for same-format ISO-Z; my freeze_check.py parses datetimes); (c) its README-tag test covers only the '## Answer' section, so the Reading bullets, Unit note and figure caption were never audited (my E3); (d) it recorded readme_run_yield_window_claim '23:01 to 01:29' against actual_yield_first_started '2026-12-05T22:59:53Z' but raised no erratum (my E2)
- producer's frozen analyse.py uses .get on r.get('complete'), rw.get('inconsistent'), c.get('multiplications'/'inversions'): validate.py indexes all of these with [] over all 5557 cells without KeyError, so no silent None == None (lesson L-99ee952350b2)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/validate.py

### C2  FREEZE check: five frozen files, hashes, and every cell after the freeze commit  ->  pass

- FREEZE.md does not print a hash: it says the freeze commit is 'the commit that adds this file'; git log --diff-filter=A -- FREEZE.md gives dc7ebbfb49 (also in run.log line 1 'freeze-commit dc7ebbfb49' and README.md). Committer time = author time = 2026-12-05T22:59:17+00:00 (git show -s --format=%cI dc7ebbfb49)
- sha256 of PROTOCOL.md, run_cells.py, analyse.py, control_check.py, l3_baselines.json from `git show dc7ebbfb49:path`, from `git show febaf1d39d:path` and from the working tree (HEAD e2e6b7efa2) all equal FREEZE.sha256: 6895a8da..., 978d53bd..., 01d781f7..., d82c2dd2..., 4876d4d2... (sha256sum -c: five OK); FREEZE.sha256 byte-identical at freeze and final
- ext.started_utc of all 5557 cell files (5400 census, 150 cost, 4 yield, 3 twoisog), parsed as datetimes: n_not_after_freeze = 0; earliest census_k16_t4_E_j0.json 2026-12-05T22:59:53+00:00 (36.0 s after the freeze commit), latest yield_k16_t5_Ep.json 2026-12-06T00:32:52+00:00
- cells/ absent from the freeze commit tree (0 ls-tree entries); no cell file modified or deleted between dc7ebbfb49 and febaf1d39d (git log --diff-filter=M / D over cells/: empty); smoke/ (585 files, role-8 seeds) is the only data-like content at the freeze commit and analyse.py reads cells/ only. The freeze commit's analysis.json/md are the smoke analysis (n = 20 frames; instrument_valid False), later overwritten
- limit: commit timestamps are self-reported by git; the 36 s gap and run.log launch line 22:59:53Z agree with them
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/freeze_check.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/freeze_check.py

### C3  Frames, seeds and commands for every census, cost and yield cell; completeness  ->  pass

- {"n_checked": 5554, "lo_mismatch": {"n": 0, "first": []}, "seed_mismatch": {"n": 0, "first": []}, "cmd_mismatch": {"n": 0, "first": []}, "frame_field_mismatch": {"n": 0, "first": []}, "name_meta_mismatch": {"n": 0, "first": []}}
- {"cell_counts": {"census": 5400, "cost": 150, "yield": 4, "twoisog": 3, "total": 5557}, "census_ok": true, "cost_ok": true, "cost_cells_incomplete": [], "yield_cells_incomplete": []}
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/checks.json (check3_frames_seeds, completeness)

### C4  Isogeny arithmetic: E' = E/<T0>, #E' = #E = 8r, transport charge  ->  pass

- k = 16, 18, 20: every boolean in check6_isogeny true (E_ab_match, E2_ab_match, w_string_match, orders_equal, r_is_prime, order_is_8r, twist_is_4_r_twist_prime, two_torsion_match, E_has_one_rational_2torsion, generator_on_E2, generator_order_r, phi_of_order_r_point_has_order_r); phi_random_points_on_E2 = '50/50' for each k; orders 65672 / 263096 / 1049624 for both curves
- transport charge = 2 + 1 * 1.5 * ceil(log2 p) = 26 / 29 / 32 multiplications (matches analysis.json transport.*.charged_mults_per_target); the isogeny formulas also read from quotient_weier() and phi_to_e2() in the Rust source and agree
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/checks.json (check6_isogeny)

### C5  Certificate discipline for coverage: exact m = 2 recount on ALL 5400 census cells  ->  pass

- census_recompute.py over j <= 199 on the extracted final tree: 'checked 5400 mismatches 0' (columns, base_points, m2, v_size, r, p all equal to the recorded values in every cell); the earlier validator's recount was 81 cells, this extends it to all of them
- the recount uses the validator's own EC code (affine Weierstrass add, Atkin sqrt for p = 5 mod 8), independent of the Rust solver
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/census_recompute_full5400.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/census_recompute_full5400.log

### C6  Replay of recorded F4 cells with the hash-verified binary  ->  pass

- 22 cells replayed with RAYON_NUM_THREADS=1 and the ext.cmd of each record (binary = p7/curve25519_family.copy, sha256 a7d8ee6a...): all 18 j = 0 cost cells (k 16/18/20 x t 4/5/6 x E/E') and the first 300 (t = 4) / 100 (t = 5) targets of the four yield cells; every per-target field except wall ms (target_x, field_ops, complete, inconsistent, timed_out, basis_len, degree_reached, max_cols, max_rows, solving_degree(_max), steps) and every system descriptor equal: 'cells 22 fail 0'
- limit: 18 of 150 cost cells and prefixes of the yield cells, not all; counted field_ops is a unit of this binary (see Unit note: 3.336x / 2.663x against the 2026-11-15 binary), not validated against an external reference
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/replay.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/replay.log; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/replay.py

### C7  Per-target certificate for the yield cells (hit <=> target is a sum of two base points)  ->  pass

- for all 60,000 targets of the four yield cells, an independent set of covered abscissae {x(P+Q): P, Q in signed base over V, [r]R = O} was built with the validator's own EC code; engine hit (complete and not inconsistent) == target_x in covered set for every target: 'TOTAL targets 60000 mismatches 0' (hits 50, 45, 51, 102; hit_not_covered 0, covered_not_hit 0 in every cell)
- consequence: P5's deviations (z = -1.11, -1.18, +1.08, -1.38) are pure target-sampling noise, not engine misses; each hit is certified by membership of an independently computed set (the engine does not output the decomposition itself)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/cert_hits.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/cert_hits.py

### C8  P7 instrument control and binary binding  ->  pass_with_errata

- three controls re-run by the earlier validator on the hash-verified binary copy; I compared the outputs with the recorded flat-study cells (git show febaf1d39d:research/curve25519_flat_exponent_20261115/cells/...): target_x sequences identical in all three (6 targets each), field_ops identical to the producer's control_check.json, unit ratios new/recorded = 3.336, 2.663, 3.336 (disclosure; control_check.json unit_factor_constant False, as disclosed)
- binary sha in every cell record = freeze value (5557/5557)
- binary-to-source binding (a7d8ee6a... built from engine commit 2de7c113d3) was not rebuilt here; the source tree is identical at 2de7c113d3, dc7ebbfb49 and febaf1d39d, and the binary's behaviour reproduces the records (C6, C8)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/p7/; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/verdict_own.json (P7 block)

### C9  Predictions P1-P7 recomputed three ways  ->  pass

- analysis.json, validate.py (B = 2000) and verdict_own.py (B = 20000, seed 777) agree on every decision; unrounded values in the JSON
- P1 held: 18/18 within 3 SE, max |z| = 2.5144 at (20, 6, Ep). P2 FAILED: (16, 5) pt 1.0273 below [1.04, 1.18] and CI [0.9574, 1.1005] includes 1; (18, 6) 1.1278 and (20, 6) 1.1256 above [1.01, 1.11]; (16, 6) 1.0445 CI [0.9940, 1.0990] includes 1 (allowed: 2 of 3 must exclude). P3 held: all ratios in [0.9999, 1.0001], descriptors identical (single-valued over all frames). P4 FAILED: (16, 5) upper bound 1.0374 (study, B = 500) / 1.0419 (B = 2000) / 1.0447 (B = 20000); the other five t = 4, 5 cells have upper bounds <= 0.9867; transport share max 2.77e-6 < 1e-3. P5 held: 50/58.5, 45/53.6, 51/43.9, 102/117.0, |z| <= 1.38. P6 held 8/9: (16, 5) 0.919 [0.856, 0.985]. P7 held
- bootstrap noise does not touch any decision: nearest margins are (18, 5) P4 upper 0.9856-0.9893 vs 1 and (16, 6) P2 CI lower 0.9936-0.9940 vs 1 (neither is decisive for the verdict)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/verdict_own.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/checks.json (check4_recomputed); /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/checks_on_final.json

### C10  Verdict rule applied (PROTOCOL.md 'Verdict rule')  ->  pass

- instrument valid iff P1, P5, P6, P7: all four hold -> valid. Lead confirmed iff P2, P3, P4: P2 fails, P3 holds, P4 fails -> 'not confirmed; failed: P2, P4' (validate.py verdict_by_protocol_rule and verdict_own.py verdict agree)
- analysis.json predictions.verdict = 'lead not confirmed at engine level: report which prediction failed' (consistent; it does not itself name P2 and P4); README Answer: 'the lead is not confirmed at engine level under the frozen rule, because P2 and P4 failed' (consistent and names them)
- README wording 'the failures are failures of the preregistered magnitudes, not of the direction' glosses that P2 at (16, 5) also failed its CI-excludes-1 clause (E5)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/verdict_own.json; /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/rerun/validate_final.stdout

### C11  Erratum judgment: README 'cost ratio within 1e-5 all 9' (earlier validator: medium)  ->  fail_on_this_sentence

- README item 1 (verbatim): 'The mean counted `field_ops` per target agree between E and E' to within 1e-5 in all 9 (k, t) cells (ratio 1.000, ...'; heading: 'The F4 cost per target does not depend on the curve at all'; Answer paragraph: 'The cost side is exactly neutral'; figure caption: 'the F4 cost ratio per target (identically 1)'; the same words are in REPORT.pdf
- analysis.json cost.*.ratio - 1: 16|4 +2.56e-7, 16|5 +6.12e-6, 16|6 -3.59e-6, 18|4 +1.62e-6, 18|5 -4.76e-8, 18|6 +4.2015e-5, 20|4 +2.49e-7, 20|5 +7.89e-9, 20|6 -1.70e-7; (18, 6): E = 3030831824.9, E' = 3030959163.96 field_ops/target, ratio 1.0000420145581663, CI [0.9999346977612282, 1.0002217555780708]
- verdict on the wording: WRONG as a literal bound in 1 of 9 cells ((18, 6) misses 1e-5 by a factor 4.2; 8 of 9 meet it, worst 6.12e-6 at (16, 5)), and OVERSTATED as 'exactly', 'at all', 'identically 1' (no cell has ratio exactly 1; per-target CV at (18, 6) is 2.25e-4 for E and 3.70e-4 for E', so the 4.2e-5 gap is within noise, z = 0.52). Correct in substance: P3 (band [0.90, 1.10], descriptors identical) holds with margin > 2000x. The committed figure's own middle panel carries the offset label '1e-5 + 1' and shows the (18, 6) point at about 4.2
- severity: low (revises the earlier validator's medium): no prediction, verdict or headline depends on it; fix by wording ('within 5e-5 in all 9 cells, within 1e-5 in 8')
- paths: research/curve25519_eprime_engine_20261205/README.md (item 1, Answer); research/curve25519_eprime_engine_20261205/analysis.json (cost); research/curve25519_eprime_engine_20261205/eprime_engine.png

### C12  README quoted numbers vs analysis.json and raw data  ->  pass_with_errata

- every number in Answer items 2-5 and the Reading bullets recomputed (validate.py r7 readme_claims: all true except the cost 1e-5 sentence): coverage ranges 1.17-1.28 / 1.03-1.10 / 1.04-1.13, CI excludes 1 in 7 of 9 (not (16, 5), (16, 6)), cost per relation 0.78-0.86 / 0.91-0.97 / 0.89-0.96 with every t = 4 upper bound < 1, P4 single failure (16, 5) upper 1.037, yield 50/58.5 45/53.6 51/43.9 102/117.0, P1 18/18 largest |z| 2.51 at (20, 6, E'), z = -2.31 / -1.00 (E) and 1.12 / 2.51 (E'), P6 8/9 with (16, 5) 0.919, transport share below 3e-6 (max 2.77e-6), L3 t = 6 ratios 1.055-1.059, L3 t = 4 ratios 1.206-1.236 (README says 1.21 to 1.24; PROTOCOL.md, frozen, says 1.22 to 1.24: the README is the one that matches l3_baselines.json)
- README 'Run' section: census 22:59-23:01 and cost 23:01-23:24 hold; yield 'from 23:01' is wrong (E2). Class paragraph's sha a7d8ee6a... and commits dc7ebbfb49 / 2de7c113d3 match FREEZE.md and run.log
- imported rho distance (18x at w = 0, 9.6e5x at 0.1, 5.9e6x at 1) equals research/curve25519_frame_search_20261103/README.md L110-111 verbatim; imported, not recomputed
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/checks.json (check7_readme)

### C13  [pcc:unverified] on every result sentence  ->  pass_with_errata

- block-level audit of the whole README (not only '## Answer'): the Answer headline and items 1-5 and Reading bullet 3 carry the tag (10 occurrences)
- result-bearing blocks WITHOUT the tag: Reading bullet 1 (ratio 1.13, z = -2.31 / -1.00 / 1.12 / 2.51, 'about 0.8x cost per relation is real', 'about 4x the frames'), Reading bullet 2 (A/A 'about 8 % high'), Unit note (3.336 and 2.663), figure caption ('identically 1', crossed L3 ratios). Run, Class and Disclosures blocks are descriptive, not result sentences
- the placeholder line 'Validation: VALIDATION_SENTENCE' is present in README.md as expected, and also in REPORT.pdf (PDF text) and REPORT.typ, so the PDF must be rebuilt after the sentence is filled
- paths: research/curve25519_eprime_engine_20261205/README.md

### C14  Figure eprime_engine.png matches the analysis  ->  pass

- running the committed figure.py (copy in scratch) on the committed analysis.json and l3_baselines.json writes eprime_engine.png with sha256 prefix ac22f2d3184d1d77, identical to the committed PNG; the regenerated SVG equals the committed SVG after removing the date and generated ids; figure.py reads analysis.json, whose numbers equal my recomputation (point ratios to 1e-9, CI endpoints within 0.007 for B = 500 vs 2000)
- visual read of the 55-dpi PNG (approximate, consistent with analysis.json): left panel points 1.28 / 1.17 / 1.17 at t = 4, 1.03 / 1.09 / 1.10 at t = 5, 1.04 / 1.13 / 1.13 at t = 6 with L3 crosses and shaded P2 bands [1.12,1.33], [1.04,1.18], [1.01,1.11]; right panel 0.78-0.86 / 0.91-0.97 / 0.89-0.96; middle panel is the 1e-5-offset axis (E4/E1 note)
- paths: /tmp/claude-0/s/445972754893/scratchpad/validator_eprime/figrun/eprime_engine.png; research/curve25519_eprime_engine_20261205/eprime_engine.png

### C15  L3 baselines (P1 reference) vs their source  ->  pass

- l3_baselines.json (30 cells, n = 2000): mean_D and sd_D equal research/curve25519_wave7_untried_20261122/L3_translated_involution/analysis/summary.json in all 30 cells; K = 2000 from L3 data/k16/meta.json and L3 PROTOCOL.md L47
- paths: research/curve25519_eprime_engine_20261205/l3_baselines.json

### C16  Reporting contract: boundary, table, ratio, unit, arms priced; m = 83 / ECC2K-130  ->  pass

- component study (README Class): E' against E in one binary, one unit (counted field_ops per target; derived field_ops per relation), ratios with 95 % intervals, phases separated (census, cost, yield), the reference arm E and the A/A null are reported with the same unit, the E' arm carries the transport charge (26-32 multiplications, share <= 2.77e-6)
- no cross-method ranking and no section 5a band is claimed (README: 'not a leaderboard row'; no GAE pricing in the study), so the lesson L-546d37ca7750 band recompute does not apply; no m = 83 or ECC2K-130 content (grep: none); no ecbench session is claimed or needed; the rho distance is imported and cited [pcc:unverified]
- paths: research/curve25519_eprime_engine_20261205/README.md

## Errata

- **E1 (low)**: README item 1 / Answer / figure caption / REPORT.pdf: 'to within 1e-5 in all 9 (k, t) cells', 'does not depend on the curve at all', 'exactly neutral', '(identically 1)' are wrong as a literal bound at (18, 6) and overstated elsewhere
  - evidence: analysis.json cost['18|6']: E 3030831824.9, Ep 3030959163.96, ratio 1.0000420145581663 (|ratio-1| = 4.2015e-5 = 4.2x the stated bound); other eight cells 7.9e-9 to 6.12e-6; per-target CV 2.25e-4 (E), 3.70e-4 (Ep) at (18, 6); figure middle panel offset '1e-5 + 1'
  - effect: none on P3, the verdict or the headline; suggested wording: 'agree to within 5e-5 in all 9 cells (within 1e-5 in 8); consistent with target noise'
- **E2 (low)**: README 'Run': 'Yield: ... 23:01 to 01:29 (2026-12-06) UTC' - the first yield cell started at 22:59:53Z, not 23:01
  - evidence: yield_k16_t4_E.json ext.started_utc = 2026-12-05T22:59:53Z; run.log line 2 '2026-12-05T22:59:53Z phase=yield'; last yield cell ends 2026-12-06T01:28:57.6Z (start 00:32:52Z + wall_s 3365.565)
- **E3 (low)**: Result-bearing README blocks without [pcc:unverified]: Reading bullets 1 and 2, Unit note, figure caption (PROTOCOL.md: 'Every result sentence will carry [pcc:unverified]'; the earlier validator checked only '## Answer')
  - evidence: block audit in this report (C13); bullet 3 of the same Reading section carries the tag
- **E4 (low)**: Frozen analyse.py implements P7, the P4 transport-share clause and the P3 descriptor comparison more weakly than PROTOCOL.md states: P7 = control_check.json['ok'] only (no check that every cell's bin_sha256 equals the freeze value); P4 'held' ignores the 'transport share < 1e-3' clause; descriptors are compared on the last cell per (k, t, arm). analysis.md prints 'P7 ... held ()' and analysis.json's verdict string does not name P2 and P4
  - evidence: analyse.py lines for pred['P7_binary_and_recorded_cells'], P4 held, desc[(...)]; independent verification: sha in 5557/5557 cells, max transport share 2.77e-6, descriptor sets single-valued over all frames, so every omitted clause holds; analyse.py is pinned by FREEZE.sha256, so any correction goes in a sibling note, not an edit
- **E5 (low)**: README Answer headline says the failures are 'failures of the preregistered magnitudes, not of the direction'; at (16, 5) P2 also failed its CI-excludes-1 clause (CI [0.9598, 1.0978] in analysis.json), at (16, 6) the CI includes 1, and A/A at (16, 5) is 0.919; the direction is established with a CI excluding 1 in 7 of 9 cells (item 2 says so)
  - evidence: analysis.json census['16|5'].ratio_Ep_E lo 0.9598 hi 1.0978; census['16|6'] lo 0.9936; verdict_own.json P2 cells

## Notes and disclosures

- FREEZE.md does not print the freeze hash (it defines it as the commit that adds FREEZE.md); dispatch premise corrected: dc7ebbfb49
- PROTOCOL.md (frozen) says L3's t = 4 ratio is 1.22 to 1.24; l3_baselines.json gives 1.206 to 1.236 (README says 1.21 to 1.24, which is right); not an error of the README
- analysis.md prints the (18, 6) cost-ratio CI as '[1.000, 1.000]' (3 decimals), which hides the 4.2e-5 deviation; the JSON has the digits
- The shared worktree's HEAD moved during this run (6996ad0344 -> e2e6b7efa2, branch claude/curve25519-eprime-validation-179714675225862, by the caller); the study tree is identical at all of them and every check read git objects or the scratch extraction (lesson L-f6351b15d194)
- I ran 'git fetch origin main' once (network read; it printed 'cannot lock ref refs/remotes/origin/main' because another process had moved it); no working-tree file was touched. No file in the repository was edited; everything was written under the scratch directory
- Not run, per the dispatch's no-repository-edits rule: tools/lessons.py outcome / test / add (they write docs/lessons/). Suggested records for the caller: lesson-test pass for L-99ee952350b2 (keys verified with [] indexing), L-f6351b15d194 (git archive extraction held while HEAD moved), L-3f39e1d8b3a9 (binary hash unchanged at dispatch and now); candidate lesson: a tag audit must cover every README section, not only the Answer; a per-target hit-vs-independent-coverage certificate is cheap for Semaev-type yield cells

## Not checked

- binary-to-source binding: curve25519_family a7d8ee6a... was not rebuilt from engine commit 2de7c113d3 (the crate is a very large multi-target workspace; the dispatch did not require it); its behaviour reproduces recorded cells (C6, C8)
- README Disclosures claims: '11 tests pass; rustfmt clean; clippy -D warnings fails only on pre-existing unknown-lint names' not re-run
- 132 of 150 cost cells and the tails of the yield cells were not replayed (18 and prefixes were; the census was recounted in full and every yield target certified)
- absolute field_ops unit not tied to an external reference (upstream counter change 3.336x / 2.663x is disclosed, not bisected); only within-binary ratios are claimed and checked
- imported rho distance not recomputed (quoted from curve25519_frame_search_20261103/README.md L110-111)
- no pcc ledger canary, CI state, PR state, research-kb queries (no literature or novelty claim is made by the study or by me), REPORT.pdf rebuild from REPORT.typ (PDF text compared with README: every README Answer/Reading number appears in the PDF text)
- commit timestamps cannot be authenticated beyond git's own metadata

## Suggested text for the README line `Validation: VALIDATION_SENTENCE` (and for REPORT.typ, then rebuild the PDF)

Validated by two independent agents (pass_with_errata, report: validator-report.md/json): freeze hashes and every cell start after commit dc7ebbfb49 hold, the exact m = 2 census was recounted on all 5,400 cells and every one of the 60,000 yield targets certified against an independent coverage set with no mismatch, 22 F4 cells replayed exactly, and the frozen verdict rule re-applied from the raw cells gives the same result as the README (instrument valid; not confirmed at engine level because P2 and P4 failed); the errata are wording (the 'within 1e-5 in all 9 cells' cost sentence is wrong at (18, 6), 4.2e-5), a run-window time, missing [pcc:unverified] tags on post hoc sentences, and analysis-script clause omissions, none of which changes any prediction or the verdict [pcc:unverified].

## Reproduction

Scripts and outputs are under /tmp/claude-0/s/445972754893/scratchpad/validator_eprime; sha256 in validator-report.json `artifacts`. Commands: `/tmp/claude-0/rv/bin/python validate.py v2/research/curve25519_eprime_engine_20261205 out.json report_pdf.txt`; `python3 census_recompute.py v2/research/curve25519_eprime_engine_20261205 out.json 199`; `python3 freeze_check.py /home/user/crypto v2/research/curve25519_eprime_engine_20261205/cells out.json`; `python3 replay.py v2/research/curve25519_eprime_engine_20261205/cells p7/curve25519_family.copy out.json`; `python3 cert_hits.py v2/research/curve25519_eprime_engine_20261205 out.json`; `/tmp/claude-0/rv/bin/python verdict_own.py v2/research/curve25519_eprime_engine_20261205 p7 out.json`.
