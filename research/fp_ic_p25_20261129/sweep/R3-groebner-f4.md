# R3 Groebner / F4 reader: the lab's F4 state for prime-field index calculus (2026-11-29)

Reader R3 of the p^(2/5) prime-field IC sweep. Read-only; one note. Paths are relative to
`/home/user/crypto` (`crypto:`). Every lab number is `[pcc:unverified]` unless a pcc id is named; none is.
Labels: measured = read from a recorded file; claimed = a document says so, no file read; derived =
arithmetic on recorded values; open. research-kb: ToolSearch "research-kb" returned no such server, so
kb_status / search_knowledge were not run; swept by grep and reading. No source_ids to record.

## 0. Bottom line

1. The lab's prime-field F4 evidence is about **PKM-style tower factor bases** (Kummer y->y^2, Dickson
   torus y->y^2-2, Velu 2-isogeny towers) solved with `f4_fp` / `f4_fp_tower` under **grevlex, unit
   degree, normal selection**. The solving degree D rises with the tower depth t, not with p. For
   m=2, D is 3,4,4,4,4,5,5,5,5,6 for N=2..20 in steps of 2 (section 2; sequence from the committed fixed-p ladder, pkm_matched_prime README:5). It is not flat.
2. The Boolean side (inherited-F4, M4GB, F6-IC, dreg_*, boolean_f4_*) is mostly **binary Weil descent**
   and does not transfer. Do not read its numbers as prime-field evidence.
3. The only prime-field lever that changed D (not just the constant) is the degree-32 five-Velu
   membership map: D 6 -> 5, F4 multiply-adds about 32x lower, matrix nonzeros about 6x lower. It is a
   small-instance (13/14-bit) result, still 2.2e5 to 5.3e5 times the matched rho.
4. The exponent question (does D stay bounded as N grows at fixed m) is **not settled for m>=4**:
   m=8, N=12 reached D=8 with a finished F4 (msolve), the kill rule fired, m=9 and m=10 are
   inconclusive on memory.

## 1. What prime-field decomposition systems are solved with F4

- Semaev S_{m+1} on E(F_p) written over a **PKM tower**: free abscissa unknowns u_k plus tower
  variables y_j with y_j^2 = a*y_j*y_{j+1} + b*y_{j+1} + c*y_j + d, which are a Groebner basis under grevlex
  with leading monomials y_j^2, so the tower equations never enter a matrix (`crypto:src/cryptanalysis/f4_fp_tower.rs:11-30`, measured design statement in the source).
  Families: Kummer (needs 2^t | p-1), Dickson norm-one torus (2^t | p+1), 2-isogeny / Velu towers on an
  auxiliary curve (`f4_fp_tower.rs:14-18`; `crypto:research/pkm_nist_pm1_20261122/README.md:5-16`, which also says
  the Dickson torus is not the paper's section 3.4 auxiliary-curve construction).
- Chain presentation: S_{m+1} is split as S_3 links with intermediate abscissae e_k; only the last link
  reads the target (`crypto:research/f4_prefix_root_20261109/README.md:22-30`, Boolean chain, same shape).
- Symmetric variant: S_{m+1} written in elementary symmetric functions e_k before expansion; m=3: one
  degree lower and about 10x narrower matrices; m=4 N=12: 8-9 ms against 66-70 s for the plain chain,
  matrices 5.9x narrower (`crypto:research/pkm_symmetric_lead1_20261026/README.md:18-27`, measured).
  D=8 at m=4 is the degree of S_5(e) itself, so D cannot rank the arms there (same file, line 24-27).
- Factor bases tried: Kummer coset of mu_{2^t} (`L(x) = (x/g)^(2^t) - 1`), Dickson `D_{2^t}(x) - c`, interval
  bits, degree-32 five-Velu isogeny map (`crypto:research/pkm_nist_pm1_20261122/README.md:5-10`;
  `crypto:research/pkm_groebner_speedup_20261126/REPORT.md:30-45`).
- Other `f4_fp` consumers (not PKM): Joux-Vitse / Nagao decompositions on a genus-2 cover of E(F_{p^6}),
  `jv_cover`, p = 53, 101, 251; `jv_quartic`, `jv_quintic`; `glv_gaudry`; the F_29/F_31 coordinate thread
  (`crypto:src/cryptanalysis/f4_fp.rs:3-9`). These are extension-field or exotic-coordinate targets, not a
  prime-field Semaev decomposition at scale.
- Default IC oracle for m=2 is `DecompositionStrategy::PairTable`, which calls neither F4 engine
  (`crypto:research/f4_groebner_speed_leads_20261116/README.md:7-9`, claimed). So F4 speed levers do not move any
  m=2 IC row.
- Binary canonical profile `semaev-groebner-f2m17-v1` applies to **binary** Groebner/Semaev benchmarks only
  (`crypto:docs/ic/GROEBNER_FIELD_POLICY.md:3-16`). It gives no prime-field policy; there is none in the four read docs.

## 2. Measured solving degrees and widths (D / max_cols / steps) by m, N, p

Engine `f4_fp` or `f4_fp_tower` (grevlex, degree bound, unit grading), msolve D where noted. N = number
of tower-chain unknown bits (cell size in the lab's tables). All `[pcc:unverified]`, measured.

Kummer, m=2 (D / width / steps), identical at p2 (31-32 bit), v2=40, 48, 56 and P-224 (v2=96), 74 cells, 0 differences
(`crypto:research/f4_generic_field_20261015/README.md:158-190`, table rows computed as README line = table line + 79):

| N | D / max_cols / steps | N | D / max_cols / steps |
|--:|:--|--:|:--|
| 2 | 3 / 4 / 2 | 12 | 5 / 1231 / 13 |
| 4 | 4 / 16 / 4 | 14 | 5 / 2304 / 15 |
| 6 | 4 / 56 / 6 | 16 | 5 / 4789 / 17 |
| 8 | 4 / 152 / 8 | 18 | 5 / 8644 / 20 |
| 10 | 4 / 337 / 10 | 20 | 6 / 33446 / 24 (v2=40,48,56, P-224) |

Kummer m=3: N=6 5/164/10; N=9 6/1186/16; N=12 6/5019/18; N=15 7/31397/24 (v2=40, 3.186e12 multiply-adds, 1330 s).
Kummer m=4: N=8 6/1049/21; N=12 7/9452/29 (5.160e10 multiply-adds). Dickson torus P-192, m=2, N=20: 6/33426/24
(`crypto:research/f4_generic_field_20261015/README.md:176-177,203-210`).
Dependence on p: none seen. D, width, steps and multiply-add count are equal at 45, 52, 61 and 224 bits
(same file, ~line 114-120, claim H_same, measured). Matched primes k*2^t+1 (t=5..9, 12 to 20 bits): D = 4,5,5,5,5 for both tower and null
(`crypto:research/pkm_matched_prime_20261106/README.md:9-15`), slope +0.2 per t, "line stays closed" (line 7).
Fixed p = 2013265921 ladder (msolve D, max_cols): m=2 t=6..9 D=5, cols 2064, 4333, 8385, 14284; t=10 N=20 D=6, cols 50822 (timed out at 2701 s)
(`crypto:research/ic_next10_20261014/03-pkm-degree/results.csv:2-10`); m=3 t=3 D=6 cols 2997; t=4 D=6 cols 12287; t=5..8 D=7 cols 82416..194887 (all hit the wall, verdict none);
m=4 t=2 D=6 cols 1906 (same file, lines 11-21).
Symmetric tower, p=786433, m=3: D over N=6,9,12,15,18 is 4,5,5,6,6; lead "bounded D" stays open, N=21 is the discriminating cell
(`crypto:research/pkm_symmetric_lead1_20261026/README.md:18-23`).
Kummer chain at large m (msolve, p fixed): m=6 D=6 at N=6..10, 7 at N=11..14; m=7 D=6 at N=7, 7 at N=8..11; m=8 D=7 at N=8..11
(`crypto:research/pkm_m8_runs_20261115/README.md:38-42`). m=8 N=12: D_PC = 8 on both draws, finished F4, GB={1}, 60 rounds,
2499 s and 1982 s, peak 7.4 GB, matrix 153291 x 202495 in one degree-7 round (`crypto:research/pkm_m8_settle_20261115/README.md:87-89`, delta_7 = 88129 at line 68).
m=9 N=13,14 have D_PC >= 8 by closure certificate (lines 74-75). m=10 N=12: no value (line 96). Slope sigma = 0.200 >= alpha* = 0.1561 at m=8: KILL
(lines 114-118, derived rule from the parent's cost model).

## 3. Engines: order, selection, reduction, what is counted

- `f4_fp`: normal (degree-by-degree) selection, degree bound D, Gebauer-Moller B, M, F on by default, no F5 signatures, no sugar
  (`crypto:src/cryptanalysis/f4_fp.rs:12-16,57-58`). Order option is lex, grlex or grevlex (`crypto:src/cryptanalysis/groebner_f4.rs:68-75`); the tower engine
  fixes grevlex with variable 0 largest (`crypto:src/cryptanalysis/f4_fp_tower.rs:29`). Step = symbolic preprocessing, Faugere-Lachartre `B' = A^-1 B`, `D - C*B'`, dense RREF
  on columns no reducer leads; full-rank exit ends a step (`f4_fp_tower.rs:51-60`).
- Reported per run: `solving_degree`, `solving_degree_max` (highest productive step; the framework's D), `max_cols_to_solution`, `max_cols`, `max_rows`,
  `field_ops` (F_p multiplications in row reduction) (`f4_fp.rs:2782-2820`).
- **Counted**: field multiplications in row reduction (`FIELD_OPS`). **Not counted**: pair selection, matrix assembly, sorting; a partial `NATIVE_OPS` counter covers
  divisibility tests and monomial-table probes and is stated to be a lower bound (`f4_fp.rs:146-163`). Under AGENTS.md 5a the unpriced work is therefore a floor
  on cost, so S/rho values built on `field_ops` are lower-bound comparisons (`crypto:research/f4_fp_ic_effect_20261018/README.md:19`).
- **Weighted grading**: the only weights in `f4_fp` are `Z/3` weights used to split a weight-homogeneous step into three independent blocks; they do not change the
  degree used for selection (`f4_fp.rs:1264-1270`). A true radix / weighted degree was tried in `pkm_groebner_speedup`: m=2, t=8 Kummer refutations, unit D=5,
  max cols 4,789, 5.68e9 multiply-adds; radix 8 D=11, cols 3,818, 1.82e9 (3.1x fewer); radix 16 D=20, cols 7,660, 2.65e9. Radix 16 failed both gates and the study was
  stopped (`crypto:research/pkm_groebner_speedup_20261126/REPORT.md:5-23`, measured, development cell only). Weighted degrees are not comparable across rows (same file, line 18-19).
- Cap and arithmetic: p < 2^32 in `f4_fp_tower`; generic backend `f4_tower_generic` covers Fp52 IFMA, Fp64, P-192, P-224, wide limbs, with 2.18x to 2.57x over the u32/Fp64 engines and 0.48 to 14.5 ns per multiply-add
  by backend (`crypto:research/f4_generic_field_20261015/README.md:114-135`, measured).

## 4. Performance levers with measured gains (prime field only; Boolean ones listed once)

| lever | gain | scope | source |
|:--|:--|:--|:--|
| FL reducer block `B'` + lazy SIMD | quad_n9_p65521 10.25 s -> 6.85 s (1.50x); with symbolic fixes 5.12 s (2.0x vs start) | random quadratic systems, not IC | `crypto:docs/ic/GROEBNER_F4F5F6_AUDIT_20261010.md:143,291-299` |
| GM + packed monomials + interned preprocessing | main/new 29.8x (quad_n9), 54.1x (quad_n10); msolve/new 0.98 to 1.22 at 1 thread | same | `crypto:research/f4_fp_msolve_parity_20261011/README.md:10-16` |
| msolve vs f4_fp before that round | msolve 12-24x faster on square generic, level on overdetermined | same | `crypto:research/gb_cas_comparison_20261011/README.md:8-10` |
| blocked pair reduction | 0.78x time on quad_n10, 0.89x quad_n11 (1 thread) | same | `crypto:research/f4_fp_blocked_pairs_20261016/README.md:14-18` |
| f4-parallel default | sum of 13 benches 1.141x at 4 threads; quart_n3/cubic_n4 0.81/0.87 regress | same | `crypto:research/f4_groebner_speed_leads_20261116/README.md:41-47` |
| allocator and fewer allocations | jv_cover dlp p=53 wall 1.256x (jemalloc), +1.090x; jv_quintic 0.94x slower with jemalloc | Nagao, not PKM | `crypto:research/f4_inner_dispatch_20261120/README.md:8-12`; `crypto:research/f4_alloc_round3_20261121/README.md:10-17` |
| Hilbert stop + trace replay | wall 1.231x, counted S 1.32x; branch traces 1.042x counted | Nagao p=53 | `crypto:research/f4_round4_leads_20261121/README.md:10-14`; `crypto:research/f4_round5_finish_20261124/README.md:10-15` |
| earlier f4_fp rewrite in IC | S before/after 5.05x, F4 multiplications 7.7x fewer | jv_cover p=53,101 | `crypto:research/f4_fp_ic_effect_20261018/README.md:9-17` |
| symmetric PKM tower | one degree lower, about 10x narrower (m=3); 66-70 s -> 8-9 ms (m=4, N=12) | PKM | `crypto:research/pkm_symmetric_lead1_20261026/README.md:22-27` |
| degree-32 five-Velu map | D 6->5, cols 928->583, nnz 283k->47k, mult-adds 209.5 G -> 6.40 G; native reproduction 27.33x (14.0 G -> 0.513 G) | PKM 13/14-bit | `crypto:research/pkm_adaptive_sweep_20261123/ANALYSIS_F4_DEGREE32_20261125.md:11-20,50`; `crypto:research/pkm_groebner_speedup_20261126/REPORT.md:48-60` |
| Boolean inherited-F4 / F6-IC / gf2_elim | 1.8-3.2x kernel; F6-IC 1.36x at 275 pts; inherited F4 15-25x under M4GB per call | binary only | `crypto:docs/ic/GROEBNER_F4F5F6_AUDIT_20261010.md:135-141`; `crypto:docs/ic/GROEBNER_PERF_LEVERS_20261111.md:14-17` |

Effects of every row except the isogeny map and symmetric tower are constant-factor. None lowers the exponent.

## 5. What is open or refuted

- **Open, deciding**: whether D is bounded in N at m>=4 on prime fields. m=3 symmetric N=21 and m=10 N=12 need hosts above 13 GB
  (`pkm_symmetric_lead1 README:18-23`; `pkm_m8_settle README:96-103`). Prior kill at m=6,7,8 by OLS slope
  (`pkm_m8_runs README:38-39`, `pkm_m8_settle README:114-118`).
- **Refuted/closed**: matched primes do not flatten D (`pkm_matched_prime README:7`); D is independent of p (section 2); signature criteria do not pay on these systems
  (F5 prunes 4-8 percent of rows) (`GROEBNER_F4F5F6_AUDIT:360-364`); "prolonging to a higher Macaulay degree" does not buy a crossover (same lines); radix grading fails its gates
  (`REPORT.md:5-23`); Groebner-free linear 2+1 arm does not grow slower than the pair-table floor, 375x to 8,500x cheaper than S_3 F4 per relation
  (`crypto:research/groebner_free_matched_20261113/README.md:11-17`, Boolean cells).
- **Open, engineering**: cross-target Groebner trace / shared symbolic skeleton / memoised target-independent rows; only inherited-F4 does specialisation inside one tree
  (`GROEBNER_PERF_LEVERS_20261111.md:29-53`, listed as unexploited). Prefix-cached root was a null 0.989-1.006x (`crypto:research/f4_prefix_root_20261109/README.md:1`).
- **Open, accounting**: F4 counts omit native work; end-to-end gap for the best prime row stays 2.2e5 to 5.3e5 times matched rho
  (`ANALYSIS_F4_DEGREE32:50`). Per-target S5 build costs 3.05x the F4 stage in the symmetric m=4 toy; parametric S5 breaks even at 8.9 targets
  (`crypto:research/pkm_priced_20261115/README.md:19-31`, toy p=12289 only).
- **Open, infrastructure**: command route for 86,400 s jobs exists but has no L2 admission and no checkpoint; Spot reclaim lost 4 of the arity pods in 4-21 min, so large cells will be
  censored (`crypto:research/pkm_falldegree_unblock_20261107/README.md:65`).
- **Not prime-field**: M4GB (GPL-3, GF(p) p<=2^16 practical, GF(2^n) n<=16, no counter) is a Boolean/small-field backend; patch 0001 gives GF(31) 3.4-4.1x, GF(65521) 1.6-2.0x over upstream
  (`crypto:docs/ic/M4GB_INTEGRATION_ASSESSMENT_20261110.md:62-64,120-122`); no large-p or tower path (line 62-64). `dreg_*` and `boolean_f4_*` directories are Boolean
  closure-degree and GF(2) kernel studies (e.g. `crypto:research/dreg_high_arity_20261101/README.md:1`). Not read in full; titles and heads only.
- dreg-triage skill: the forecast (`dreg_forecast/v1`) has a `prime` preset for `factor-base-sweep`, is advisory, and never promotes a result
  (`/home/user/workspace/.agents/skills/dreg-triage/SKILL.md:20-45,60-75`).

## 6. Spot checks of the citations in this note (done before finalising)

- `f4_fp.rs:1264` Z/3 weight text: matches. `f4_fp.rs:153` "lower bound": matches. `f4_fp_tower.rs:29` grevlex text: matches.
- `GROEBNER_PERF_LEVERS_20261111.md:14-17` (15 to 25x): matches the file text.
- `pkm_m8_settle README:87` GB={1} finish: matches grep; table rows 64-75 match grep.
