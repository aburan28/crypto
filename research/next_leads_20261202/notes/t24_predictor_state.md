# T24 fall-space closure predictor: exact model, data and scoring state

**Scope.** Worktree `/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130` (sparse checkout of `isogeny-labs/crypto`, HEAD `d4041a9b709`). Read: `research/closure_degree_predictor_20261018/` (REPORT, `predictor.py`, `compare.py`, `results.json`, `table.csv`), `research/dreg_sixth_guess_20261111/`, `research/dreg_closure_m4l6_20261018/`, `research/dreg_closure_m4_20261018/`, `research/notes/index-calculus/RESEARCH_DREG_MEASUREMENT.md` §Results 11–13, `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` §4–5, `research/next_leads_20261202/README.md`. The L05 report path named in the assignment (`docs/ic-thesaurus/leads/L05-fall-space-predictor/REPORT.md`) is **not present** in this worktree, in `/Volumes/SSD990-2/crypto`, or in any checkout on this host. All counts below are recomputed from committed JSONL with `jq`/`awk`; no Python, no new runs, no repository files modified. The T06 report labels its own numbers `[pcc:unverified]`; that label is retained here.

## 1. What is the exact T24 model?

### Takeaway

T24 is the **T06 §5 next-step proposal**, not a frozen formula. The only fully specified model in the records is T06's multigraded Hilbert-series rule, which is refuted (8/148 versus 124/148 for constant 4). §5 names the right object — the degree-3 fall space per multidegree block — and the right cost — `ℓ²n` per block — but leaves two bridges undefined: how a kernel vector of the degree-3 matrix becomes an ideal element, and how the fall dimension becomes a predicted degree. L05's recorded outcome is two frozen predictions, 30/148 and 58/148; its report and prediction file are not in this checkout, so those numbers cannot be attached to a formula here.

### Cited Findings

- T24 is registered as "fall-space closure-degree predictor (the T06 next step): degree-3 fall space per multidegree block, frozen before `compare.py`, on the same 148 draws plus the (4,6) draws" — [`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md:157`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md#L157).
- The lead note says the first action is "freeze the model and score it on the 148 recorded draws + (4,6)", cost "~1 day, no new runs", blocker "the model file exists only as a report section; data plumbing in Rust" — [`research/next_leads_20261202/README.md:18`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/next_leads_20261202/README.md#L18).
- The T06 model is the multigraded Hilbert series `c(t) = ∏_b(1+t_b)^{s_b} / ∏_j(1+t^{δ_j})`, alive set `A = {d : c(d')>0 ∀ d'≤d}`, covered set `U = ⋃_j(δ_j+N^g)`, and `D_multi = 1 + max{|d| : d∈A∩U}`, capped at 14 (reported as 15 = "at least 15") — [`REPORT.md:33-47`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L33-L47); implementation [`predictor.py:19-35`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/predictor.py#L19-L35) and [`predictor.py:105-129`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/predictor.py#L105-L129).
- Blocks are `[ℓ]*m + [n]*(m−2)`; for `m≥3` there are `m−2` trilinear links of top multidegree `e_a+e_b+e_c` (multiplicity `n`) and one bilinear closing link `e+e` (multiplicity `n`); for `m=2` one bilinear link — [`predictor.py:46-67`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/predictor.py#L46-L67); derivation [`REPORT.md:23-31`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L23-L31).
- T06's result: 8/148 multigraded (5.4%), 8/148 univariate semi-regular (same 8, all at `ℓ=7`), 124/148 constant 4 (83.8%); draw-level Spearman 0.369 (multi) and 0.376 (semi-regular); the `ℓ=7` rise is not reproduced as a step — [`REPORT.md:3-10`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L3-L10), [`REPORT.md:101-118`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L101-L118), and `results.json`.
- The §5 model says: "compute, over each multidegree block, the dimension of the degree-3 fall space (kernel of the cubic top forms against the pair-product strata) for a generic multilinear link at block sizes `(ell, ell, n)`, then predict the closure degree as the least `D` at which the fall-times-monomial products in the covered blocks span a constant row. That predicts a block-size threshold directly ... and needs a rank computation per block ... cost scales with `ℓ²n` per block" — [`REPORT.md:137-143`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L137-L143).
- The link polynomial is `S₃(x₁,x₂,x₃) = (x₁+x₂)²x₃² + x₁x₂x₃ + (x₁x₂)² + b` — [`src/cryptanalysis/koblitz_groebner.rs:739`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L739); the `n` Boolean coordinate equations are returned by `sym_semaev_s3` — [`src/cryptanalysis/koblitz_groebner.rs:748-757`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L748-L757); the chained layout is `build_decomposition_system` — [`src/cryptanalysis/koblitz_groebner.rs:1003-1061`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L1003-L1061).
- In the Boolean quotient the top form is the trilinear `x₁x₂x₃`; the pair-product part `(x₁+x₂)x₃ + x₁x₂` is the degree-2 stratum; T06 says the pair-product part produces the degree-3 falls that MutantXL multiplies up, while the graded count cannot see them — [`REPORT.md:127-132`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L127-L132).
- The closure's "constant row" is the unit row: the degree-`D` closure asks whether `1` lies in the smallest row space `W` of degree `≤D` containing the generators and closed under multiplication of degree-`<D` elements by variables — [`src/cryptanalysis/partial_enlargement.rs:5-15`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/partial_enlargement.rs#L5-L15); `refuted` is "1 entered the basis", `saturated` is "the queue emptied" — [`src/cryptanalysis/partial_enlargement.rs:102-110`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/partial_enlargement.rs#L102-L110).
- A degree fall is a combination of degree-`D` rows whose degree-`D` part cancels with a **nonzero** remainder, yielding a new ideal element of degree `≤D−1`; a pure syzygy has zero remainder — [`src/cryptanalysis/degree_reduction.rs:612-620`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/degree_reduction.rs#L612-L620). `extract_degree_falls` implements the degree-3 scan for a quadratic Boolean system — [`src/cryptanalysis/degree_reduction.rs:730-738`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/degree_reduction.rs#L730-L738).
- T06 §4 lists the five things the graded predictor cannot see: specialisation of the instance, the field equations, the trilinear term and lower strata, mutants, and the observation cut at 4 — [`REPORT.md:120-134`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L120-L134). This is the motivation for replacing the generator count by the fall space.
- The L05 outcome quoted in the assignment is 30/148 and 58/148 correct versus 124/148 for constant `D=4`, missing the `m=3, ℓ=7` rise. No file in this worktree contains the strings `30/148` or `58/148` (`rg` over the worktree returns no match), and no `docs/ic-thesaurus` path exists in `git ls-tree -r HEAD` or on disk.

### Inferences

- The unambiguous mathematical objects in §5 are: the block layout, the `S₃` top form, the three pair-product strata (`AB`, `AC`, `BC`), the degree-3 row matrix of `t_j` and `x·q_j`, and the per-multidegree rank deficit. Everything else in §5 is a direction, not a formula.
- A kernel vector of the degree-3 matrix does **not** automatically give a degree-≤3 ideal element. The rows `x·q_j` are only the degree-3 parts of `x·f_j`; the degree-4 parts `x·t_j` are not cancelled by a degree-3 kernel vector. The missing lift is therefore the central modelling choice, not an implementation detail.
- If T24 is a function of `(m,ℓ,n)` only — which "generic multilinear link at block sizes" implies — it is **cell-deterministic**. The 148 labels then cap any T24 score at 136/148 (see §4), and the trivial threshold rule already reaches 132/148.
- The two L05 numbers are consistent with two different frozen arms (for example, two lift conventions or two thresholds), but the records do not say which number belongs to which arm.

### Gaps

- **Exact L05 model and prediction file: not found.** The thesaurus workspace is not mounted anywhere readable on this host; the named path is absent; `rg "30/148|58/148"` over the worktree returns nothing; the research-kb lexical index returns no thesaurus record. The only record of the two numbers is the assignment/lead context. This is a hard blocker for reproducing L05. The only `L05/REPORT.md` found on disk is the unrelated prime-field SAT-policy lead at `/Volumes/SSD990-2/crypto-worktrees/ic-prime-eth-leads-20261031/research/ic_prime_eth_leads_20261031/leads/L05/REPORT.md`; it is not the fall-space predictor.
- §5 does not define: the generic coefficient distribution, the lift convention (which polynomial in the ideal a kernel vector represents), whether the "covered blocks" are T06's generator-covered `U` or the larger fall-covered set, whether the bilinear closing link contributes a degree-3 fall, whether predictions are per cell or per draw, and the degree cap.
- The thesaurus sections themselves (`engines-measurement.md` §B5, `binary-koblitz.md` §B6) are **not files in this sparse checkout**; their T24 content is represented here by the assessment row (`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md:157`) and the next-leads note (`research/next_leads_20261202/README.md:18`), both of which point at the same T06 §5 model.

## 2. The 148 recorded draws: paths, schema, labels

### Takeaway

The 148 are exactly 4 draws in each of 37 `(m,ℓ,n)` cells, scanned from 135 JSONL files in four studies and selected by excluding `fixed` records and satisfiable records. Labels are 124 at degree 4, 16 at degree 3, and 8 at `">4"` (degree 4 built, saturated, not refuted). The selection and label extraction are `compare.py:29-55`; the constant-4 baseline recomputes to **124/148** with `jq`/`awk`.

### Cited Findings

- The four studies are `dreg_closure_mutantxl_20261016`, `dreg_closure_scale_20261016`, `dreg_closure_driver_20261016`, `dreg_closure_specialise_20261017` — [`compare.py:17-18`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L17-L18).
- Selection: skip `r["fixed"]`; skip `committed_outcome.kind == "satisfiable"` or the presence of `solutions`; label = `closure_degree`; if null, label `">4"` only when the last scan entry has `degree >= 4`, `saturated`, and not `closure_refuted`; otherwise skip — [`compare.py:29-55`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L29-L55).
- The script asserts 148 draws, 37 cells, and `N == m·ℓ + (m−2)·n` for every cell — [`compare.py:106-116`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L106-L116).
- Recomputed per-study included counts: `mutantxl` 92 of 122 records (30 satisfiable excluded), `scale` 40 of 41 (1 satisfiable), `driver` 16 of 20 (4 satisfiable), `specialise` 0 of 32 (all 32 carry `fixed`) — `jq` filter above, run 2026-12-02.
- Recomputed label distribution: **124** at 4, **16** at 3, **8** at `">4"`; the 16 threes are all in `mutantxl`, the 8 `">4"` are in `scale` at `(3,7,19)` and `(3,7,21)`, and `driver` is 16/16 at 4.
- Per-cell shape: 25 cells are 4/4 at 4; 6 cells are 3/1 (one 3, three 4s); 1 cell `(3,2,12)` is 4/4 at 3; 3 cells are 2/2; 2 cells `(3,7,19)`, `(3,7,21)` are 4/4 at `">4"` — recomputed from the TSV.
- Schema of the 148 run records: keys `cell, closure_degree, committed_outcome, draw, ell, m, max_cols, measured_to, n, n_vars, scan, source, xl_degree`; 148 records have no `fixed` key; 32 specialised records add `fixed`; 35 satisfiable records carry `solutions` and `refuted_satisfiable` instead — `jq -r 'keys|join(",")'` union over the globs.
- A scan entry has `degree, xl_refuted, closure_refuted, saturated, xl_rank, closure_rank, columns, closure_products, closure_word_ops, secs` — example [`research/dreg_closure_mutantxl_20261016/runs/degree7_ell5-cell-10-5-7.u0.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_mutantxl_20261016/runs/degree7_ell5-cell-10-5-7.u0.jsonl).
- A rising draw is recorded as `closure_degree: null`, last scan `degree: 4`, `saturated: true`, `closure_refuted: false`, e.g. `(m,n,ℓ,draw) = (3,19,7,0)` with `closure_rank 94230` of `102091` columns — [`research/dreg_closure_scale_20261016/runs/`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_scale_20261016/runs).
- The T06 table's `N` column is `n_vars`, not the number of draws; the draw count is 4 per cell — [`REPORT.md:59-98`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L59-L98).
- The `specialise` study is in `STUDIES` but contributes zero; a scorer that assumes four contributing studies overcounts unless it applies the `fixed` filter — recomputed, see above.

### Inferences

- The 148 are a balanced 37×4 panel, not a sample. Every cell has the same weight, so a per-draw aggregate is also a per-cell aggregate weighted by 4.
- The 8 `">4"` labels are right-censored at 4, not exact degrees. A prediction of 5 and a prediction of 15 both count as hits, which is why T06's multigraded arm gets 8/148 despite predicting 15 in those cells.
- The run records do not carry `v_basis` or `x_r`; those live in the separate `draws/*.jsonl` files. A draw-specific model cannot be built from the 148 run records alone.

### Gaps

- No record maps the 148 run lines back to the original draw-generation files beyond the `source` string; the `source` string is relative for the `mutantxl` records (e.g. `research/dreg_degree7_ell5_20260930/runs/cell-10-5-7.u0.jsonl`) and `/home/user/crypto/...` for the `(4,13,6)` runs, and neither is resolvable in this checkout. This does not block scoring (the run record has `m,n,ell,draw`), but it blocks any re-derivation of the instance data.
- The exact `ml-cryptanalysis` PR #30 selection script (`csd/closure_rows.py`) is not in this worktree; `compare.py` is the local reimplementation and is the operative selection.

## 3. The `(4,6)` draws: location, schema, and what is actually scoreable

### Takeaway

There is no single `(4,6)` set. The recorded cells are `(m,n,ℓ) = (4,15,6)` (A1, N=54) with **2 unsatisfiable draws** (42, 214), both refuted at degree 4, plus 1 satisfiable control; `(4,13,6)` (N=50) with **4 unsatisfiable draws** censored at degree 3 (degree 4 not built); and `(4,16,6)` (A2, N=56) with **no draws**. The `n=10, N=44` cell named in T06 §5 has **no draws anywhere**. So `148 + (4,6)` is at most 150 exact draws, and the only rule-discriminating cell that §5 wanted was never run.

### Cited Findings

- A1 and A2 are `(m,n,ℓ) = (4,15,6)` at N=54 and `(4,16,6)` at N=56, both `m·ℓ=24`, degree built ≤4, projected 44 GB and 59 GB — [`PROTOCOL.md:36-39`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/PROTOCOL.md#L36-L39).
- A1 draw 42 and draw 214 are unsatisfiable, `closure_degree: 4`, degree-4 `closure_refuted: true`, `closure_rank: 1`; the control draw 0 is satisfiable, `solutions: 1226`, degree-4 `closure_refuted: false`, `closure_rank: 214391` of `342537` columns — [`runs/fresh-m4-15-6.d42.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/runs/fresh-m4-15-6.d42.jsonl), [`runs/fresh-m4-15-6.d214.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/runs/fresh-m4-15-6.d214.jsonl), [`runs/control-m4-15-6.d0.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/runs/control-m4-15-6.d0.jsonl).
- A1 result: "every unsatisfiable draw refutes at the built degree and the control does not", so `m·ℓ ≥ 21` is refuted as the explanation and `ℓ = 7` survives; read on 2 unsatisfiable draws, not the 4 the protocol asked for — [`RESULTS.md:9-27`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/RESULTS.md#L9-L27).
- A2, B1, B2, C2 were not run; A2 was deferred by §8/§10 — [`RESULTS.md:28-30`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/RESULTS.md#L28-L30), [`PROTOCOL.md:163-179`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/PROTOCOL.md#L163-L179).
- The `(4,13,6)` runs are `m=4,n=13,ell=6`, draws 258, 352, 362, 440, `closure_degree: null`, `measured_to: 3`, degree-3 `saturated: true`, `closure_refuted: false`; the draw log records 441 draws, 437 satisfiable, 4 unsatisfiable "≥4" — [`runs/m4-13-6.d258.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4_20261018/runs/m4-13-6.d258.jsonl), [`draws/m4-13-6.log`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4_20261018/draws/m4-13-6.log).
- The `(4,13,6)` degree-4 matrix has 251,176 columns, above the 200,000-column cap; the runs are recorded as not measured at degree 4 — [`research/dreg_closure_m4_20261018/RESULTS.md:31-41`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4_20261018/RESULTS.md#L31-L41).
- T06 §5 names "the cell `m = 4, ell = 6` (n = 10, N = 44), the only observed-design-gap cell that separates `ell >= 7` from `m*ell >= 21`" — [`REPORT.md:142-143`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L142-L143). No file with `m=4,n=10,ell=6` exists in the worktree (`rg` over `research/` returns no match), and no draw-generation file for it is committed.
- The A1 draw-generation file schema is `cell,d_max,draw,ell,ffd,m,n,n_eqs,n_vars,outcome,secs,solutions,surplus,v_basis,x_r`; 251 lines, 2 `at_least` and 249 `satisfiable` — [`draws/m4-15-6.jsonl`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/draws/m4-15-6.jsonl).
- The `(4,6)` reading is explicit: "`m·ℓ ≥ 21` is refuted as the explanation of the degree-5 step; `ℓ = 7` survives" — [`RESULTS.md:17-20`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_closure_m4l6_20261018/RESULTS.md#L17-L20).

### Inferences

- The `148 + (4,6)` scoring set is **150 exact draws** if only A1's two unsatisfiable draws are added. The 4 `(4,13,6)` draws are right-censored at `≥4` and cannot distinguish a prediction of 4 from a prediction of 5; including them with a `pred >= 4` rule adds 4 hits to both a 4-predicting and a 5-predicting model and therefore has no discriminating power.
- The two A1 draws **do** discriminate the two surviving rules: `ℓ ≥ 7` predicts 4 (2/2 hits), `m·ℓ ≥ 21` predicts 5 (0/2 hits), and the observed 4 refutes `m·ℓ ≥ 21`. This is the rule separation T06 described, but at `n=15`, not at the `n=10, N=44` cell T06 named.
- A T24 model that predicts 5 at `(4,6)` is refuted by the only two exact out-of-sample draws; a model that predicts 4 is consistent with them but gains only 2 draws over the 148 baseline.
- The satisfiable control at `(4,15,6)` is not a degree-4 refutation and is not a label: it is a soundness control, not a 151st draw.

### What `dreg_sixth_guess_20261111` is not

- It is not a `(4,6)` record and not a fall-space predictor. It is the follow-up to `dreg_guess_scaling_20261106`, on the four saturated `S5` branches of the `m=3, ℓ=9` cell `(3,25,9)` draw 1 of `research/dreg_guess_scaling_20261106/draws/m3-25-9.jsonl`; 17 runs on one RunPod pod, about $2.30 — [`README.md:1-24`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_sixth_guess_20261111/README.md#L1-L24), [`PREREGISTRATION.md:1-25`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_sixth_guess_20261111/PREREGISTRATION.md#L1-L25).
- Its verdict is "k* ≤ 6 at ℓ = 9 on 4 of 4 draws" with either a sixth invariant guess (`--sum 15=6+f`) or a sixth `e₁` coordinate (`--fix 29=g`); both arms suffice, 8/8 refutations at degree 4 — [`README.md:14-31`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/dreg_sixth_guess_20261111/README.md#L14-L31). It is about how many guesses hold degree 4 at `m=3, ℓ=9`, not about which cell needs a bigger memory budget.
- Its relevance to T24 is only negative: it reinforces that the `m=3` closure stays at 4 by a guess mechanism, so a fall-space predictor that predicts 5 at `m=3, ℓ=9` would contradict a measured record; it supplies no draw at `(4,6)`.

### Gaps

- A2 `(4,16,6)` has no draws; the `n=10, N=44` design-gap cell has no draws; the only `(4,6)` cell that separates the rules at the intended `N=44` was never run. No new runs are allowed in this task.
- The `(4,13,6)` draw-generation file is not committed (only the `.log` and the four run records); the four run records are enough for a censored check but not for a full instance replay.

## 4. What must a native Rust scorer read, compute and emit; and is the set scoreable today?

### Takeaway

**The 148 set is scoreable today.** The labels are exact for 140 draws and right-censored at 4 for 8; the constant-4 baseline recomputes to 124/148, the 37-cell/4-draw structure recomputes exactly, and the cell-constant ceiling is 136/148. **The `148 + (4,6)` set is only partially scoreable:** 150 exact draws with A1, not 154, and the `n=10` discriminating cell is absent. **The L05 numbers 30/148 and 58/148 are not reproducible here:** the report, the frozen predictions and any `30/148`/`58/148` string are absent from every checkout on this host. A native scorer can be written, but it must freeze the §5 lift/threshold choices first; without that, there is no single T24 model to score.

### Cited Findings

- The freeze pattern already exists in T06: `compare.py` hashes `predictor.py` against `FROZEN.sha256` and exits if it changed — [`compare.py:21-26`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L21-L26); [`FROZEN.sha256`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/FROZEN.sha256).
- The hit rule is `pred >= 5` for `">4"`, exact equality otherwise — [`compare.py:99-100`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L99-L100).
- The aggregation arms are `multi`, `semireg`, `const4`; hits are summed per cell; Spearman uses `">4" -> 5`; modal-cell matches are reported — [`compare.py:111-141`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/compare.py#L111-L141).
- Recorded T06 aggregates: 8/148, 8/148, 124/148; modal cells 2/37, 2/37, 31/37; predicted ranges 5–15, 5–11, 4–4 — [`results.json`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/results.json).
- Recomputed constant-4 baseline: **124/148** = 0.8378; 148 rows, 37 cells, 124 fours, 16 threes, 8 `">4"` — command below.
- Recomputed **cell-constant ceiling: 136/148**. Any predictor that assigns one prediction per `(m,ℓ,n)` cell cannot exceed the sum over cells of the modal label count: 25·4 + 6·3 + 1·4 + 3·2 + 2·4 = 136.
- Recomputed **trivial threshold reference: 132/148** for `ℓ ≥ 7 -> 5, else 4`, and also 132/148 for `m·ℓ ≥ 21 -> 5, else 4`; the two rules agree on all 148 because the only `m·ℓ ≥ 21` cells are the two `(3,7,·)` cells.
- Recomputed **150-draw values with A1**: constant 4 = 126/150; `ℓ ≥ 7` = 134/150; `m·ℓ ≥ 21` = 132/150.
- L05's 30/148 and 58/148 are stated in the assignment/lead context; no record in the worktree contains either string (`rg "30/148|58/148"` returns no match), and the named `docs/ic-thesaurus/leads/L05-fall-space-predictor/REPORT.md` is absent.
- T06 discloses that it was **not blind**: "the labels (which cells rise) were read from the committed studies and from PR #30's inventory before the rule was written" — [`REPORT.md:150`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L150); "Not done: no new draws; independent replay not run" — [`REPORT.md:151`](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/closure_degree_predictor_20261018/REPORT.md#L151).

### Inferences

- **The bar is 132/148, not 124/148.** Constant 4 is the null, but the trivial `ℓ ≥ 7` rule already gets 132/148 by predicting the 8 rising draws correctly; any T24 claim that only wins against 124 is not a gain over the known mechanism. The absolute ceiling for a cell-deterministic model is 136/148, so the entire headroom above 132 is **4 draws**; that ceiling is attained only by a cell-constant predictor that knows the modal label in every one of the 37 cells, which is not a legitimate frozen model.
- **The `(4,6)` test is a rule test, not a strength test.** A1's two draws are both 4; the `ℓ ≥ 7` rule gets 2/2, the `m·ℓ ≥ 21` rule gets 0/2. A model that predicts 4 at `(4,6)` is consistent with the data but has not been tested on the `n=10, N=44` cell where T06 expected the separation.
- **T06's 8/148 is not a fall-space result.** It matches the semi-regular control's 8 exactly and hits only the 8 `">4"` draws by predicting ≥15; it has no resolution among the 3/4 cells. A fall-space model that also predicts 4 or 5 must be compared on the 3/4 cells, not on the 8 rising draws alone.
- **The 148 are not out-of-sample for T24.** T06 read the same labels before writing its rule and discloses that it was not blind; any T24 threshold or lift chosen by looking at the 148 is a regression fit, not a prediction. The only clean out-of-sample evidence is A1's 2 draws, and the `n=10, N=44` cell that could have separated the rules is absent. The correct claim is therefore "the 148 can falsify a frozen T24 arm", not "the 148 can validate one".

### Native scorer specification (implementation-ready)

The scorer should be a three-phase Rust binary; the phases are separate so that the prediction cannot see labels.

**Phase 0 — extract cells (labels sealed).**

- Input globs:
  - `research/dreg_closure_mutantxl_20261016/runs/*.jsonl`
  - `research/dreg_closure_scale_20261016/runs/*.jsonl`
  - `research/dreg_closure_driver_20261016/runs/*.jsonl`
  - `research/dreg_closure_specialise_20261017/runs/*.jsonl`
  - optional `(4,6)`: `research/dreg_closure_m4l6_20261018/runs/fresh-m4-15-6.d*.jsonl` (exclude `control-*`)
- Apply the `compare.py:29-55` filter exactly: skip `fixed`; skip `committed_outcome.kind == "satisfiable"` and any record with `solutions`; label `closure_degree`; else `">4"` only if the last scan is degree ≥4, saturated, not refuted; else skip.
- Emit `cells.jsonl` with only `{study, file, line, m, ell, n, N, draw}`; write the labels to a separate `labels.jsonl` and hash it. Assert 148/37 for the T06 set; assert 2 for A1; optionally emit the 4 `(4,13,6)` draws into a separate `censored.jsonl` with label `"≥4"`.
- The predict phase reads `cells.jsonl` only; it must not open `labels.jsonl`.

**Phase 1 — freeze the model.**

Write `model.json` before any label file is opened, with at least these fields:

```json
{
  "version": "t24-f1",
  "fall_degree": 3,
  "blocks": "[ell]*m + [n]*(m-2)",
  "links": ["tri(0,1,m)", "tri(m+i,i+2,m+i+1) for i in 0..m-4", "bil(2m-3,m-1)"],
  "coefficients": {"kind": "generic", "field": "F2", "seed": 20261202},
  "rank": {"field": "F2", "algorithm": "gaussian"},
  "lift": {"kind": "full-equation", "include_x_t": true},
  "covered_set": {"kind": "generator_U"},
  "threshold": {"kind": "fall_dim_gt", "value": 0},
  "cap": 14,
  "predict": "least D in 3..=14 whose closure contains the unit row, else 15"
}
```

`threshold` and `predict` are alternatives: `T24-F1a` uses `threshold` and sets `predict` to null; `T24-F1b` uses `predict` and sets `threshold` to null. A frozen arm must have exactly one active rule. Hash `model.json` plus the scorer source into `FROZEN.sha256`; the score phase must verify it and refuse on mismatch. Any design iteration before the freeze must be disclosed in the report; no threshold or lift change after the label file is opened.

**Phase 2 — predict.**

For each cell `(m,ℓ,n)`:

1. Build `g = 2m−2` blocks: `m` summand blocks of size `ℓ`, then `m−2` intermediate blocks of size `n` (for `m=2`, two blocks of size `ℓ` and no intermediates).
2. Build the link list: `m=2` one bilinear link `(0,1)`; `m≥3` the trilinear links `(0,1,m)`, `(m+i, i+2, m+i+1)` for `i=0..m−4`, and the bilinear closing link `(2m−3, m−1)`.
3. For each trilinear link at block sizes `(a,b,c)`, build the degree-3 matrix over the Boolean quotient:
   - Columns: squarefree monomials of total degree 3, grouped by multidegree `δ` with `|δ|=3`.
   - Top-form rows: `n` rows `t_j` on `δ=(1,1,1)`, where `t_j = L_j(A)L_j(B)L_j(C)` is the generic rank-1 trilinear form of the link.
   - Pair-product rows: for each equation `j` and each variable `x` in the three blocks, the product `x·q_j`, where `q_j = Q^{AB}_j + Q^{AC}_j + Q^{BC}_j` is the generic bilinear pair-product stratum; the component in multidegree `δ` is the part of `q_j` with multidegree `δ−e_x`.
   - Compute `r_δ = rank(M_δ)` over the frozen field and `f_δ = rows_δ − r_δ`. Sum only over `δ ∈ U` if `covered_set = generator_U`; sum over all `δ` if `covered_set = fall_U`. Record `f_δ` per multidegree in the prediction file.
4. Apply the frozen rule. The minimal rank-threshold rule is `D = 4 if Σ f_δ > 0 else 5`. The literal §5 saturation rule is: lift each kernel vector to the full equation (`g = Σ λ_j f_j + Σ μ_{j,x} x f_j`, including the `x·t_j` degree-4 parts), multiply by monomials to degree `D`, run Gaussian elimination over F2 on the cell's chained system, and predict the least `D` in `3..=14` whose row space contains `1`; else 15.
5. Cap at 14 (`15` means "at least 15") exactly as T06 does.

Emit `predictions.jsonl` with `{m, ell, n, pred, fall_dim_by_multidegree, model_sha256}`. The prediction is cell-deterministic: all draws in a cell receive the same `pred`.

**Phase 3 — score.**

Join on `(m,ell,n,draw)` or `(study,file,line,draw)`. Emit:

- `per_draw.jsonl`: `{study, file, line, m, ell, n, N, draw, obs, pred, hit}`.
- `per_cell.json`: `{m, ell, n, N, draws, obs_counts, pred, hits}`.
- `results.json`: `{model_sha256, predictions_sha256, draws, cells, hits, rate, const4_hits, const4_rate, cell_constant_ceiling, rule_ell7_hits, rising_recall, three_recall, censored_hits, by_cell}`.

Hit rule: `pred == obs` for 3/4; `pred >= 5` for `">4"`. For a censored `"≥4"` record, `pred >= 4` is consistent but must be reported separately and never pooled with the exact 148. The satisfiable A1 control is excluded from the hit rate and reported only as a soundness check (the closure did not refute at 4).

**Reproducibility commands (run here, 2026-12-02).**

```sh
jq -r 'select((.fixed|not) and ((.committed_outcome.kind // "") != "satisfiable") and (has("solutions")|not))
  | [.m,.ell,.n,.n_vars,(.closure_degree // (if (((.scan|last).degree)>=4
      and ((.scan|last).saturated) and (((.scan|last).closure_refuted)|not)) then ">4" else "SKIP" end))]
  | @tsv' \
  research/dreg_closure_mutantxl_20261016/runs/*.jsonl \
  research/dreg_closure_scale_20261016/runs/*.jsonl \
  research/dreg_closure_driver_20261016/runs/*.jsonl \
  research/dreg_closure_specialise_20261017/runs/*.jsonl > /Volumes/SSD990/llm/tmp/opencode/t24_rows.tsv
wc -l /Volumes/SSD990/llm/tmp/opencode/t24_rows.tsv                 # 148
cut -f1-3 /Volumes/SSD990/llm/tmp/opencode/t24_rows.tsv | sort -u | wc -l   # 37
awk -F'\t' '$5=="4"{h++} END{print h}' /Volumes/SSD990/llm/tmp/opencode/t24_rows.tsv   # 124
awk -F'\t' '{pred=($2>=7?5:4); ok=($5==">4"?(pred>=5):(pred==$5+0)); h+=ok} END{print h}' /Volumes/SSD990/llm/tmp/opencode/t24_rows.tsv  # 132
```

The cell-constant ceiling uses the same TSV: for each `(m,ell,n)` cell take the largest count among labels 3/4/`">4"`, sum over the 37 cells. Recomputed value: **136/148**.

### Verdict

- **148 draws: scoreable today, completely.** 37 cells × 4 draws; 140 exact labels (3/4), 8 right-censored `">4"`; constant 4 = 124/148 reproduced; the cell-constant ceiling = 136/148; the trivial `ℓ≥7`/`m·ℓ≥21` reference = 132/148. The data plumbing is done; no new runs are needed.
- **148 + `(4,6)`: partially scoreable.** 150 exact draws with A1's two unsatisfiable draws (both 4). The 4 `(4,13,6)` draws are censored at `≥4` and do not discriminate 4 from 5. A2 `(4,16,6)` and the `n=10, N=44` cell have no draws. The out-of-sample claim is therefore 2 draws in one cell, not a second panel.
- **T24 model: not exact as written.** §5 gives the object and the cost, not the lift or the threshold. A native scorer must freeze those choices; the freeze is the model. Without it, there is no single formula to implement.
- **L05: not reproducible here.** The report path is absent, no prediction file exists, and no `30/148`/`58/148` string is in the worktree. The two numbers are usable only as an external assertion; they cannot be independently checked, nor can their arms be identified.
- **Recommendation.** Freeze two explicitly named arms, `T24-F1a` (rank-threshold, `Σf_δ>0 -> 4 else 5`, generator `U`) and `T24-F1b` (literal saturation with the full-equation lift), score both on 148 and on 150 with A1, and publish `predictions.jsonl` + `model.json` + both hashes. A result is interesting only if it wins against **132/148** and gets **2/2** at A1; a result at 124–131 is below the trivial mechanism and should close T24 rather than be reported as a predictor.
