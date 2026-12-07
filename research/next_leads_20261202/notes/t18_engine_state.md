# T18 rank-indexed `f4_gf2` engine and the ≥24-variable switch: exact state and wiring plan

Worktree examined: `/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130`
(branch `research/phi-counts-20261202`, HEAD `ed03b52fed6`, 2026-12-02). All paths below are
relative to that worktree unless shown absolute. No repository file was modified.

## Q1. Does `f4_gf2` exist here, and is it referenced from `mod.rs` / `koblitz_groebner.rs`?

### Takeaway
The module exists, is compiled (`pub mod f4_gf2;` at `src/cryptanalysis/mod.rs:191`), and is
referenced from exactly one binary crate. It is **not** referenced anywhere in
`src/cryptanalysis/koblitz_groebner.rs`. The blocker recorded in the lead note ("`f4_gf2` is not
referenced from `mod.rs` in this checkout") is **out of date**: what is missing is the engine
arm, not the module or its export.

### Cited Findings
- `src/cryptanalysis/f4_gf2.rs` is present, 1,7xx lines, and is the ported sibling-suite
  rank-indexed kernel: "This file is the sibling suite's `f4_gf2` ported to this crate's
  `F2BoolPoly`/`F2BoolMono`" — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L69).
- It is exported: `pub mod f4_gf2;` — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/mod.rs#L191).
- `grep -rn 'f4_gf2' src` returns only `src/cryptanalysis/mod.rs:191`, the module's own internal
  doc/test names, and `src/bin/g33_char2_f4_root_adapter.rs:3`
  (`use crypto_lib::cryptanalysis::f4_gf2::{decide_with, KernelOptions, MacaulayCaps};`) —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/bin/g33_char2_f4_root_adapter.rs#L3).
  That binary is the module's only non-test consumer.
- `grep -n 'matrix_f4_f2_solver_consequences\|f4_gf2' src/cryptanalysis/koblitz_groebner.rs`
  finds no `f4_gf2` hit; the solver still calls its own kernel at
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7672).
- The port's only edit outside the module was widening one function:
  "The only edit outside this file is `pub(crate)` on
  `koblitz_groebner::matrix_f4_f2_solver_consequences`" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L88).
- The module is not stale: last commit touching it is `101814cde9a` (2026-11-27, "Fix CI:
  coset constant typo, rustfmt, duplicate_mod allows"); `koblitz_groebner.rs` was last touched
  `eb50624d00e` (2026-12-01, "F4 root-only branching (ShrinkRoot) measured"). Both are ancestors
  of HEAD `ed03b52fed6`.
- Public API the wiring needs: `decide`/`decide_with(polys, n_vars, degree, caps, opts) ->
  (Option<Decision>, KernelCounters)` — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L1199);
  `default_caps()` — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L1179);
  `default_options()` (`F4_F2_F5` gate) —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L163).
- The sibling repository was therefore not needed for the port question. Its location is still
  recorded: the suite develops on `claude/cryptanalysis-repo-setup-p59kek`, not `main` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md#L146) (T13 row).
- Task state in the repo's own tracker: T14 "port … landed (`5a0db28a4`, engineering, kernel
  level)"; T18 "wire `f4_gf2` as `SolverEngine::RankIndexed` and A/B it on the relation search;
  controlled A/B of the default engine's 24-variable build switch … **pending**" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md#L147) and
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md#L151).

### Inferences
- Wiring is a self-contained change in `koblitz_groebner.rs`; `f4_gf2.rs` needs no edit, since it
  is already `pub`, already exported, and already agrees with `matrix_f4_f2` on the reference
  rows.
- `RankIndexed` appears nowhere in the tree except the lead note itself
  (`research/next_leads_20261202/README.md:16`): there is no half-finished variant to finish.

### Gaps
- The "9-var switch" whose lead text says "`f4_gf2` is not referenced from `mod.rs`" was written
  against a different checkout state; the note should be corrected rather than trusted
  (`research/next_leads_20261202/README.md:16`, blocker column).

## Q2. What are the `SolverEngine` variants, and where exactly is the ≥24-variable switch?

### Takeaway
Five variants exist — `MatrixF4`, `MatrixF5`, `InheritedF4` (the default, degree 3), `Closure`,
`Buchberger` — and there is no sixth. The ≥24-variable policy is **two separate mechanisms**:
a degree-ladder switch in `SolverEngine::degree_ladder` and three build-mode defaults inside the
`matrix_f4_f2` kernel. Only the second group is MatrixF4-specific; the ladder clause is written
outside the engine match and therefore also applies to `InheritedF4`.

### Cited Findings
- Enum definition and doc comments: `MatrixF4 { max_degree }` at line 7010, `MatrixF5` at 7020,
  `InheritedF4` at 7038, `Closure` at 7067, `Buchberger` at 7076 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7005).
- Default is `InheritedF4 { max_degree: 3 }` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7097).
- The `KIC_F4_INHERIT=1|0` override maps only `MatrixF4<->InheritedF4` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7115).
- **Ladder switch.** `degree_ladder` computes
  `highest_only = (matches!(self, MatrixF4|MatrixF5) && prepared_matrix_runtime() && (n_vars >= 16 || …)) || forced.unwrap_or(n_vars >= 24)`,
  then `first = if highest_only { top } else { base }` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7160).
  `forced` is `KIC_F4_MAX_DEGREE_ONLY=1|0|unset` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7152).
  Rust precedence (`&&` before `||`) makes the `n_vars >= 24` default a **global** clause: every
  engine that reaches this point gets `highest_only = true` at ≥24 variables. `Closure` returns
  earlier with an always-ascending ladder (7145-7149) and `Buchberger` returns `None` (7141), so
  the engines actually affected are `MatrixF4`, `MatrixF5` and `InheritedF4`.
- **Why that is inert for the measured InheritedF4 cells.** `base = system_degree.max(2)`,
  `top = max_degree.max(base)` (7143-7144); at the default `max_degree = 3` and Semaev systems of
  degree 3, `base == top == 3`, so `first = top` changes nothing. It only bites on degree-2
  systems at ≥24 variables, where it skips the degree-2 rung. This is consistent with the L11
  summary ("does nothing to InheritedF4") but the code does not enforce that; it is an accident
  of the default degree.
- **Kernel build switches.** Inside `matrix_f4_f2_counted_impl`, three defaults flip at
  `n_vars >= 24`: `KIC_F4_ACTIVE_MULTIPLIERS` (2713-2719), `KIC_F4_SOLVER_LINEAR_TAIL`
  (2731-2737), `KIC_F4_FLAT_MATRIX` (2738-2744) —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L2713).
  `prepared_matrix_runtime()` (2659-2671) short-circuits all three when the runtime policy is
  `Prepared`/`QuadraticTail`/`Adaptive*` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L2659).
- Dispatch site for reduction: `reduce_system_uncached` matches on the engine at 7610-7614,
  `InheritedF4` is remapped to `MatrixF4` for callers that bypass basis state (7605-7608), and
  the matrix arm calls `matrix_f4_f2_solver_consequences` (or the full-readback control under
  `KIC_F4_SOLVER_FULL_READBACK=1`) at 7667-7672 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7597).
  The splitter consumes only a contradiction or a forced variable, never nonlinear rows
  (comment at 7686-7688), which is what makes a decision-only kernel substitutable.
- A second `matches!(MatrixF4|MatrixF5)` guard gates the quadratic-tail shortcut at 9238 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L9238).
- `SplitRule::Auto` resolves to `HighestFree` only for `InheritedF4`, else `LowestFree` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7414).

### Inferences
- The "possible 2× regression" is attributable to the **kernel build switches**, not to the ladder:
  at 30 variables the solver path is ~2× slower than the crate's own full-readback path, and the
  port's header names the cause explicitly ("30 variables is above its 24-variable switch to the
  active-multiplier linear-tail build") —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L104).
- A controlled A/B of "the switch" must therefore toggle four variables independently
  (`KIC_F4_ACTIVE_MULTIPLIERS`, `KIC_F4_SOLVER_LINEAR_TAIL`, `KIC_F4_FLAT_MATRIX`,
  `KIC_F4_MAX_DEGREE_ONLY`) and report them separately; toggling only the last one would test the
  inert clause.

### Gaps
- No committed record of the 2026-11-18 "L11" verdict exists in this checkout. I searched
  `research/`, `docs/ic/` and `backlog/` for "18–42", "hurts MatrixF4" and "L11" and found no
  matching text; the nearest in-repo numbers are the T14 table (5.6–6.0× / 10.4–11.2×) and
  `research/notes/ecc2k130/RESEARCH_INHERITED_F4.md` §3.5 (20.95× ladder total for
  `InheritedF4, highest` vs `MatrixF4, lowest`). The 18–42× claim is therefore **unverified
  here**; it belongs to the out-of-checkout "workspace IC thesaurus (2026-11-18)" cited at
  `research/next_leads_20261202/README.md:3`.

## Q3. What does the `f4_gf2` A/B actually establish, and what is `f4_ab_confirm`'s contract?

### Takeaway
The kernel result is solid and same-binary: 5.6–6.0× over the crate's full-readback path and
10.4–11.2× over the call `SolverEngine::MatrixF4` makes, with bit-identical rows and equal
decisions. The "2× regression" is a **3-draw probe**, explicitly flagged as not a frozen
protocol. `f4_ab_confirm` is the right harness shape but the wrong cells for T18: its two child
binaries are kernel microbenchmarks that never enter `SolverEngine`, so `KIC_F4_INHERIT` or a new
`RankIndexed` variant would be invisible to it.

### Cited Findings
- Report: `docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md`, task T14, "the sibling suite's
  rank-indexed `f4_gf2` kernel is ported as `src/cryptanalysis/f4_gf2.rs`" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L1).
- Cell and arms: Koblitz `m = 3`, `n = 15`, `ell = 5` (30 Boolean variables, 30 equations),
  degree 4, 20 draws of `ladder_sample` (seed `0xC04A5E`); arms are crate full readback, crate
  solver path, port F5 on, port F5 off —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L42).
- Result medians (ms/draw): crate full 199.5, crate solver 396.7, port F5 on 35.6, port F5 off
  40.1; "Port F5 on against the crate solver path: 10.4-11.2x … against the full-readback path:
  5.6-6.0x" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L86).
- Word XORs (median): 155.0 M / 64.3 M / 57.5 M / 68.7 M, so "the gain comes from the
  rank-indexed build … and the absent polynomial readback, not from a cheaper elimination" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L105).
- The 2× statement, verbatim: "The crate solver path is 2x slower than its full path at 30
  variables. It switches to active-multiplier, linear-tail and flat-matrix builds at 24 or more
  variables (`KIC_F4_*` overrides). **Probes of 3 draws at degree 4**: 22-23 variables equal
  within noise (0.86x, 1.16x), 27 and 28 variables 1.32x and 1.05x faster than full, 30 variables
  0.50x. Whether that switch is a regression … is a separate finding worth a controlled A/B …
  (3 draws per probe cell here, **not a frozen protocol**)" —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L118).
- Agreement: 160 Koblitz comparisons (37 refuted, 73 forced, 50 undecided) plus random dense
  systems, with reduced rows bit-identical to `matrix_f4_f2` and equal oversize behaviour —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L82) and
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L132).
- `f4_ab_confirm` usage: `cargo run --release --example f4_ab_confirm -- OUT_DIR BLOCKS
  F4_FP_BENCH KOBLITZ_F4_KERNEL_BENCH` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/f4_ab_confirm.rs#L1).
- Its cells are fixed in `main`: `f4_fp_bench 3 large` (pairs DEFAULT, AA) and
  `koblitz_f4_kernel_bench 5 x` (pairs M4RI, AA), each at threads 1 and 4; 4 child runs per cell
  per block in ABBA/BAAB order — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/f4_ab_confirm.rs#L181).
  With `BLOCKS=2` that is 8 cells × 4 runs × 2 blocks = 64 child runs.
- Arms: new = all F4 toggles unset; old = `F4_FP_PAR_OLD=1 F4_FP_MEM_OLD=1 KIC_M4RI_OLD=1`;
  overridable with `F4_AB_NEW` / `F4_AB_OLD` as `K=V,K=V`; every inherited `F4_FP_*`, `KIC_*`,
  `RAYON_NUM_THREADS` is removed from each child —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/f4_ab_confirm.rs#L28).
- Fingerprints: every output fingerprint must be identical across all runs of a case, else exit 1
  (`basis_fp/solve_fp/field_ops/...` for `f4_fp_bench`, `rows/cols/rank/word_ops` for
  `koblitz_f4_kernel_bench`) —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/f4_ab_confirm.rs#L124).
- Why the cells cannot test T18: `examples/koblitz_f4_kernel_bench.rs` is a direct
  "uncached degree-3 Macaulay/RREF microbenchmark" that builds the system itself and never calls
  the splitter — [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/koblitz_f4_kernel_bench.rs#L1);
  `examples/f4_fp_bench.rs` is the prime-field F4 bench. Neither reads a `SolverEngine`.
- The relation-search entry point does take an engine explicitly:
  `groebner_decompose(kc, fb, index_of, st, target, m, engine, node_budget)` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_index_calculus.rs#L9455).
  `examples/koblitz_decompose_bench.rs` calls it with `SolverEngine::default()` hardcoded
  (lines 48-55), so it is the natural carrier for the engine A/B but needs one more argument.

### Inferences
- The bit-identical claim is strong enough to justify wiring: the solver consumes exactly
  `refuted` and `forced`, which `f4_gf2::decide` reproduces exactly, and the comparison already
  asserted that on 160 systems.
- The measured 10.4–11.2× is a **kernel-arm** comparison at one 30-variable cell; it is not yet
  evidence of an end-to-end relation-search gain, because the splitter's node count and the
  inherited engine's specialisation advantage both sit outside the kernel.

### Gaps
- No frozen A/B of the 24-variable switch exists; the only numbers are the three-draw probes in
  the T14 report, so the 2× regression remains a hypothesis, not a result.
- `f4_ab_confirm` has never been run against a solver-engine cell, so its bootstrap/A-A machinery
  has no coverage of `SolveStats`-level outputs.

## Q4. Wiring plan: variant, dispatch, toggle, minimal patch shape

### Takeaway
The patch is small and local: one enum variant, one `degree_ladder` arm, one
`reduce_system_uncached` arm, one row-conversion helper, and one narrow env mapping around
`effective()`. `f4_gf2.rs` is untouched. Budget ~60-90 lines plus one agreement test.

### Cited Findings
- Insert the variant next to the other matrix engines, after `InheritedF4` and before `Closure`
  (the enum is `Serialize, Deserialize`, so the change is a serialization-schema change) —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7004).
- `degree_ladder`'s `max_degree` lift is a single `match` over four variants and must learn the
  new one; `Buchberger` returns `None` —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7136).
- The matrix arm's shape to copy is `SolverEngine::MatrixF4 | MatrixF5` at 7654-7679, including
  `stats.max_degree_built`, the `decisive` test and the `None => stats.oversize += 1` branch —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7654).
- The counter-charging shape to copy is the `Closure` arm's `f4_profile_add` block at 7639-7646 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L7639).
- The row shapes the rest of the solver recognises: `is_constant_one` (single term, mask 0) at
  7694-7696 and `forced_assignment` (single one-bit term, optional constant) at 6988-7001 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/koblitz_groebner.rs#L6988).

### Patch sketch (not applied)
```rust
// 1. enum (after InheritedF4, ~line 7041)
    /// Rank-indexed Boolean Macaulay kernel ([`crate::cryptanalysis::f4_gf2`]):
    /// the same Macaulay matrices and the same decisions as `MatrixF4`, built by
    /// column rank instead of a hash map and read without a polynomial readback.
    /// From-scratch at every node (no inherited basis); `SplitRule::Auto` therefore
    /// resolves to `LowestFree`. `KIC_F4_RANK_INDEXED=1|0` forces it on/off.
    RankIndexed { max_degree: u32 },

// 2. degree_ladder max_degree lift (line 7136-7142)
            | SolverEngine::RankIndexed { max_degree } => max_degree,
    // For the first A/B keep `highest_only` exactly as MatrixF4 computes it, so the
    // only difference between the arms is the kernel, not the rung schedule.

// 3. effective(): narrow toggle, leave KIC_F4_INHERIT semantics untouched (line 7115)
    pub fn effective(self) -> Self {
        let e = match (self, std::env::var("KIC_F4_INHERIT").as_deref()) { /* unchanged */ };
        match (e, std::env::var("KIC_F4_RANK_INDEXED").as_deref()) {
            (SolverEngine::InheritedF4 { max_degree }, Ok("1")) => SolverEngine::RankIndexed { max_degree },
            (SolverEngine::RankIndexed { max_degree }, Ok("0")) => SolverEngine::InheritedF4 { max_degree },
            (e, _) => e,
        }
    }

// 4. reduce_system_uncached: new arm beside MatrixF4/MatrixF5 (line ~7650)
        SolverEngine::RankIndexed { .. } => {
            let ladder = engine.degree_ladder(system_degree(system), n_vars)
                .expect("rank-indexed engine has a ladder");
            let caps = f4_gf2::default_caps();
            let opts = f4_gf2::default_options();
            let mut best: Option<Vec<F2BoolPoly>> = None;
            for d in ladder {
                let started = std::time::Instant::now();
                let (decision, counters) = f4_gf2::decide_with(system, n_vars, d, caps, opts);
                charge_word_ops(counters.word_ops);
                f4_profile_add(|p| {
                    p.calls += 1;
                    p.build_ns += started.elapsed().as_nanos();
                    p.rows += counters.rows;
                    p.cols += counters.cols;
                    p.word_ops += counters.word_ops;
                });
                let Some(decision) = decision else {
                    stats.oversize += 1;
                    break;
                };
                stats.max_degree_built = stats.max_degree_built.max(d);
                let rows = decision_rows(&decision, n_vars);
                let decisive = rows.iter().any(is_constant_one)
                    || rows.iter().any(|p| forced_assignment(p).is_some());
                best = Some(rows);
                if decisive { break; }
            }
            best
        }

// 5. helper (near forced_assignment, line 7001)
fn decision_rows(d: &f4_gf2::Decision, n_vars: usize) -> Vec<F2BoolPoly> {
    if d.refuted {
        return vec![F2BoolPoly::from_monos(vec![F2BoolMono::one()], n_vars)];
    }
    d.forced.iter().map(|&(var, value)| {
        let mut monos = vec![F2BoolMono { mask: 1u64 << var, ..Default::default() }];
        if value { monos.push(F2BoolMono::one()); }
        F2BoolPoly::from_monos(monos, n_vars)
    }).collect()
}
```
(Field names of `F2BoolMono`/`Decision` must be checked at implementation time; `Decision` is
`{ refuted: bool, forced: Vec<(u32, bool)> }` as used at
[Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/src/cryptanalysis/f4_gf2.rs#L127).)

Sites that must be revisited for exhaustiveness or policy, all in `koblitz_groebner.rs`:
`degree_ladder` (7136), `reduce_system_uncached` (7610), the inherit guard (9188/9195), the
quadratic-tail guard (9238), the closure-rounds guard (7969), and `SolveOptions::resolve` (7414 —
falls into `_ => LowestFree`, which is the correct choice for a from-scratch engine and needs no
edit).

Cost of the patch: ~60-90 lines in one file; zero lines in `f4_gf2.rs`; one new unit test that
runs `MatrixF4{3}` and `RankIndexed{3}` on the existing ladder draws and asserts equal
`(refuted, forced)` sequences — the kernel-level row equality is already tested at
`src/cryptanalysis/f4_gf2.rs:1653`.

## Q5. What did I run, and what is the smallest next run?

### Takeaway
**No A/B was run.** This checkout has no `target/` directory at all, so nothing is built here
(contrary to the "built in dev" expectation), and `f4_ab_confirm`'s contract is release-only with
two prebuilt example binaries. Per the assignment's stop rule, I stopped at the plan. Moreover,
even with binaries, `f4_ab_confirm`'s cells would not exercise `SolverEngine` (Q3), so the control
run needs one extra argument in `koblitz_decompose_bench` (or a small new example) first.

### Cited Findings
- `ls target` in the worktree returns nothing; `target/release`, `target/debug` and
  `target/*/examples` do not exist. There is no `.cargo/config.toml`, and `CARGO_TARGET_DIR` is
  unset in the environment, so artifacts are not redirected elsewhere for this worktree.
- `f4_ab_confirm` documents and assumes release: "cargo run --release --example f4_ab_confirm"
  and takes the two bench binaries as path arguments —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/f4_ab_confirm.rs#L1).
  The T14 report likewise instructs `cargo test --release --lib -- f4_gf2_same_binary_comparison`
  and warns it takes ~13.5 s for four arms in release —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/docs/ic/perf/F4_GF2_PORT_COMPARISON_20261018.md#L24).
- The relation-search carrier exists and already prints stage stats and a decomposition
  fingerprint: `cargo run --release --example koblitz_decompose_bench -- [a] [n] [targets] [m]`,
  with the engine hardcoded to `SolverEngine::default()` at line 55 —
  [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/koblitz_decompose_bench.rs#L1)
  and [Source](file:///Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/examples/koblitz_decompose_bench.rs#L48).

### Inferences — smallest next run, in order
1. **Patch + unit test only (debug, no timing):** apply the Q4 sketch, then
   `cargo test --lib -- koblitz_groebner::tests::rank_indexed_matches_matrix_f4` (new test). This
   proves the arm's row conversion without any release build.
2. **Control A/B, debug for decisions only:** add a fifth positional `engine` argument
   (`matrix|inherited|rank`) to `examples/koblitz_decompose_bench.rs`; run each engine on the same
   fixed targets and diff the printed decomposition fingerprints and `SolveStats`. Debug is
   sufficient because the fingerprint equality, not the wall time, is the claim.
   Suggest `KIC_F4_INHERIT=0` for the matrix arm until the new variant exists.
3. **Frozen timing A/B (release, the ~1 h build):** widths 22-32 variables require choosing
   `(m, ℓ)` so that the system's `n_vars` lands in that band. From the T14 cell, `m = 3`,
   `ℓ = 5` gives 30 variables, i.e. `n_vars = 2·m·ℓ`; so 22-32 means `(m=2, ℓ=6..8)` →
   24/28/32 and `(m=3, ℓ=4..5)` → 24/30. Confirm against the `n_vars` that
   `build_decomposition_system` returns (the kernel bench already destructures it as the second
   tuple element, `examples/koblitz_f4_kernel_bench.rs:45`) before freezing.
4. **Switch A/B (release, same build):** at each width, four arms
   `{default, KIC_F4_ACTIVE_MULTIPLIERS=0, KIC_F4_SOLVER_LINEAR_TAIL=0, KIC_F4_FLAT_MATRIX=0}`
   plus `KIC_F4_MAX_DEGREE_ONLY=0` as a fifth, with A/A repeats, using `f4_ab_confirm`'s
   interleave/bootstrap only if a solver-level cell is added to it. Report old/new medians and the
   `f4_profile()` word-XOR counts, since the 30-variable regression is a build-mode effect and
   should show up in both wall time and row/column counts.
5. **Do not** use the existing `f4_ab_confirm` cells for T18: `f4_fp_bench` is prime-field and
   `koblitz_f4_kernel_bench` is a matrix microbenchmark; neither calls `solve_boolean_system`, so
   `KIC_F4_INHERIT` / `KIC_F4_RANK_INDEXED` are dead variables in those children.

### Gaps
- No timing was taken, so this note says nothing about whether `RankIndexed` beats `InheritedF4`
  end-to-end; the kernel numbers only bound the expected gain at the reduction step.
- The exact `(n, m)` → `n_vars` mapping in `koblitz_decompose_bench` was not verified by running
  it; the `2·m·ℓ` formula is inferred from the one documented cell (30 variables at m=3, ℓ=5) and
  must be read off `build_decomposition_system` before freezing the 22-32 panel.
- The 2026-11-18 L11 verdict (18-42×, "does nothing to InheritedF4") could not be checked against
  a primary file in this checkout; it is cited second-hand from the lead note. A search for the
  source also came up empty outside the worktree: `find /Users/adamburan -maxdepth 3 -iname
  '*thesaurus*'` returned nothing, and the in-repo `docs/ic/state-of-ic-20261118/report.html`
  mentions `f4_gf2` only as a module name, not with the 18-42× comparison.
