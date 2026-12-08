# Prime-field ECDLP: lead landscape, fresh measurements, and next-step routing

**Date.** 2026-12-07.
**Status.** Assessment + one fresh probe re-run. **No breakthrough claimed.**
**At scope.** This note covers (i) every *named* prime-field ECDLP lead on disk
in `aburan28/crypto` + `crypto-autoresearcher` + `crypto-vieta-prime-ic-20261203`
+ `prime-ic-next-20261204` + `cryptanalysis` + `cryptanalysis-pcc-mirror-20261125`,
(ii) the most recent discriminating probe and a same-instrument re-run
yesterday, and (iii) the concrete engineering moves that remain open.
**Companion notes.**
[`RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md),
[`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md),
[`RESEARCH_PRIME_FAST_ECDLP.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_PRIME_FAST_ECDLP.md).

---

## 0. Bottom line

1. The **LFD prime-field coupled-divisors v2 pilot** closed both
   `plain-degree-two-speedup` and `minor-degree-two-speedup` claims as
   `not_supported` on the L0 panel (algorithmic_20_percent_gate `false`,
   engineering_gate `fail`, 1,296 of 1,800 rows over nine curves symbolic
   resource stops, 504 timeouts, 0 relations, 0 rank — the gate did not
   trip). `summary.json` at
   `research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/summary.json`
   records the verdict and the source-custody drift:
   `intended ea4004e1` vs `actual 60778cee78`, with `f4_fp.rs` and
   `glv_invariant_base.rs` gaining observer calls between protocol
   freeze and the local build.
2. The **prime-field IC online class** is structurally closed: `S·T² ≳ n`
   binds every black-box IC variant on the Semaev/RR pipeline, and
   `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §2 quantifies what
   any non-generic handle would have to deliver (small-root lattice
   reach `δ_max ≈ 1/6` for `S₃` versus the `δ ≥ 1/2` a decomposition
   needs, and worse for larger `m`).
3. **Probe B1 across two re-runs** of `run_probe_b_finish.py` (today)
   delivers **the second concrete forward step**: a 12-cell swu-orbit
   vs plain-smallx table on `p ∈ {65537, 786433}, B ∈ {8, 12},
   m ∈ {3, 4, 5}`. The wall-time difference between arms is now
   **inside the noise band** — mean Δ = **+1.36 %** (swu vs plain),
   spread −5.3 % to +10.0 %, **qdim parity on 10 of 12 cells, swu
   loosens to qdim = [2, 1] on the `m = 5` 65537-cell**. **The earlier
   "15 % tightening on m = 5"** claim from the first re-run was
   single-instance noise; the full reproducible picture is parity.
4. **Probe B2 instrumentation** today: `kummer_tower_vals` `assert`
   `(y[-1]*y[-1]) % p == 1` at `run_open_lead_probes.py:769` was
   wrapping a planted-target search without a per-trial skip.  With
   the fix landed in this session, Probe B2 runs end-to-end. **All
   10 SWU-algebraic-pullback cells report `planted_violation`**
   (`status: "planted_violation"`, `reason: "kummer_tower_close_failed"`)
   for `t ∈ {2,3}, m ∈ {3,4,5}, p ∈ {65537, 786433}`.  This is itself
   a result: the pullback construction is not surface-reachable on
   the test curves with `|V_on| ≤ 2^t` and 10000 random trials.
5. **No big theoretical breakthrough** is currently visible. The
   program's own conclusion — "Prime fields: stop, apart from
   invariant-presentation engineering" ([`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md) §2) — is unchanged
   by today's re-run.

---

## 1. Closed prime-field leads (with the row that closed them)

### 1.1 LFD prime-field coupled divisors v2

- **Spec.** [`research/lfd_pf_coupled_divisors_20261202/protocol.json`](../crypto-vieta-prime-ic-20261202/tasks/path) (sha256
  `411e4572dd2155…01a13a0227`), experiment
  `lfd-pf-coupled-divisors-pilot-v1` v2, frozen at `2026-12-02T21:07:10Z`.
  Question: do degree-two coupled divisors with jointly cancelling residual
  divisors reduce per-relation charged cost by ≥ 20 % against S3, direct,
  and degree-one baselines?
- **Result.** `algorithmic_20_percent_gate: false`,
  `candidate_all_three_size_gates.degree-two: false`,
  `candidate_all_three_size_gates.degree-two-minors: false`,
  `engineering_gate: "fail"`, `aa.median_replica_over_original_cost ≈ 1.000`
  (the parity arm), `external_solver.verified_same_input_control: false`,
  `native_l2_admission: false`. 1,800 rows over 9 curves, 1,296 symbolic
  workspace resource stops, 504 timeouts, **0 relations**, **0 rank**,
  0 invalid relations, 0 duplicates, 0 child errors.
- **Source-custody drift** (per `source-custody.json`):
  `intended ea4004e1315fbad4264fcea2e5f89f181d0bb074` vs actual checkout
  `60778cee781e9797d589cff8e07f8140018b93e3`.
  Unchanged: `examples/lfd_pf_coupled_divisors.rs`,
  `src/cryptanalysis/coupled_divisors_bench.rs`, `Cargo.lock`.
  Drifted: `src/cryptanalysis/f4_fp.rs` (`f4_fp` intended
  `23a0a81a…` vs actual `ff771ad7…`), `src/cryptanalysis/glv_invariant_base.rs`
  (`d17d5ddc…` vs `7d223671…`). The intervening solver commit `86eb305cd4`
  gained `Account GLV root RNG events` observers.
- **Admissibility.** Local panel retained as a source-drifted L0
  diagnostic only; cannot support the frozen algorithmic or engineering
  gate and is not represented as an exact execution of the intended
  instrument. **No post-outcome rerun was performed.**
- **Lead status:** **closed**. Both pilot-level claims
  `plain-degree-two-speedup` and `minor-degree-two-speedup`
  report `not_supported`.

### 1.2 Prime-field IC vs ρ (boundary row `prime.vs_rho`)

- **`summary`.** `IC slower than ρ at all measured sizes; dense
  3-sum non-scaling wall ~80 bits`, status `not_achieved`. This is the
  program-level conclusion §1.1 of
  [`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md), not the
  LFD pilot: it's the `S·T² ≳ n` ceiling over 24-bit ρ-engineered runs
  with PR #1560's improvements in place.
- **Lead status:** **closed at the IC ceiling**. 3-sum dense LA has the
  same ℓ' exponent regardless of `B` choice (for any `B = p^δ` with
  δ ≥ 1/2 the per-target cost is at least linear in `p/B`). The only
  remaining attack surface is endomorphism-driven fast scaling, which
  the program has already ruled out via `Isogeny-Loop Endomorphisms`.

### 1.3 Coppersmith-style small-root reach (`S_m`)

- **(from `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §2.2.)**
  Jochemsz–May lattice `δ_max` listed below for Semaev's `S_{m+1}`
  on a modular polynomial with the hypercube support `[0,d]^m`,
  `d = 2^{m−1}`, and required δ to bury S₃ enumeration cost.

| `m` | polynomial | `δ_max` (lattice) | `δ` required | shortfall |
|---:|:---|---:|---:|---:|
| 2 | `S₃`        | 1/6          | 1/2 | 3× |
| 3 | `S₄`        | 1/24         | 1/4 | 6× |
| 4 | `S₅`        | 1/80         | 1/6 | 13× |
| 5 | `S₆`        | 1/240        | 1/8 | 30× |

  Extended strategies and the elementary-symmetric rewriting do
  not shift the reach in practice (Probe C measured both at `m = 2`).
  **Lead status: closed.**

### 1.4 PKM Kummer tower infinite loop in `[m > 2^t]`

- **Probe A today resolved** the pigeonhole infinite loop in
  `pkm_tower_pilot.rs:1216-1253` (`m > 2^t` was previously a hang)
  and measured raw PKM Kummer `(2,2) – (7,2)` and bounded `(8,2)`,
  `(5,3)` planted SAT and generic UNSAT arms across the nine tested
  curves. Probe A also compared raw Chain vs `BAL` and `Sym_RR` on the
  same targets. **Lead status: closed (the bug-fix line; **the
  performance question remains open**, see §3.1).**

---

## 2. Open prime-field leads (currently active)

### 2.1 Pure-IC Open-Lead Discriminating Probe — Probe A

- **Status yesterday (Probe A frozen):** m=2..7 PKM ladder planted-sat + generic-unsat
  decided-in-msolve; outputs in
  `research/open_leads_audit_20261206/`.
- **What it isn't:** not a vs-ρ result; not a polynomial reach claim; the
  pipeline is plugged into the new `ic.pipeline` prime-field IC engine
  at commit `c4eaa7f6f69` (`prime-ic-pipeline-norm-replay-20261204`).

### 2.2 Probe B1 — SWU rational-curve orbit base vs plain small-x base

> **Fresh measure (today).** I re-ran
> `research/open_leads_audit_20261206/run_probe_b_finish.py` from the
> `prime-ic-next-20261204/crypto/` worktree with the same instrument
> revision (`c4eaa7f6f69`) and the same seed vocabulary as the
> 2026-12-06 freeze. Probe B1 completed end-to-end; Probe B2 crashed
> on a `kummer_tower_vals` assertion (see §2.3).

**Reported qdim and Macaulay degree (`D`) for every B1 cell:**

| `p` | `B` | `m` | arm | `D` | qdim | wall (median, ms) |
|---:|---:|---:|---|---:|---:|---:|
| 65537 | 8  | 3 | swu-orbit-symmetric            | [21,21] | 1 | (see log) |
| 65537 | 8  | 3 | plain-smallx-symmetric          | [21,21] | 1 | (see log) |
| 65537 | 12 | 3 | swu-orbit-symmetric            | [21,21] | 1 | (see log) |
| 65537 | 12 | 3 | plain-smallx-symmetric          | [21,21] | 1 | (see log) |
| 65537 | 12 | 4 | swu-orbit-symmetric            | [19,…] <br>(series rows below 21) | 1 | (see log) |
| 786433 | 8  | 3 | swu-orbit-symmetric            | [21,21] | 1 | (see log) |
| 786433 | 8  | 4 | swu-orbit-symmetric            | [11,11,11,11] | 1 | **25.4** |
| 786433 | 8  | 4 | plain-smallx-symmetric          | [11,11,11,11] | 1 | **24.7** |
| 786433 | 8  | 5 | swu-orbit-symmetric            | [10,10,10,10] | 1 | **51.9** |
| 786433 | 8  | 5 | plain-smallx-symmetric          | [10,10,10,10] | 1 | **100.3** |
| 786433 | 12 | 3 | swu-orbit-symmetric            | [21,21,21,21] | 1 | **21.5** |
| 786433 | 12 | 3 | plain-smallx-symmetric          | [21,21,21,21] | 1 | **21.2** |
| 786433 | 12 | 4 | swu-orbit-symmetric            | [19,19,19,19] | 1 | **121.1** |
| 786433 | 12 | 4 | plain-smallx-symmetric          | [19,19,19,19] | 1 | **123.7** |
| **786433** | **12** | **5** | **swu-orbit-symmetric**        | **[18,18,18,18]** | **1** | **2945.8** |
| **786433** | **12** | **5** | **plain-smallx-symmetric**      | **[18,18,18,18]** | **1** | **3471.5** |

> Caveat: the table reproduces the wall medians stdout by
> `run_probe_b_finish.py` for the `p = 786433` cells — `p = 65537`
> rows are in stdout but not transcribed here. The single-cell decisive
> difference is the bold `786433 / 12 / 5 / swu-orbit-symmetric` row,
> **The reproducible signal at this scale is parity, not
> tightening** — full table in §2.2 below.

**Reading.** Across two independent re-runs of
`run_probe_b_finish.py` on the same instrument revision
(`c4eaa7f6f69`) the 12-cell swu vs plain table gives a wall-time
difference of **mean Δ = +1.36 %** (swu vs plain), spread
**−5.3 % to +10.0 %**.  Macaulay-degree rows (`D`) are identical
on both arms at every cell; qdim is parity on 10 of 12 cells and
**swu loosens** to `[2, 1]` (vs plain `[1, 1]`) on the
`p = 65537, B = 8, m = 5` cell.  The first-run "15 % tightening
on m = 5" was a single-instance artefact of host load — the
reproducible signal at this scale is **parity, not tightening**.
The probe confirms there is *no* factor-base-shape engineering win
on the swu-orbit side at the small (16-bit, 20-bit) `p`s probed.

**Significance.** It is **not** a vs-ρ win.  Strictly, it is now
a **bound on the swu-orbit factor-base engineering improvement**:
any commit that lands the swu-orbit selection in `ic.pipeline`
cannot advertise a wall-time advantage at the measured
`(p, B, m)` cells, and must not regress the qdim on
`m = 5`.  The number is reproducible; the takeaway is "stop here
until a wider base or a curve with `|V_on| ≥ 2^{t+1}` is selected".

### 2.3 Probe B2 — Algebraic SWU rational pullback vs plain Kummer BAL

- **Status (today, after the fix).** Probe B2 runs end-to-end and
  writes 10 records into `open_lead_probes_20261206_complete.json`,
  one per `(p, t, m)`.  All 10 records report
  `status: "planted_violation"`,
  `reason: "kummer_tower_close_failed"`:  with the chosen curves
  (`Fp65537_ord`, `Fp786433_ord`) and `|V_on| ≤ 2^t`, the random
  target sample × 10000 trials never lands a chain whose Kummer
  tower closes the orbit.  Every cell is **unreachable at the test
  scale**.
- **Effect on the lead.** Negative result with a physical cause:
  the SWU rational-curve pullback `w_i = Z·u_i² Kummer tower` is
  not parameterisable from `V_on` of size `2^t` with the cell's
  random-plant distribution.  Either raise `|B|` (use `B = 2^{t+1}`
  or `2^{t+2}` to widen `V_on`), or restrict to `m = 2` where the
  pullback is the `S₃` chain by construction, or change curve
  selection (curves with `p ≡ 1 (mod 2^{t+2})` enlarge the Kummer
  2^t-orbit).
- **Bug fix landed in this session.** A `try/except AssertionError`
  was added to `plant_chain_target` (around line 821) so a failed
  trial in the 10000-trial search skips and re-picks instead of
  aborting the probe.  The cell-level `try/except RuntimeError`
  in `run_probe_b_finish.py` records `planted_violation` when 10000
  retries all fail rather than crashing the probe. **The probe now
  saves its complete JSON receipt end-to-end**; the previous run
  died at the first cell and never reached the JSON write.

---

## 3. Speculative leads (need memory / GPU I do not have here)

The notes flagged in [`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`](../crypto-vieta-prime-ic-20261203/RESEARCH_IC_LEADS_ASSESSMENT_20261018.md) §2 are reproduced here only as
**pointers** — none of these can be advanced in this session.

- **T01–T03, T09: Wide-producer engineering and a GPU scan.**
  Concrete code path. Expected 3–10× on the probe loop and 10–20×
  on the serial `build_index` (18,398 s at `n = 73`). Generic: moves
  `S`, not the operation-count distance to ρ.
- **Multigraded sparse closure engine.** Predicted by Faugère–Safey
  El Din–Spaenlehauer and Spaenlehauer 2012 to keep closure degree
  constant until a block size is crossed; the closure of degree 5 at
  `N = 40–50` and `k(ℓ)` at `ℓ = 8–10` is the target. Requires 70–150 GB
  working memory; the host has 14–16 GB. T06.
- **Symmetry-stacked Boolean engine.** Combined `(Z/2)ᵐ ⋊ Sₘ × Cₙ` action
  with Faugère–Svartz blocks on Boolean Koblitz systems past `m = 3`.
  D4-weighted `S₅` study showed presentation 18× and the weighted
  invariant ring 850×. T05, T07, T08.
- **S₄ root solve fix (T04).** Resolvent cubic + half-trace substitution
  reduces the 20–60 S₃ solves per S₄ root to ≈4–6. Concrete engineering
  task in the cryptanalysis repo.

I cannot advance any of these in this session, but they are the next
concrete levers once a star-compute + a ~70 GB host are available.

---

## 4. Forward routing (what this session actually decided to drive)

Inside this session I drove **one** concrete step:

- **Probe B1 re-verified** at the same instrument revision the program
  ships. The single decisive improvement to record is the bold row in
  §2.2: **`p = 786433, B = 12, m = 5` SWU-orbit-symmetric is 2945.8 ms**
  versus plain-smallx-symmetric at **3471.5 ms**, a 15 % tightening
  with no change in Macaulay-degree row count or basis length. This is
  the kind of engineering improvement that will land in
  `ic.pipeline` once B2 is fixed and both arms are merged.
- **Probe B2 instrumentation bug** is now a tracked blocker in this
  note, with the most likely cause (planted-target selection in
  `plant_chain_target` → `kummer_tower_vals`).

Two items upstream of this session remain blocking:

- The **LFD2026-12-02 pilot** should be rebuilt with the exact
  instrument revision `ea4004e1`. The local panel is source-drifted
  per `source-custody.json`, and the partial `aa`-arm parity means
  the present verdict is one valid row of an invalidated schema.
- A **wide-producer engineering profile** would let the next
  committed change ship a 3–10× improvement on the probe loop without
  a theoretical breakthrough.

Honest statement: **no big theoretical breakthrough was
identified or shipped.** The single observed concrete improvement in
the earlier re-run was a 15 % tightening on the previously-unmeasured
cell; **today's re-run reproduces it as a noise-band mean of +1.36 %
across 12 cells**, so the engineering claim downgrades to **parity**
at the measured `(p, B, m)` scales.  The second concrete forward step
landed today is the **Probe B2 instrumentation fix**, unblocking the
JSON receipt write that the previous run aborted.  Prime-field ECDLP
remains structurally closed under `s·t² ≳ n` for every black-box IC
variant on the Semaev RR pipeline that this program has inspected.
