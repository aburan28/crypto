# Special-j solving degree on prime-field PKM Kummer-tower systems (2026-12-02)

Lead: `LEAD-STR-special-j-ic-semaev` (thesaurus `isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md`,
"Special-j curves (j = 0, 1728) and S₃ support", open-leads table row 4). Every number below is
**[pcc:unverified]**. Toy/public parameters only (p = P1 = 2013265921, random synthetic curves);
all compute local, 4 cores, under 8 GB, about 40 min in total.

## Question

At a fixed group order N, does a j = 0 (a = 0) or j = 1728 (b = 0) model lower the first-fall
degree, the last-fall degree d_F (mutant/HKY closure), the F4 solving degree D, or the counted F4 cost
of the prime-field Semaev decomposition system, compared with generic-j curves of the same N?

## Method

- **System.** The prime-field Petit–Kosters–Messeng Kummer-tower system of
  `examples/pkm_tower_pilot.rs` (`--controls tower`, reduced presentation), rebuilt here from the
  same formulas: x = g·y₀, y_{j+1} = y_j², y_{t−1}² = 1 (so |V| = 2^t). For m = 2 the system is
  S₃(x₁, x₂, x_R). For m ≥ 3 it is the chain S₃(x₁, x₂, u₀), …, S₃(u_{m−3}, x_m, x_R) with free u_k.
  The target x_R is a random point's abscissa (inconsistent).
  This is the regime the earlier special-j pass named as open: here S₃ and quadratic tower relations
  set the degree, not a degree-B membership polynomial.
- **Instruments.** These are the repository's own engines, compiled verbatim by `#[path]` from
  `src/cryptanalysis/` (no copies, no edits; hashes in `FROZEN.sha256`):
  - `hky_fp_tower::fall_degrees`: the mutant (HKY) closure V_{F,c} on the tower quotient ring. It
    gives the operational first fall degree (`ffd`), the last fall degree `dF` (least c with 1 ∈ V_{F,c})
    and the closure multiply-adds. This is the prime-field counterpart of the `SolverEngine::Closure` /
    `dreg_closure_*` instrument, which is binary-only.
  - `f4_fp_tower::f4_tower`: F4 on the tower ring. It gives `solving_degree_max` (D), the matrix sizes
    and the counted unit (F_p multiply-adds).
- **Arms.** For each draw d there are seven arms. J0 is y² = x³ + b. J1728 is y² = x³ + ax.
  G0a/G0b and G1a/G1b are generic (a, b ≠ 0) curves with exactly the same #E as J0 or J1728;
  each pair is an **A/A arm**. CUSP has a = b = 0: it is singular and drops the most monomials,
  so it serves as the detector-sensitivity arm. A **planted** m = 2 control runs as well.
  Group orders are proven: BSGS gives a multiple, and the exact order of a point is > 4√p, so the
  multiple in the Hasse interval is unique. Each generic curve was found by a [N]P = O filter and
  then re-verified by an independent BSGS order.
  Arms are paired by draw and share the tower (g, ζ). Six distinct draws give four distinct j = 0
  orders and three distinct j = 1728 orders.
- **Seeds (frozen, `PROTOCOL.md`).** Master seed 20261202. Streams come from SplitMix64 over
  [1,d] curves, [2,d] generic search, [3,d,t] tower and [4,d,m,t,arm] target.
- **Protocol.** `PROTOCOL.md` was frozen before the panel. Amendments 1 and 2 were frozen after the
  panel and before their runs; they are **post-hoc and exploratory**. Each was triggered by the result
  of the run before it. Hashes are in `FROZEN.sha256` and `FROZEN_A1.sha256`.

## Results

### Panel (pre-registered), 455 rows (`runs/`, `results_panel.md`, `results_panel_ratio.svg`)

| m | t (|V| = 2^t) | draws | input support J0 / J1728 / generic / CUSP | ffd | dF (all arms) | D (all arms) |
|---|---|---|---|---|---|---|
| 2 | 2–5 | 6 | 9 / 9 / 9 / 6 | 4 | 4 | 4 |
| 2 | 6–7 (8: 2 draws) | 6 | 9 / 9 / 9 / 6 | 4 | 5 | 5 |
| 3 | 2 | 6 | 18 / 19 / 22 / 12 | 4 | 5 | 5 |
| 3 | 3, 4 (t=4: 2 draws) | 6 | 18 / 19 / 22 / 12 | 4 | 6 | 6 |
| 4 | 2 | 6 | 27 / 29 / 35 / 18 | 4 | 6 | 6 |

- **Degrees.** In 0 of 348 special-vs-matched-generic comparisons (ffd, dF, D) does the special arm
  differ. CUSP equals the others too.
- **Cost (F4 multiply-adds, special / mean of the matched generic pair; the A/A ratio is exactly 1.000
  in every cell):**

| m, t | J0/G0 | J1728/G1 | CUSP/G0 | closure J0/G0 | closure J1728/G1 |
|---|---|---|---|---|---|
| m=2, t=2–8 | 1.000 | 1.000 | 0.935–0.996 | 1.000 | 1.000 |
| m=3, t=2 | 1.187 | 0.973 | 0.379 | 0.954 | 0.944 |
| m=3, t=3 | 0.989 | 1.003 | 0.351 | 0.989 | 0.977 |
| m=3, t=4 | 1.145 | 1.001 | 1.206 | 1.010 | 1.001 |
| m=4, t=2 | 0.920 | 0.929 | 0.819 | 0.922 | 1.004 |

  Each ratio is the same in every draw of its cell, because the counts depend only on the support.
  The A/A floor is exactly zero.
- **Planted control.** On 46 planted systems the closure never reached 1 and F4 never refuted.
- **Why m = 2 is null by construction.** On a Kummer base, the normal form of S₃ has support
  {1, z, z²}⊗{1, z, z²} (9 monomials) for every (a, b). The a- and b-terms fall on monomials that are
  already present, so only the coefficients change. The theorem in
  `research/prime_fall_degree_20261027/DERIVED.md` D3 gives ffd = 4 whenever 3x_R² + a ≠ 0, which
  includes a = 0 and b = 0. The panel confirms this: J0, J1728 and the generics give bit-identical counts.

### Follow-up (post-hoc, Amendments 1 and 2; `runs/C2.jsonl`, `runs_f1/`, `results_followup.md`)

| cell | draws | D: J0 / G0a / G0b / J1728 / G1a / G1b / CUSP | dF: J0 vs generics | F4 muladds J0/G0 | J1728/G1 |
|---|---|---|---|---|---|
| m=4, t=3 | 0, 1, 2, 3 | **6** / 7 / 7 / 7 / 7 / 7 / **6** (all 4 draws) | **6 vs 7** (draws 0, 1) | 0.989 | 0.991 |
| m=5, t=2 | 0, 1 | 6 / 6 / 6 / 6 / 6 / 6 / 6 | not measured (cmax 5) | 1.104 | 0.896 |

- How dF = 7 for the generics is established: on draws 0 and 1 the closure V_{F,6} completes without 1
  (dim V_{F,6} = 2517 against 9740 for J0), so dF ≥ 7. F4 gives D = 7, and dF ≤ D, so dF = 7.
  J0 and CUSP reach 1 at c = 6 with identical dimension profiles [1, 15, 108, 500, 1686, 4458, 9740],
  so the drop comes from a = 0 alone. J1728 behaves like the generics.
- The degree drop does **not** reduce the counted F4 cost (0.989×). The widest matrix is the same
  (9456 vs 9452 columns). On the closure instrument, J0 does all its work at c = 6, while the generic
  arm's c = 7 closure ran past the 120 s budget (> 86·10⁹ multiply-adds on draw 0).
- At m = 5, t = 2 there is no degree effect. The drop seen so far sits exactly where the generic D first
  steps up (m = 4, t = 2 → 3: 6 → 7, while J0 stays at 6). It may be a one-step delay rather than a
  persistent gap.

## Verdict: ALIVE (narrowed)

These are the frozen rules applied as written. The pre-registered panel shows no degree effect and only
mixed-sign constant cost factors. On their own those would read NARROWED/KILLED. Amendment 1's rule is
met, however: J0's D is below both matched generics on 4/4 draws at (m = 4, t = 3), dF is likewise lower
on 2/2 draws, and the A/A pairs are equal. That makes the verdict ALIVE, scoped as follows:

- **Closed here:** j = 1728 (b = 0) shows no degree effect anywhere. m = 2 is null by construction
  (support collapse plus D3). m = 3 at t ≤ 4 shows no degree effect. None of the cost ratios favours
  the lead: they are mixed in sign, ≤ 8 % in its favour, constant in each cell, and include 1.19× and
  1.15× penalties. Together with `research/special_j_degree_20261130` (membership bases, F4 and a
  deficit-profile first fall, also null), the support-reduction premise does not hold at m ≤ 3.
- **Open:** a = 0 (j = 0) lowers D and dF by one at (m = 4, t = 3). The cause is the coefficient a = 0,
  not the group order, since the system never depends on N. So far the drop does not reduce the counted
  cost. The result is post-hoc, comes from a single cell, and is cost-neutral. It is not an
  index-calculus improvement and must not be promoted.

## Next action

Run `PROTOCOL_NEXT.md` (frozen; it needs more than this task's 10 min/run budget). The cells are
m = 4 at t = 4 and 5, m = 5 at t = 3, m = 6 at t = 2, and a dF replication at m = 4, t = 3 on draws 4–9.
The decision is whether the j = 0 gap persists, grows, or closes as a one-step threshold shift. The
mapping is fixed there: closes ⇒ KILL for PKM Kummer bases; persistent but cost-neutral ⇒ NARROWED;
grows or F4 cost < 0.9 ⇒ test in the IC pipeline against matched rho. A cheap desk step can run in
parallel: explain the (m = 4, t = 3) drop from the weighted homogeneity of S₃ at a = 0 (x of weight 2,
b of weight 6). J0 and CUSP share the closure profile exactly, which points at that mechanism.

## Files

- `PROTOCOL.md` (panel plus Amendments 1 and 2), `PROTOCOL_NEXT.md`, `FROZEN.sha256`, `FROZEN_A1.sha256`.
- `tool/` is the Rust driver: `src/main.rs` builds the systems, curves and orders; `src/lib.rs` includes
  the two engines from `src/` by path. Build with `cargo build --release` in `tool/`.
- `analyze/` is the Rust analysis, which writes `results_*.md` and `results_*_ratio.svg`.
- `run.sh` (panel) and `run_f1.sh` (follow-up). `runs/*.jsonl|log` hold the raw panel data;
  `runs_f1/` holds the raw follow-up data. Each has a `queue.log`.
- `results_panel.md`, `results_panel_ratio.svg`, `results_followup.md`, `results_followup_ratio.svg`.
  In `results_followup.md`, draw 1 at m = 4, t = 3 shows the cmax = 6 run; the closure-cost ratios
  there mix cmax 5 and 6 and should not be read.

## Errors

- The panel's `P` (planted) job failed at once: `run.sh` passed `planted` before cmax and the budget.
  It was rerun by hand with the arguments in the right order. That is logged in `runs/queue.log`, and
  its seeds are unchanged.
- `C2` (m = 4, t = 3) hit the 600 s timeout after 3 of 7 arms. That triggered Amendment 1.
- Amendment 1 added one environment variable, `SPECIALJ_DRAW_FROM`, to skip earlier draws. The streams
  are per-draw, so draw d is bit-identical either way. Two checks confirm this:
  - Representative replay: the Amendment-1 build with `SPECIALJ_DRAW_FROM=1` reproduces all 14 of the
    panel's draw-1 rows at m = 2, t = 2–3. The curves, order, tower, target, ffd, dF, D, both
    multiply-add counts, the closure dimensions and the matrix width all match.
  - The draw-1 rows at cmax 5 and at cmax 6 agree on D, the F4 multiply-adds and x_R for every arm.
- The first `analyze` build wrote to fixed names that were then removed. The outputs that remain come
  from the final build.

## Sources checked

- Repo grep for `special-j`, `special_j`, `j=0`, `1728`, `a=0` together with fall/solving degree, across
  `research/`, `docs/`, `leads.log` and `backlog/`:
  - `research/special_j_degree_20261130/README.md` and `deficit/README.md` (2026-12-01/02, OpenCode).
    These hold membership-polynomial bases {0..B−1} at p = 1009 and 10,007 with `f4_fp` and a
    deficit-profile ℓ_fd. They report no degree effect at m = 2 (with matched-generic panel) and
    m = 3 (single curve), and J0 F4 cost 1.44–1.66× generic at m = 3, B = 8. This study adds the
    PKM-tower regime, the HKY closure dF and A/A panels, and m = 3 and 4.
  - `backlog/XP-20261130-special-j-solving-degree/README.md` and `PROTOCOL.md` (card; draft).
  - `docs/session-logs/2026-11-30.md` (entries 2026-12-01T16:10Z and T18:30Z) and
    `docs/session-logs/2026-12-01.md` (2026-12-02T09:30Z).
  - `research/prime_fall_degree_20261027/PREREGISTRATION.md` and `DERIVED.md` (D2 Kummer group-algebra
    grading, D3 ffd = 4 theorem with hypothesis 3x_R² + a ≠ 0, D4, gate dF ≤ D).
  - `research/volcano_ecdlp_census_followup_20261023/` (named in the task; it measured only yield and rho
    at j = 0) and `research/ic_prime_generic_closure_20261119/README.md` (context: generic prime IC is
    bounded by √r).
  - Instrument sources: `src/cryptanalysis/hky_fp_tower.rs`, `src/cryptanalysis/f4_fp_tower.rs` and
    `examples/pkm_tower_pilot.rs` (`s3`, `kummer`, `summation`, `target_curve`).
- research-kb MCP (`search_knowledge`, `kb_status`): **not available in this session**, since no
  research-kb tool was exposed. The novelty claim is limited to what the repo grep found: the closure dF
  and the PKM-tower regime had not been measured at j = 0 or 1728.
