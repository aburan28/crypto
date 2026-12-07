# Lineage map: R10 hillclimb vs the relroots-through-qsplit lineage

Cube-root goal 3 round, 2026-12-06 (OpenCode, branch
`opencode/cube-root-goal3-lineage-map-20261206`, PR #7050). All numbers here
are producer measurements or recorded statements from the cited artifacts,
`[pcc:unverified]`. This round ran **no new measurement**: it is the
mechanism/overlap map plus the frozen composition protocol
([`PROTOCOL.md`](PROTOCOL.md)) that the 2026-12-04 07:30 UTC session
registered as goal 3's next step ("Prioritize an exact mechanism/overlap map
between R10 and the later relroots-through-qsplit lineage, then freeze a
same-input composition test of the unique non-overlapping cuts",
`docs/session-logs/2026-12-04.md`).

Research-kb: the `scripts/research-kb` wrapper had no executable at round
start ("no executable found"); the `research-kb` MCP server became available
mid-round and was queried then (receipts in §5). KB revision
`d47bbc4827ae4884b5df841f6110b2f2`, last refresh 2026-11-20T01:04:31Z —
**older than the December Path-B lane records this map relies on**, so the
repository files remain the primary source and the KB served the
prior-art/literature queries only.

## 1. The two lineages

**Path A — the R10 hillclimb champion (2026-11-26).** Driver
`src/cryptanalysis/jv_extension_anchored_dlp.rs`, sieve
`src/cryptanalysis/jv_sieve_fast_m9.rs`, linear algebra
`src/cryptanalysis/jv_sparse_markowitz.rs`, descent
`src/cryptanalysis/jv_anchored_descent.rs`, relation structure
`src/cryptanalysis/jv_signed_matroid_graph.rs`. Evidence:
`../../hillclimb_until_stall_20261126/` (16 rounds `R0..R15`, protocol sealed in
`pre-call.sha256`; champion `R10` mean4 1,045.54G bitops at p1009 over seeds
{389, 101, 211, 307}, `REPORT.typ` §2). Round labels in `protocol.json`:
`r2_markowitz_sge_la`, `r3_partition_m9_fast_sieve`,
`r4_stickelberger_stack_2lp`, `r5_batch4096_sub64_fast_sextic`,
`r7_hilbert8_f4_stop`, `r8_wiedemann_addchain_la`,
`r9_zero_mul_deg4_sieve`, `r10_frob_basis_stickelberger_g`. Five-prime log
slopes in p at R10: total 1.280, relations 1.389, LA 2.053, descent 0.964
(`REPORT.typ` §4).

**Path B — the later relroots-through-qsplit lineage (2026-12-01..03).**
Base sieve `src/cryptanalysis/jv_sieve.rs` at the frozen revision
`fcda1e22` (main has since added 216 lines; cited line numbers are main's
unless marked "base"), assembled with
`../l1-steps-2-3/build/{fetch.sh,assemble.py}` from `fcda1e22` + `11c9a031`
into the `mini23` tree with `src/run50/`; identity-preserving patch chain,
one frozen lane per change:
`relroots → frobsplit → invtab → fdsq → lasmall → divlead → quadtab →
fqkara → qsplit` (plus `rankskip`, `lacscale` on the LA side), descent
`../nagao-nof4/` (L1+C1, no F4), counted linear stage
`../complete-accounting/counted-linear-stage/zero_dim_la.rs`, and the
128-target frozen protocol `../l1c1-cost/`.

**Current frontier (recorded state at the 2026-12-03 pinning,
`docs/ACTIVE.md`; qsplit composition in `docs/session-logs/2026-12-03.md`
21:25 UTC entry).** End-to-end mean 1.612e12 bitops per p1009 target
(relations 62%, L1+C1 descent 31%, linear algebra 6%); phase exponents in l:
relations 0.258, linear algebra 0.367 (0.323 width-normalized), descent
flat; distance to matched rho at w=0: 0.0104 at p1009, 0.0065 at p1511
(lower bounds; §5a ranking still forbidden while null-count gaps stay open).
t0000 relations after the whole patch chain: 958,288,317,754 bitops
(`../qsplit/runs/results.tsv` row 0, arm B), down from 1,992,547,472,264 at
the frozen base (`../relroots/runs/results.tsv` row 0, arm A) — a 0.481
product of the nine lane ratios.

**Comparability caveat (recorded 2026-12-04 07:30).** Path A's cohort is 4
seeds at p1009 under the Run50 accounting with null-count gaps; Path B's is
128 fresh p1009 targets with the counted overlay. The cohorts and accounting
are not directly comparable; every number below is cited to its own record
and no cross-path ratio is formed.

## 2. Mechanism / overlap map

Class keys: **dup** = same mechanism in both paths (B's instantiation is the
frozen, measured one); **uniq-A** = present only in path A; **uniq-B** =
present only in path B; **competing** = different strategies attacking the
same cost, port risk of double-count or identity breakage; **superseded** =
replaced in the current champion path.

| # | Mechanism | Path / round | Source (file:symbol) | Class | Measured effect (its own record) |
|---|---|---|---|---|---|
| M1 | F_p inverse table in the line sieve | A R3/R9; B `invtab` | A: `jv_sieve_fast_m9.rs:26 build_inv_table`, `:945 build_inv_2w_sq_table`; B: `../invtab/build/patch_invtab.py` | dup | B: t0000 relations 1,403.5e9 → 1,229.4e9 (0.876, `../invtab/runs/results.tsv`); B replaces the "Montgomery batch inversion of 2a, 3 per base step" (`../invtab/PROTOCOL.md` §1). A's `inv_2w_sq` is the same lever specialized to `inv[(2w)²]` lookups (`jv_sieve_fast_m9.rs:997` doc). Not ported to B. |
| M2 | Degree-4 A₁′ sieve (advance A₁′ instead of ωA₁′²) | A R9; B `fdsq` | A: `jv_sieve_fast_m9.rs:997 sieve_line_buckets_zero_mul`; B: `../fdsq/build/patch_fdsq.py` | dup | B: 1,229.4e9 → 1,182.9e9 (0.962, `../fdsq/runs/results.tsv`); A's round: relations 1,043.2G → 833.7G combined with M1 (`hillclimb REPORT.typ` R9 row). Same mechanism, two instantiations. |
| M3 | Per-B shared sieve arrays; base-restricted ρ pre-multiplication | A R9 `SharedBFast`; B `SharedB` | A: `jv_sieve_fast_m9.rs:961 SharedBFast` (`r_base[x] = N(B)(x)·ρ(x)` only at `in_base[x]`); B: `jv_sieve.rs:1174 SharedB`, `:1203 shared_for_b` (full `n4` array) | partial dup | A's base-restricted pre-multiplication is the unique sub-mechanism (only base abscissae get the `mm(t4[0], rho[x])`); B stores the full degree-4 value array. Composition candidate C3 (small). |
| M4 | Root reuse in the candidate step | A R5; B `relroots` | A: `jv_extension_anchored_dlp.rs:1478,2756`, `jv_sieve_fast_m9.rs:1902` (`roots_by_incidence(...).0`, batch 4096 / 64-plane sub-rank); B: `../relroots/build/patch_relroots.py` ((s,x) bump records, skips `roots_by_table` + membership loop) | dup family | B: 1,992.5e9 → 1,542.8e9 (0.774, `../relroots/runs/results.tsv`) — the largest single cut in B's chain. A's plane amortization not ported. **Accounting defect (F-acc below).** |
| M5 | Frobenius-matrix arithmetic in line enumeration | A R10 `FrobBasis`; B `frobsplit` | A: `jv_sieve_fast_m9.rs:1140 FrobBasis` (squaring-built columns, `<= 56` muls vs 735-mul Horner `compose_mod`); B: `../frobsplit/build/patch_frobsplit.py` | partial dup | B: 1,542.8e9 → 1,403.5e9 (0.910, `../frobsplit/runs/results.tsv`). Whether B's frobsplit already builds by squaring is an open sub-question for C1's port (the port must not double-count the same Frobenius muls). |
| M6 | Quadratic factors of G from an incidence table | B only (`quadtab`) | `../quadtab/build/patch_quadtab.py`, `FpRing::factor_lazy_quads`, `edf_quads`; `jv_sieve.rs:582 factor_lazy`, `:593 factor_lazy_hint` | uniq-B | B: 1,118.9e9 → 1,040.7e9 (0.930 dev/frozen, `../quadtab/runs/results.tsv`; `../quadtab/PROTOCOL.md` §5 prediction 0.935 held). No A counterpart. |
| M7 | Stickelberger (2,2) quartic/partition screen + fused disc/Legendre squarefreeness | A only (R4+R10) | `jv_sieve_fast_m9.rs:1539 split_quartic_stickelberger_stack`, `:488 divisors_deg4_from_atoms`, `:1193 lines_for_b_frob_stickelberger_m9`, `:1092 sqfree_and_disc_square`; `grep -ci stickelberger src/cryptanalysis/jv_sieve.rs` = 0 | **uniq-A** | A: R4 −1.14% total (relations 1,094.1G → 1,074.5G, −1.8%); R10 −5.70% total (relations 833.7G → 770.5G, −7.6%); fused screen = "0 extra GCD passes, skipping 50% of impossible partitions on deg ∈ {4..8} by Stickelberger parity" (`hillclimb REPORT.typ` §3). B's quartic split is the x^p resolvent + qsplit subalgebra powering — no parity screen. **Composition candidate C1 (top).** |
| M8 | AddChain scalar Wiedemann LA (sparse ±1/±2 rows, {±1}^N projection, exact orthogonality) | A only (R8) | `jv_sparse_markowitz.rs:605 WiedemannTracker` (doc: "keeps all input rows in their original ultra-sparse ±1, ±2 form … 0 ModrMul on \|coef\| <= 8 … exact O(N²) Berlekamp-Massey and full-matrix orthogonality verification M·h == 0 mod l"), `:472 accum_small_coef_mod_l`; wired at `jv_extension_anchored_dlp.rs:1400` | **uniq-A design**; B attacks the same cost differently | A: LA 447.35G → 43.35G (R8 row, −90.31%). B's LA = `jv_sparse_collection_rank.rs:117` → `jv_sparse_kernel.rs:355 randomized_lanczos` + `lasmall` + `lacscale` + `rankskip` + counted RREF (`jv_extension_deferred_pair_dlp.rs:13` uses `sparse_collection_rank::Tracker`; no markowitz/wiedemann-tracker import there). **Composition candidate C2, gated on row-structure compatibility.** |
| M9 | Online minimum-Markowitz sparse Gaussian elimination LA | A only (R2) | `jv_sparse_markowitz.rs:160 SparseMarkowitzTracker`; wired at `jv_extension_anchored_dlp.rs:1412` | superseded (within A by M8) | A: LA 447.35G → 269.32G (R2 row). B does not use it; M8 dominates it in A. Do not port. |
| M10 | Root-free partition test (parity self-test 507/507 over 1,024 planes) | A only (R3) | `jv_sieve_fast_m9.rs:522 lines_for_b_partition_m9` | competing (with M5/M6) | A: R3 −2.24% total with M1. B instead speeds up the Frobenius work itself (frobsplit, quadtab). Porting M10 on top of B's chain risks identity breakage and double-counting; excluded from the first composition, recorded as an open question. |
| M11 | Hilbert(8) early F4 stop in descent | A only (R7) | descent F4 ordering (`hillclimb REPORT.typ` R7) | superseded in B | B's descent replaced F4 entirely (nagao-nof4, M12). R7's ordering trick applies to the F4 Macaulay matrix, which B's descent does not build. Do not port. |
| M12 | Descent: traced multi-pattern F4 (A) vs Nagao L1+C1 no-F4 (B) | A `jv_anchored_descent.rs`; B `../nagao-nof4/` | A: descent 343.68G → 230.94G (R7); B: arm C `R_nagao` 0.9446, `R_descent_window` 0.9574, identity-preserving (goal 2 record, `docs/ACTIVE.md`; `../nagao-nof4/PROTOCOL.md`) | different designs; B is current | B's counted `C_l1c1` = 5.00e11 per target (`../e2e-l1c1/README.md`). B's own descent successor lead: the F4 replay kernel, 61% of Nagao residual work (2026-12-03 decision, `docs/session-logs/2026-12-03.md`). |
| M13 | Karatsuba tower arithmetic F_{p²}, F_{p⁶} | B only (`fqkara`) | `../fqkara/build/patch_fqkara.py` | uniq-B | B: 1,040.7e9 → 1,019.7e9 (0.980, `../fqkara/runs/results.tsv`); also re-prices the rho reference (Karatsuba tower 213,699 vs registered 338,229 bitops/step, `../fqkara/PROTOCOL.md` §1). A has no counterpart (schoolbook). |
| M14 | Quartic-split subalgebra powering + degree-feasibility line skip | B only (`qsplit`) | `../qsplit/build/patch_qsplit.py` (`pow_in_quadratic_subalgebra`, `DEGSKIP`) | uniq-B | Frozen run: `R_relations` 0.9400 [0.9397, 0.9402] REDUCES; `R_front` 0.9453; `E2E_with_l1c1_descent` 0.9616 [0.9605, 0.9627] (`../qsplit/runs/`; `docs/session-logs/2026-12-03.md` 21:25 UTC). |
| M15 | Counted linear stage / counted RREF | B only | `../complete-accounting/counted-linear-stage/zero_dim_la.rs`; `../l1c1-cost/build/overlay_counted.py` | uniq-B (accounting) | Raises descent subtotals ~28% (complete-accounting record); closes null-count gaps #9–#13 for the front. |
| M16 | 128-target frozen protocol + identity gates | B only | `../l1c1-cost/{PROTOCOL.md,runs/RAW.sha256.part*}` | uniq-B (process) | The composition protocol reuses this custody (same public inputs, collect seeds, RAW hashes). |
| M17 | Lanczos rank-check refinements: unfolded column weights, column-scaled basis, impossible-check refusal | B only (`lasmall`, `lacscale`, `rankskip`) | `../lasmall/build/patch_lasmall.py`; `../lacscale/build/patch_lacscale.py`; `../rankskip/build/patch_rankskip.py` | uniq-B | `lasmall`: t0000 rank-check stage 441.59e9 → 104.66e9 (`../lasmall/runs/results.tsv` row 0, cols 13–14). `lacscale`: `R_linear_algebra` 0.9005 [0.9004, 0.9006], α_LA 0.3692 → 0.3673 (96 ladder targets, `docs/session-logs/2026-12-03.md` 22:45 UTC). These are B's answers to the same LA cost M8 attacks in A. |
| M18 | Polynomial division without the cancelled leading product | B only (`divlead`) | `../divlead/build/patch_divlead.py`; `../divlead/PROTOCOL.md` | uniq-B | B: t0000 relations 1,182.9e9 → 1,118.9e9 (0.946, `../divlead/runs/results.tsv` row 0). No A counterpart (A's `rem_monic` path keeps the cancelled-product term). |

## 3. The unique non-overlapping cuts (composition candidates)

Ordered by share of the current 1.612e12 end-to-end composition
(relations 62%, descent 31%, LA 6%):

- **C1 (relations phase): M7 — Stickelberger parity screen + fused
  disc/Legendre squarefreeness.** Port
  `sqfree_and_disc_square` + the `dr ∈ {7, 8}` partition screen +
  `FrobBasis` squaring-built columns into B's line enumeration
  (`jv_sieve.rs` `factor_lazy*` / `lines_for_b_hint` path), behind a flag.
  The screen skips only provably impossible partitions, so it is
  identity-preserving by construction; A's gate was a parity self-test
  (507/507 exact line match over 1,024 planes), B's gates are the lane
  IDENTITY/RANK/PC1/PC0. Attenuation expected: B's chain already cut the
  quartic split (qsplit) and the degree-1/2 Frobenius work (quadtab), so
  part of A's −7.6% relations may be absorbed. Open sub-question: whether
  B's frobsplit already builds the Frobenius matrix by squaring (M5), so
  the port does not double-count.
- **C2 (LA phase, 6%): M8 — W8 AddChain scalar Wiedemann.** Gate first:
  B's relation matrix must keep rows in original sparse ±1/±2 form with
  `|coef| <= 8` (or `l − coef <= 8`) on ≥ 99% of entries, as A's
  `accum_small_coef_mod_l` assumes. If the gate fails, C2 is recorded
  incompatible before any measurement. If it passes, W8 stacks on (or is
  compared against) B's `lasmall`/`lacscale`/`rankskip` LA path. The
  `bwiedemann` F5 negative (block Wiedemann c4 net loss on the nagao
  pipeline, `../bwiedemann/`) is a warning but a different design: block +
  sigma-basis BM vs scalar + AddChain + exact orthogonality.
- **C3 (relations phase, small): M3 — `SharedBFast` base-restricted ρ
  pre-multiplication.** Runs only with C1 (batched) per the protocol.
- **F-acc (accounting fix, mandatory in every arm): the dropped
  `roots_by_incidence` counters.** `jv_sieve.rs:1120` returns
  `(Vec<Option<Vec<u64>>>, u64, u64)`; path A's callers take `.0` and drop
  both u64 counters (`jv_extension_anchored_dlp.rs:1478,2756`,
  `jv_sieve_fast_m9.rs:1902`, and the four sibling `jv_extension_*_dlp.rs`
  callers). The 2026-12-04 audit recorded this: "This preserves paired
  CROSSMUL ratios but keeps absolute costs and exponent fits as lower
  bounds." The composition protocol charges both counters in every arm, so
  C1/C2/C3 comparisons are not lower-bounded on the incidence term.

**Explicitly not ported:** M9 (superseded), M10 (competing, identity risk),
M11/M12 (B's descent supersedes A's), M1/M2/M4/M5/M6/M13/M14/M15/M16/M17
(B's instantiations are frozen and measured; porting A's duplicates would
re-count).

## 4. Constraint compliance for this round (owner goal, 2026-12-06)

- **No rho/BSGS as the algorithm.** Both paths' algorithm arms are the
  graph index calculus on the weak cover; rho appears only as the matched
  reference (negation, batch 1, expected cost — `../rho-fold/`; Karatsuba
  tower pricing `../fqkara/PROTOCOL.md` §1). BSGS appears in neither path.
- **No special curves such as j=1728/0.** The family generator
  (`../fresh-scaling/gen/src/gen.rs:117-124`) rejects singular j, rejects
  `j ∈ F_{p²} ∪ F_{p³}` (`field.rs:214-216 in_subfield: pow(a, p^k) == a`),
  requires order 4·prime (`order_4_prime`) and rejects small embedding
  degrees. Since j=0 and j=1728 lie in F_p ⊂ F_{p²}, both are rejected by
  the `j_in_proper_subfield` filter: the family is generic-j over the prime
  field tower, and no automorphism/GLV shortcut exists in either path's
  sources (the Frobenius used by the cover arithmetic is the standard weak-
  cover machinery, not a special-curve automorphism).
- **Target.** The cube-root endgame is total cost l^(1/3) for this lane
  (`docs/ACTIVE.md` pinned goal). Current phase exponents in l: relations
  0.258 (< 1/3), LA 0.367 (0.323 width-normalized), descent flat. C1 acts
  on the 62% relations phase; C2 on the LA phase whose width-normalized
  exponent is already below 1/3.

## 5. Literature (sources checked)

- **Joux–Vitse, "Cover and decomposition index calculus on elliptic curves
  made practical" (Eurocrypt 2012, ePrint 2011/020)** — the F_{p^6}
  result. The PDF is **not retrievable from this container (HTTP 403 on
  `https://eprint.iacr.org/2011/020.pdf`, tried 2026-12-06)**; the same
  gap is recorded in `../../../joux_vitse_n1_20261015/MODEL.md`
  ("The ePrint and IACR-archive PDFs were not retrievable from this
  container (HTTP 403); the thesis carries both papers' content").
  Recorded [paper] statements from MODEL.md: the practical F_{p^6} result
  is cover-and-decomposition (transfer to a genus-2/3 Jacobian over an
  intermediate field, Nagao decomposition), 132-bit curve in ~3,700 CPU·h
  (thesis ch. 8); the Eurocrypt version reports 149 bits / 110,000 CPU·h.
- **Joux–Vitse, "Elliptic curve discrete logarithm problem over small
  degree extension fields" (J. Cryptology 26 (2013), ePrint 2010/157)** —
  cited as prior art for F4 engineering in `../nagao-nof4/PROTOCOL.md`
  (REDTEAM F6 note). Same 403 retrieval gap; not read directly this round.
- **Vitse PhD thesis (UVSQ 2011)** — the repo's quoted carrier of both
  papers' content (`joux_vitse_n1_20261015/MODEL.md`, "Sources read");
  not re-read this round (the n=5 (n−1)-decomposition study it serves is a
  different JV route from this lane's cover-and-decomposition 2-LP).
- **`../../../../problems/k5-joux-vitse-trial-cost-and-fpk-ecbench.md`** (read via
  `git show`, sparse checkout): the open trial-constant obstruction for the
  (n−1) variant; context only, no bearing on the map's cuts.

**Evidence gap stated:** the primary JV PDFs were not read this round
(retrieval blocked); the literature section therefore rests on the
repository's `[paper]`-labelled records. No novelty claim is made, and no
asymptotic statement from the papers is imported into the map — every
number in §2–§3 is a lab measurement or a recorded repo statement.

**Sources checked (KB).** `kb_status`: ready, revision
`d47bbc4827ae4884b5df841f6110b2f2`, last refresh 2026-11-20 (noted stale
vs the December records). Queries (4): "Stickelberger discriminant parity
screen quartic partition index calculus"; "Wiedemann AddChain sparse ±1 ±2
rows linear algebra discrete logarithm"; "two-large-prime relation graph
weak cover F_p6 genus 3 Nagao descent"; "block Wiedemann net loss negative
nagao pipeline rank check". Accepted hits:
`source:af64afc76b1221d0d06cceea41edfb94` =
`crypto-autoresearcher:knowledge/literature/KN-LIT-a4d0f1.md` (weak
coverings vs Weil descent; Gaudry–Thériault–Thomé–Diem/Nagao Õ(q^{2−2/g}),
Õ(q^{4/3}) at genus 3 — context for the cover's descent cost);
`source:39bc0b13088422a10b69e581ed128e61` =
`crypto-autoresearcher:knowledge/leads/ecdlp/transfer/LEAD-TRF-jv-nagao-genus2-cover-decomp.yaml`
(Nagao decomposition on the JV cover — the lead family this lane grew
from); `source:9d31feb21f4a73c7dd5d362353f7e16e` =
`crypto-autoresearcher:ledger/proposals/IDEA-20260922-b19793.yaml`
(scalar vs block Wiedemann cost note — C2 context). None of the three
changed the map's classifications; they corroborate that the stickelberger
screen and the scalar/block Wiedemann distinction were not recorded as
tried elsewhere in the lab. `hybrid_current=false` (lexical search current,
no semantic index): exact-term queries used.

## 6. What this round does not establish

- No cut is measured. C1/C2/C3 effects are predictions in
  [`PROTOCOL.md`](PROTOCOL.md) §5, to be replaced by the frozen run's
  verdicts.
- The row-structure compatibility of C2 (the W8 gate) is untested; it is
  the protocol's first gate.
- Whether B's frobsplit already builds the Frobenius matrix by squaring
  (M5 sub-question) is unresolved; C1's port must check it before wiring.
- No pcc claim is registered; nothing here is a validated row, a
  leaderboard row, or a ranking against rho.

## 7. Visual record

`report/fig1_lineage_map.svg` (explanatory diagram), `report/fig1_lineage_map.png`
(150 dpi raster of the same geometry), `report/REPORT.pdf` (report +
diagram), all generated deterministically by `report/make_visuals.py`
(stdlib only; this host has no matplotlib/rsvg/imagemagick/pip/node, so
the PNG is produced by the script's own rasterizer — the sibling lanes'
`make_figures.py` matplotlib path cannot run here). All values
`[pcc:unverified]`.
