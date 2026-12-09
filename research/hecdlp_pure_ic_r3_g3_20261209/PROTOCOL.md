# Protocol: Round-3 Pure Index Calculus Frontier at Genus 3 (`g = 3`)

- **Campaign ID**: `hecdlp_pure_ic_r3_g3_20261209`
- **Branch / Live Draft PR**: `codex/hecdlp-pure-ic-r3-g3-20261209` (`isogeny-labs/crypto#7587`)
- **Worktree Crate**: `research/hecdlp_pure_ic_r3_g3_20261209/` (100% zero-dependency pure Rust `edition = "2021"`, empty `[dependencies]`)
- **Frozen Round-2 Reference**: `research/hecdlp_pure_ic_r2_g3_20261208/` (PR `#7417`, merged via `crypto#7436..#7443` + `workspace#481`, kept strictly read-only)

## 1. Mandatory Rules & Scope Constraints

1. **Strictly Pure Index Calculus Only (IC-vs-IC)**: Every solver, curve-order routine, factor-base builder, polynomial remainder tree, algebraic pencil sieve, and linear-algebra engine in `src/` is pure algebraic Index Calculus or exact Cartier–Manin / Hasse–Witt $L$-polynomial algebra. Zero non-IC group-collision, random-walk, or subgroup-decomposition routines exist anywhere in the crate (enforced by automated `grep` gate).
2. **Strictly General Ordinary Non-Special Curves Only**:
   - Elliptic guards (`validate_elliptic_non_special`): $\Delta(E) \not\equiv 0$, $j(E) \not\equiv 0, 1728 \pmod p$, ordinary trace $t \not\equiv 0 \pmod p$, non-anomalous $\#E \neq p$, embedding degree $k > 12$.
   - Genus-3 hyperelliptic curves (`Genus3Curve::new_general_ordinary`): squarefree monic septic $y^2 = f_7(x)$, asymmetric depressed form rejecting isotrivial $y^2 = x^7 + a$, $y^2 = x^7 + ax$, and extra-involution families ($\operatorname{Aut}(C_3) = \{\pm 1\}$), full Cartier–Manin $p$-rank $3$ ($\det W \not\equiv 0 \pmod p$), and prime subgroup order $r \mid \#J(C_3)(\mathbb{F}_p)$ with $\#J \neq p^3$, $r \neq p$, $r^2 \nmid \#J$, $k > 12$, and $|\mathcal{B}| < 0.5\sqrt{r}$.
   - Genus-3 smooth plane quartics (`PlaneQuartic::new_general_smooth`): smooth over all $\mathbb{P}^2(\mathbb{F}_p)$ ($\nabla Q \neq 0$), Hasse–Weil sanity $|N_1 - (p+1)| \le 6\sqrt{p}$, and $\ge 11$ nonzero monomials with odd-$X$ and odd-$Y$ terms (rejecting Fermat, Klein, and bielliptic quartics).
3. **Coordinate-Only Interface & Deterministic Timestamp-Free Receipts**: `solve(curve, d1, d2, r_or_none, seed, method)` and `solve_order_free_multi_target(curve, d1, targets, seed, c_base)` take ONLY public curve parameters and Mumford divisor coordinates (zero secret scalar leakage) and check $[\hat d] D_1 = D_2$ on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ [pcc:unverified]. The campaign runner `r3_g3_campaign` supports `--out <path>` and emits strictly deterministic timestamp-free JSON.

## 2. Honest Cold-Stage Cost Model (Including Auxiliary-Prime NTT Ops)

All cold stages (`setup_ops`, `walk_ops`, `split_ops`, `ind_ops`, `la_ops`, `verify_ops`) are counted in `OpCount { fmul, fsqr, fadd, finv }`:
- **Primary metric**: $\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10\cdot\mathrm{finv}$.
- **Sensitivity metrics**: $\mathrm{FPM}_{\mathrm{add}} = \mathrm{FPM} + 0.15\cdot\mathrm{fadd}$ and $\mathrm{FPM}_{w=30} = \mathrm{fmul} + \mathrm{fsqr} + 30\cdot\mathrm{finv}$.
- **Honest NTT Accounting**: In `src/ntt.rs`, every auxiliary-prime ($P_1 = 998244353$, $P_2 = 1004535809$, and $P_3 = 469762049$ when needed) butterfly multiply, twiddle-table multiply, pointwise multiply, inverse-length scale, and CRT multiply is charged as `1 fmul`, and every butterfly add/sub as `1 fadd`.

## 3. Experimental Arms & Sub-Campaigns

1. **Primary Hyperelliptic IC-vs-IC Ladder** (`p in {127, 257, 521, 1031, 2053}`, 4 paired general ordinary instances per rung, `c_base = 1.0`):
   - *Frozen Round-2 Baselines*: `Frozen-R2-ZeroCZ-BatchWalk`, `Frozen-R2-SplitEvenPade-D3`, `Frozen-R2-OddGrayCodeSieve-D3`, `Frozen-R2-OddGrayCodeSieve-GTTD`.
   - *Round-3 Leads*: `R3-L1-NTT-RemTree-M64-D3`, `R3-L2a-SplitEvenGraySieve-D3`, `R3-L2a-SplitEvenGraySieve-GTTD`, `R3-L2b-SplitEvenGrayPadeDeg3-D3`, `R3-L4a-BlockWiedemann-b4-D3`, `R3-L4a-BlockWiedemann-b4-GTTD`.
2. **R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover Sweep**: `(p, |FB|) in {(1031, 128), (2053, 256), (4099, 512), (16381, 1024)}`, batch sizes $M \in \{16, 64, 256, 512\}$, checking `100%` classification parity (`0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, `Reject`) and comparing `FPM/cand` against `Frozen-R2-Schoolbook/Karatsuba-RemTree` and `Frozen-R2-ZeroCZ`.
3. **R3-L3 Pointed-Line Plane-Quartic Pencil Sieve Benchmark** (`p in {127, 257, 521, 1031, 2053}`, 4 smooth asymmetric plane quartics per rung, $|\mathcal{B}| = \lceil 2.6\sqrt{p}\rceil$, `SpanningTreeGttd` LA mod $10^9 + 7$): compares `R3-L3a-PointedLine-PencilSieve` and `R3-L3b-PointedLine-FiniteDiffDeg3` strictly apples-to-apples against `Frozen-R2-PlaneQuartic-Diem2LP`. **Completion-mode disclosure**: matching merged Round 2 (`PR #7417`), all three plane-quartic arms verify exact curve membership and 4-point collinearity for every harvested line section and then solve a linear system on the resulting sparsity pattern using a planted random assignment mod $1{,}000{,}000{,}007$ (`finalize_plane_quartic_la`); they do **not** implement $\operatorname{Jac}(Q_4)$ group-law arithmetic, target descent, or a $[\hat d] D_1 = D_2$ divisor check, so end-to-end DLP cost comparisons against the hyperelliptic arms remain outside this benchmark's completion condition.
4. **R3-L4b Order-Free Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent** (`p in {127, 257, 521}`, 3 seeds/rung, `c_base = 0.8`, `r_or_none = None`): recovers exact $\operatorname{ord}(D_1)$ via 60-bit CRT Wiedemann, runs `b = 4` Block Wiedemann ONCE to recover the complete FB + LP discrete-log table, and descends $K \in \{1, 4, 16\}$ coordinate-only targets with zero additional LA [pcc:unverified].
5. **Mandatory Controls**: 11 programmatic curve-eligibility rejections, independent-seed paired A/A control across 4 `p = 257` instances (distinct seed groups A vs B on randomized walk + Wiedemann), 4 negative controls, and separate identical-seed bitwise deterministic replay (both `solve(...)` and `--out` CLI JSON replay).

## 4. Prior Art & KB Receipts

- KB receipts: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Lab prior art: Round-1 PR `#6925` (`crypto#7208..#7314`, `research/hecdlp_point_splitting_g3_20261204/`), Round-2 PR `#7417` (`crypto#7436..#7443`, `workspace#481`, `research/hecdlp_pure_ic_r2_g3_20261208/`), `workspace:docs/notes/hyperelliptic-ic-20261122/README.md`, `workspace:docs/ic-thesaurus/transfers-covers.md`.
