# Protocol: Round-2 Pure Index Calculus & Next-Gen Point Splitting at Genus 3 (`g = 3`)

- **Campaign ID**: `hecdlp_pure_ic_r2_g3_20261208`
- **Branch / Live Draft PR**: `codex/hecdlp-pure-ic-r2-g3-20261208` (`isogeny-labs/crypto#7417`)
- **Worktree Crate**: `research/hecdlp_pure_ic_r2_g3_20261208/` (100% pure Rust `edition = "2021"`, empty `[dependencies]`)
- **Frozen Round-1 Reference**: `research/hecdlp_point_splitting_g3_20261204/` (PR `#6925`, merged via `crypto#7208..#7314`, kept read-only)

## 1. Mandatory Rules & Scope Constraints

1. **Strictly Pure Index Calculus Only (IC-vs-IC)**: Every solver arm, curve-order routine, factor-base builder, relation harvester, target descent, and linear-algebra engine in `src/` uses pure algebraic Index Calculus or exact Cartier–Manin / Hasse–Witt `L`-polynomial algebra. Zero non-IC group-collision, random-walk, or subgroup-decomposition routines exist anywhere in the crate (enforced by automated `grep` gate).
2. **Strictly General Ordinary Non-Special Curves Only**:
   - Every elliptic quotient / cover check enforces $\Delta(E) \not\equiv 0$, $j(E) \not\equiv 0, 1728 \pmod p$, ordinary trace $t \not\equiv 0 \pmod p$, non-anomalous $\#E \neq p$, and embedding degree $k > 12$ via `validate_elliptic_non_special`.
   - Every genus-3 hyperelliptic curve $C_3/\mathbb{F}_p: y^2 = f_7(x)$ is generated via `Genus3Curve::new_general_ordinary` requiring: (i) squarefree monic septic ($\Delta(f_7) \not\equiv 0 \pmod p$); (ii) asymmetric depressed septic rejecting isotrivial cyclic $y^2 = x^7 + a$, $y^2 = x^7 + ax$, and extra-involution odd-only/sparse families ($\operatorname{Aut}(C_3) = \{\pm 1\}$); (iii) full Cartier–Manin / Hasse–Witt $p$-rank $3$ ($\det W \not\equiv 0 \pmod p$); and (iv) prime subgroup order $r \mid \#J(C_3)(\mathbb{F}_p)$ satisfying $\#J \neq p^3$, $r \neq p$, $r^2 \nmid \#J$, and $p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$.
   - Every genus-3 non-hyperelliptic smooth plane quartic $Q(X,Y,Z) = 0$ in $\mathbb{P}^2(\mathbb{F}_p)$ is validated via `PlaneQuartic::new_general_smooth` requiring smoothness over all $\mathbb{F}_p$-points ($\nabla Q \neq (0,0,0)$), Hasse–Weil sanity $|N_1 - (p+1)| \le 6\sqrt{p}$, and non-special asymmetry ($\ge 11$ nonzero monomials with odd-$X$ and odd-$Y$ terms, rejecting Fermat, Klein, and bielliptic quartics).
3. **Coordinate-Only Interface**: `solve(curve, d1, d2, r_or_none, seed, method)` accepts ONLY public curve parameters and reduced Mumford coordinates `(d1, d2)` (plus optional subgroup order `r_or_none`, which is `None` for Lead R2-L4b). Solvers never receive the planted witness scalar and independently check $[ \hat d ] D_1 = D_2$ on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ before setting `verified = true` [pcc:unverified].

## 2. Exact Cold-Stage Cost Model

Every finite-field operation across all cold stages (`setup_ops`, `walk_ops`, `split_ops`, `ind_ops`, `la_ops`, `verify_ops`) is counted deterministically in `OpCount { fmul, fsqr, fadd, finv }`:
- **Primary metric**: $\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10\cdot\mathrm{finv}$ (`w_inv = 10`).
- **Sensitivity metrics**: addition-weighted $\mathrm{FPM}_{\mathrm{add}} = \mathrm{FPM} + 0.15\cdot\mathrm{fadd}$ and high-inversion $\mathrm{FPM}_{w=30} = \mathrm{fmul} + \mathrm{fsqr} + 30\cdot\mathrm{finv}$.
- All factor-base construction, quadratic-residue tables, split-even transforms, Bernstein subproduct trees $P_{\mathcal{B}}(x)$, target-descent steps, 2-core contractions, CRT Wiedemann Krylov sequences, and final scalar-multiplication checks are included in `total_ops`.

## 3. Experimental Arms & Sub-Campaigns

1. **Primary IC-vs-IC Ladder** (`p in {127, 257, 521, 1031, 2053}`, 4 paired general ordinary instances per rung, `c_base = 1.0`, $|\mathcal{B}| = \lceil p^{2/3}\rceil = o(r^{1/2})$):
   - *Frozen Round-1 Pure-IC Baselines*: `Frozen-R1-Cantor-2LP`, `Frozen-R1-ZeroCZ-BatchWalk` ($W=32$), `Frozen-R1-OddPencilSieve` (Nagao quartic pencil + `SpanningTreeGttd`).
   - *Round-2 Leads*: `R2-L1-SplitEvenPadeSieve`, `R2-L1-PadeDeg3Norm`, `R2-L2-RemTree-M64`, `R2-L3-GrayCodeSieve` (all paired with `Bounded2Core { d_cap: 3 }`).
2. **R2-L2 Batch-Size Crossover Sweep** (`p in {257, 521, 1031}`, $M \in \{16, 32, 64, 128\}$): measures cold $P_{\mathcal{B}}$ setup FPM, `FPM/cand`, `FPM/rel`, and total FPM for Bernstein remainder-tree batch smoothness versus Zero-CZ and algebraic sieves.
3. **R2-L3b Plane-Quartic Diem `2LP` Crossover** (`p in {127, 257, 521, 1031, 2053}`, 4 smooth asymmetric quartics per rung, $|\mathcal{B}| = \lceil 2.6\sqrt{p}\rceil$): measures $O(|\mathcal{B}|\log p)$ univariate setup, batched secant-line splitting with exact collinearity and curve-membership assertions, and `SpanningTreeGttd` Wiedemann LA mod $r_{\mathrm{LA}} = 10^9 + 7$, compared head-to-head against hyperelliptic `R2-L3-GrayCodeSieve` and `R2-L1-SplitEvenPadeSieve`.
4. **R2-L4a Bounded-Degree `D_cap` 2-Core Contraction Pareto Sweep** (`p in {257, 521, 1031, 2053}`): holds `R2-L3-GrayCodeSieve` relations fixed and sweeps `SpanningTreeGttd`, `Implicit2Core`, and `Bounded2Core` for $D_{\mathrm{cap}} \in \{2, 3, 4\}$.
5. **R2-L4b Order-Free Multi-Prime CRT HECDLP** (`p in {127, 257, 521}`, `c_base = 0.8`, `r_or_none = None`): recovers exact $\operatorname{ord}(D_1)$ purely from integer homogeneous relation lattices via 60-bit CRT bilinear coordinate sparse Wiedemann (with zero-cost $L < n$ Berlekamp–Massey singularity rejection) and Wang rational reconstruction, then solves mod $r$ and checks $[\hat d]D_1 = D_2$ [pcc:unverified].
6. **Mandatory Controls**: 11 programmatic curve-eligibility rejections, A/A paired-seed identity ratio, 4 negative controls (off-curve target, identity generator, missing order on non-order-free arm, invalid subgroup order), and bitwise deterministic replay.

## 4. Prior Art & KB Receipts

- `source:2d3669196affd19d5c651097061df1a6` (Isogenies and Discrete Logarithms in Genus 3)
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry–Diem factor bases and plane-quartic genus-3 index calculus)
- `source:7941c3f458dce0001ddcd14423fa8e84` (Hyperelliptic curve index calculus with endomorphisms / contrasted with strictly general $\operatorname{Aut} = \{\pm 1\}$)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree polynomial sieving)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Lab prior art: Round-1 merged PRs `crypto#7208..#7314` (genus-3 PR `#6925` in `research/hecdlp_point_splitting_g3_20261204/`), `workspace:docs/notes/hyperelliptic-ic-20261122/README.md`, `workspace:docs/ic-thesaurus/transfers-covers.md` (open L03).
