# Round-4 Pure-IC Genus-4 (`g = 4`) Point-Splitting & HECDLP (`hecdlp_pure_ic_r4_g4_20261210`)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) implementing and benchmarking four Round-4 Pure Index Calculus (IC) algorithmic leads head-to-head against frozen Round-1 (`PR #6926`), Round-2 (`PR #7418`), and Round-3 (`PR #7588`) Pure-IC baselines on strictly general, asymmetric, ordinary, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ and irreducible 2-nodal Recillas-Smith plane quintics $D'_4 \subset \mathbb{P}^2$ over prime fields $\mathbb{F}_p$. [pcc:unverified]

## 1. Mathematical Regime & Programmatic Gates

- **Strictly Ordinary Non-Special Asymmetric Curves (`j != 0, 1728`, `Aut = {+-1}`)**: Every hyperelliptic test curve $C_4 : y^2 = f_9(x)$ is programmatically validated by `Curve4::new_general_ordinary` (`src/curve.rs`) to be monic squarefree of degree $9$ with $\ge 4$ nonzero interior coefficients of mixed parity (rejecting isotrivial $x^9 + a$, semi-isotrivial $x^9 + a x + b$, shifted depressed isotrivial $(x - s)^9 + a(x - s) + b$, and odd-symmetric $x \mapsto -x$ families) and full Hasse-Witt / Cartier-Manin $4 \times 4$ matrix rank $4$ ($\det M_p \not\equiv 0 \pmod p$). Every Recillas-Smith trigonal-tetragonal $\Phi_4$ cover cubic $h(x) = x^3 + a x + b$ asserts $a \neq 0$, $b \neq 0$, $4a^3 + 27b^2 \not\equiv 0 \pmod p$, and $j(E_h) \notin \{0, 1728\}$. Every prime subgroup challenge $r \mid \#\operatorname{Jac}(C_4)(\mathbb{F}_p)$ asserts $\#\operatorname{Jac}(C_4)(\mathbb{F}_p) \neq p^4$, $r \neq p$, MOV embedding degree $k > 12$ ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$), and $|\mathcal{B}| / \sqrt{r} < 0.50$ (`[0.000058, 0.123063]` across all campaign solves). [pcc:unverified]
- **100% Pure Index Calculus & Zero Group Walks (`0 JOPS`)**: Zero non-index-calculus collision, walk-table, or subgroup-decomposition methods exist anywhere in this crate, and zero random or sequential Jacobian group walks occur in relation harvesting or target descent (`relation_ops.jops == 0` and `descent_ops.jops == 0` enforced programmatically across all solvers). Every $\mathbb{F}_p$ multiplication and every auxiliary 2-prime / 3-prime NTT butterfly, pointwise, Newton-reciprocal, and Garner CRT multiplication is charged honestly at `1 mul = 1 fmul` under `FPM = fmul + fsqr + 10 * finv`. [pcc:unverified]

## 2. Prior-Art Anchors & KB Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Enge-Gaudry / Diem factor-base smoothness, double-large-prime (`2LP`) cycle graphs, and $\mathbb{Z}$-lattice index relations on hyperelliptic and plane curves.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus with endomorphisms (justifying the strict exclusion of cyclic automorphisms from Round 1 `PR #6926` to isolate general asymmetric ordinary scaling).
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao polynomial-decomposition fall-degree bounds and low-degree residual pencils.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincaré complete reducibility and abelian-variety cover embedding floors.
- `source:2d3669196affd19d5c651097061df1a6`: Genus-3/4 Recillas-Smith trigonal-tetragonal $(2^g)$-correspondences onto low-degree singular plane models ($d(4) = 5$ 2-nodal plane quintics $D'_4$).
- Prior Lab Rounds: Round 1 `PR #6926` (`research/hecdlp_point_splitting_g4_20261204/`), Round 2 `PR #7418` (`research/hecdlp_pure_ic_r2_g4_20261208/`), and Frozen Round 3 `PR #7588` (`research/hecdlp_pure_ic_r3_g4_20261209/`).

## 3. Crate Architecture & Four Round-4 Leads

- `src/field.rs`, `src/poly.rs`, `src/curve.rs`, `src/order.rs`: Prime-field arithmetic, zero-`fmul` binary quadratic-reciprocity `jacobi_symbol_u64`, exact `U256` delayed modular accumulator (`add_mul_u128` + `rem_mod_r`), degree-capped `Poly` (`POLY_CAP = 32`) & dynamic `PolyVec`, Cantor-Mumford $\operatorname{Jac}(C_4)$ verifier, Cartier-Manin rank-4 verifier, and exact Newton-Girard $L(T) \in \mathbb{Z}[T]$ Jacobian order computation.
- **Lead R4-L1 (`src/pellet_ntt_tree.rs`)**:
  - `R4-L1a`: Division-free (`0 finv`) subresultant `disc(u)` + `0 fmul` integer Jacobi `(disc(u) | p) == +1` Pellet-Stickelberger prefilter (`46.48%..51.37%` early rejection) + precomputed fixed-$p$ addition-chain $x^p \bmod u$ + Montgomery `batch_inv` (`2.980x..2.997x` speedup at $\deg = 2$ with `1` total `finv`, `1.650x..1.828x` at $\deg = 3$, `1.592x..1.736x` at $\deg = 4$; `9,216/9,216` parity). [pcc:unverified]
  - `R4-L1b`: Scaled 2-prime & 3-prime NTT (`[998244353, 1004535809, 469762049]`) with Harvey half-length (`2s`) cyclic wrap-around Newton reciprocal + sibling-shared parent-NTT top-down remainder tree across $|\mathcal{B}| \in \{1024, 2048, 4096\}$ and $M \in \{256, 512, 1024\}$, beating `Frozen-R3-NTT-RemTree` across `10/10` cells (`1.171x..1.307x`) and `Frozen-R2-Schoolbook-RemTree` across `10/10` cells (`1.685x..3.710x`, `10,240/10,240` 4-way parity). [pcc:unverified]
- **Lead R4-L2 (`src/phi4_cremona_conic.rs`)**: Projective-triangle standardization $M_a = [N_1 \mid N_2 \mid P_a] \in \operatorname{GL}_3(\mathbb{F}_p)$ + zero-multiplication Cremona quadratic monomial permutation $\mathcal{C}_a$ reducing 2-node + 4-anchor conic intersections on $D'_4$ down to the **degree-2 quadratic floor** (`deg 5 -> 3 -> 2`, `44.99%..52.27%` split yield = `2.79x..3.29x` over single-node `deg 3` and `53.98x..62.73x` over `1/120`), paired with Zero-Walk (`0 JOPS`) hyperelliptically-conjugated Recillas `(2^4)` pushforward descent (`1.406x..2.114x` end-to-end speedup over `Frozen-R3-Phi4-Single-Node-IC` across `p in {257, 509, 1031}`; honest `0.685x..0.712x` sub-crossover at `p in {131, 181}`). [pcc:unverified]
- **Lead R4-L3 (`src/bi_gray_sieve.rs`, `src/sge.rs`)**: 2D Bi-Gray Split-Even ($Y^2 = F_{10}(X)$) Padé Sieve (`0 fmul, 0 finv, 2 fadd`/FB point along 3-bit Gray sign cubes $\times$ rank-1 shift-norm lines, cutting harvest FPM across `5/5` rungs and up to `1.597x` at `p = 509`), Exact Reverse-Backsubstituted Markowitz SGE over $\mathbb{Z}/r\mathbb{Z}$ (`20.00%..52.86%` active column reduction on identical `D_cap = 0` matrices with `100%` FB & LP log recovery), and Exact Unimodular `pivot in {+-1}` Markowitz SGE over $\mathbb{Z}$ (`unimodular_sge_int`, up to `73.23%` integer lattice column shrink at `p = 1031`). [pcc:unverified]
- **Lead R4-L4 (`src/block_wiedemann_b8.rs`, `src/odd_sieve_zerowalk.rs`, `src/solvers.rs`)**: CSR Row-Wise `U256` Delayed-Reduction adaptive `b = 8` (`b = 4` for $N_{\text{core}} < 64$) Block Wiedemann (`16x16` Beckermann-Labahn Matrix Berlekamp-Massey, cutting identical-matrix `SpMV` passes `1.242x..3.913x` and LA FPM `1.575x..2.638x` vs `Frozen-R3-BW4` across `5/5` primes), Zero-Walk (`0 JOPS`) 2-Level Riemann-Roch (`L(5\infty)` / `L(6\infty)`) & `1LP` Tree Target Descent, and Unimodular-SGE Order-Free (`r = None`) Multi-Target $K \in \{1, 4, 16, 32\}$ (`265/265` verified targets up to `41`-bit prime $r$ at `p = 1031`, `13.97x..35.83x` per-target amortization at `K = 32`, `1,806,274.38 FPM/target` at `p = 1031`). [pcc:unverified]

## 4. Reproducible Build, Test, & Campaign Commands

From worktree root `/Volumes/SSD990/hecdlp-g4`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g4 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path research/hecdlp_pure_ic_r4_g4_20261210/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g4 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo clippy \
  --manifest-path research/hecdlp_pure_ic_r4_g4_20261210/Cargo.toml \
  --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g4 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path research/hecdlp_pure_ic_r4_g4_20261210/Cargo.toml \
  --bin r4_g4_campaign --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

See [PROTOCOL.md](PROTOCOL.md) for the experimental protocol, [RESULTS.md](RESULTS.md) for the complete Track 1..5 numerical tables, and [receipts/r4_genus4_campaign.json](receipts/r4_genus4_campaign.json) for the machine-verified JSON receipt (`450/450` disjoint coordinate-only DLP solves + `29` non-DLP benchmark runs, `0`-byte `--out` replay diff). [pcc:unverified]
