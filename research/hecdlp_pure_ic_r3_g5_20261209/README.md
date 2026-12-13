# Genus-5 (`g = 5`) Pure Index Calculus — Round 3 (`hecdlp_pure_ic_r3_g5_20261209`)

Zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) research crate implementing and benchmarking four Round-3 Pure Index Calculus leads for Genus-5 (`g = 5`) hyperelliptic curves $C_5 : y^2 = f_{11}(x)$ and their $\Phi_5$ 5-nodal plane-sextic models $D'_5 \subset \mathbb{P}^2$ over prime fields $\mathbb{F}_p$, strictly on ordinary non-special curves ($\operatorname{Aut}(C_5) = \{\pm 1\}$, Cartier-Manin / Hasse-Witt rank `5`, $j(h) \ne 0, 1728$, non-anomalous, high embedding degree $k > 12$, $|\mathcal{B}| < 0.5\sqrt{r}$) and strictly IC-vs-IC against frozen Round-2 Pure-IC champions (`PR #7419`).

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / Diem factor bases and index calculus in small-genus curves
- `source:7941c3f458dce0001ddcd14423fa8e84` — hyperelliptic index calculus with endomorphisms
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao fall degree and algebraic point decomposition
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare embedding floor
- Lab predecessors: Round 1 (`PR #6927`, `crypto#7208..#7314`, `workspace#472`) and Round 2 (`PR #7419`, `crypto#7436..#7443`, `workspace#481`, frozen read-only `research/hecdlp_pure_ic_r2_g5_20261208/`).

## Module Layout

| File | Role |
| :--- | :--- |
| `src/field.rs` | `OpCounter` ($\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10 \cdot \mathrm{finv}$), `SplitMix64`, $\mathbb{F}_p$ arithmetic + Montgomery batch inversion, $\mathbb{Z}/r\mathbb{Z}$ (`u128`), `BigUint`/`BigInt`, Wang rational reconstruction |
| `src/poly.rs` | Fixed-capacity `Poly`, `ModU`, `BigPoly` (Karatsuba + Newton reciprocal), Mumford interpolation, Cantor-Zassenhaus, quadratic splitting |
| `src/curve.rs` | `HyperCurve5`, Cantor Jacobian arithmetic (`add`, `double`, `scalar_mul`), Cartier-Manin / Hasse-Witt matrix, `assert_ordinary_nonspecial_curve`, `assert_nonspecial_elliptic_or_cubic` |
| `src/kedlaya.rs` | Pure-algebraic Kedlaya $p$-adic cohomology exact `#J(C_5)(F_p)` order counter with 192-bit CIOS Montgomery arithmetic |
| `src/ntt_remtree.rs` | **Lead R3-L1**: 2-prime NTT ($P_1 = 998{,}244{,}353$, $P_2 = 1{,}004{,}535{,}809$, CRT $\bmod p$) + Newton-reciprocal `div_rem_ntt` subproduct & remainder tree (`O(M \log^2 M)`), honest auxiliary-prime `fmul` charging |
| `src/even_pade.rs` | **Lead R3-L2**: Split even-model ($Y^2 = F_{12}(X)$) Padé degree-$\le 5$ residual extraction + `FusedEvenGray4` 4-point Gray-code Lagrange-residue stepper (`1 fadd, 0 fmul, 0 finv` per sign flip) |
| `src/phi5_nodal.rs` | **Lead R3-L3**: Certified ordinary non-special $\Phi_5$ 5-nodal plane-sextic builder (`d(5)=6, rank_5=21, rank_6=27, j(h) != 0, 1728`), rational ordinary node locator (gradient + Hessian), node-anchored `deg 6 -> deg 4` line pencils, 4-node conic pencils, Cremona 3-node conic charts, pointed-line `0LP/1LP/2LP` sieve, and $\Phi_5 + \Pi_5$ pushforward |
| `src/block_wiedemann.rs` | **Lead R3-L4**: Deterministic `D_cap` 2-core graph contraction, Frozen-R2 scalar Wiedemann (`b = 1`), Block Wiedemann (`b = 4`, Beckermann-Labahn right $\sigma$-basis over $\mathbb{F}_r^{4 \times 4}[z]$ + Horner Pass-2), and Order-Free (`r = None`) multi-prime CRT order recovery |
| `src/solvers.rs` | Coordinate-only `solve`, `compare_scalar_vs_block4_on_same_matrix`, and `solve_order_free_multi_target_r3` (`K in {1, 4, 16}`) |
| `src/bin/r3_g5_campaign.rs` | Deterministic 6-suite benchmark binary (`--out <path>`, timestamp-free JSON) |

## Headline Outcomes (`receipts/r3_genus5_campaign.json`)

- **Lead R3-L2 (`R3-L2-FusedEvenGray-IC`)**: Sets a new genus-5 total-FPM record at `p = 73` (`2,116,491`), `p = 509` (`6,840,070`), and `p = 733` (`13,602,965` vs `Frozen-R2-GrayCodeSieve-IC` `13,775,818` and `Frozen-R2-SplitEvenPade-IC` `14,610,224`), reducing relation FPM `4.10x..5.45x` vs `Frozen-R2-SplitEvenPade-IC` while harvesting exact `t == 0` degree-`<= 5` Padé relations (`2.6..7.8`/solve) alongside degree-6 residuals (`115/115` Suite-1 solves verified on `Jac(C_5)`). [pcc:unverified]
- **Lead R3-L3 (`R3-L3-Phi5-NodalPencil`)**: Shatters the `p < 720` straight-line threshold on strictly ordinary non-special $\Phi_5$ 5-nodal plane sextics (`j(h) != 0, 1728`, `HW_rank = 5`), solving `3/3` coordinate-only HECDLP instances at `p = 509` (`62` node-anchored `deg 4` + `165` Cremona 3-node conics + `382` lines = `609` relations vs `Frozen-R2-Phi5-PlaneSextic` starving `0/3`), beating `Frozen-R2-Phi5-PlaneSextic` at `p = 733` (`1.03x`) and `p = 997` (`1.04x`, `72.13M` vs `74.70M` FPM) and narrowing the ratio vs hyperelliptic `R3-L4-BlockWiedemann4-IC` to `3.05x` at `p = 997` (`12/12` `R3-L3` solves verified on `Jac(C_5)`). [pcc:unverified]
- **Lead R3-L4 (`b = 4` Block Wiedemann + Order-Free Multi-Target `K in {1, 4, 16}`)**: Cuts sequential `SpMV` passes `3.33x..3.86x` on identical `D_cap = 3` matrices across `p in {131, 257, 509, 733}` (`1,123.0 -> 290.7` passes at `p = 733`, approaching the `4.00x` ceiling at only `5.7%` LA FPM overhead via Horner Pass-2); Order-Free (`r = None`) multi-target descent recovers exact prime `r` and verifies `126/126` targets across `p in {73, 131, 257}` (`8..12` CRT primes), achieving `3.10x..5.54x` amortization at `K = 16` (`1,274,068.5 FPM/target` at `p = 257`, `2.53x` below known-order single-target `R3-L2`). [pcc:unverified]
- **Lead R3-L1 (`R3-L1-NTT-RemainderTree`)**: Verifies `100%` classification parity across `4,240/4,240` candidates (`p in {257..1277}`, `|B| in {106..565}`, `M in {16..512}`); direct 2-prime NTT crosses Schoolbook multiply at `deg = 128` (`1.01x`, reaching `11.61x` at `deg = 2048`), crosses Karatsuba multiply at `deg = 1024` (`1.12x`, `1.56x` at `deg = 2048`), and crosses both Schoolbook (`1.34x`) and Karatsuba (`1.09x`) on Newton `div_rem` at `deg = 2048`; in remainder-tree batching it beats Schoolbook `2.11x` at `(p=257, M=512)` while single-prime Karatsuba and per-candidate `SingleGCD` remain faster at `|B| <= 565`. [pcc:unverified]

## Reproduction Commands

```bash
cd research/hecdlp_pure_ic_r3_g5_20261209
cargo test --release --target-dir /Volumes/SSD990/cargo-target-r3-g5 --jobs 2
cargo clippy --all-targets --target-dir /Volumes/SSD990/cargo-target-r3-g5 --jobs 2 -- -D warnings
rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
cargo run --release --bin r3_g5_campaign --target-dir /Volumes/SSD990/cargo-target-r3-g5 --jobs 2 -- --out receipts/r3_genus5_campaign.json
```

See [PROTOCOL.md](PROTOCOL.md) for the experimental protocol and [RESULTS.md](RESULTS.md) for complete tables and analysis.
