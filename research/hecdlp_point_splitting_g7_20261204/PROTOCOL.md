# Genus-7 (`g = 7`) Point Splitting & Hyperelliptic Curve Index Calculus Protocol

## 1. Objective & Scientific Scope

This crate (`research/hecdlp_point_splitting_g7_20261204/`) implements and benchmarks four genus-7 (`g = 7`) hyperelliptic curve index calculus (HECDLP) point-splitting, relation-harvesting, linear-algebra, and target-descent leads in 100% pure Rust (`edition = "2021"`, zero external crate dependencies) against frozen genus-7 baselines over prime fields `F_p` [pcc:unverified].

Prior laboratory baselines (`crypto:src/cryptanalysis/genus_ladder.rs`) stopped at `g = 5` because random degree-1 Mumford divisor splitting decays factorially as `1 / g!`; at `g = 7` this collapses to `1 / 7! = 1 / 5040 = 0.01984%` [pcc:unverified]. The earlier higher-genus exploration (`workspace:docs/notes/higher-genus-20261121/README.md`) ran `g = 7` only at `p = 73` using a dense Enge-Gaudry `B = 2` factor base of `2,836` places and dense elimination, without an irreducible-quadratic large-prime graph, function-pencil sieve, or sparse Wiedemann elimination [pcc:unverified]. The geometric embedding reference (`workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`) documents the plane septic `Phi_7` degree floor `d(7) = 7` [pcc:unverified].

### Cited Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / Diem factor-base and double-large-prime index calculus bounds.
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with non-trivial curve automorphisms and endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao fall-degree / function-pencil sieving and degree-drop relations.
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor.

## 2. Curve Models & Exact Jacobian Cardinality

Every curve is a smooth imaginary genus-7 hyperelliptic curve `C_7 : y^2 = f(x)` over odd prime `F_p` with `f(x)` monic squarefree of degree `2g + 1 = 15`:

1. **Kummer Ladder (`y^2 = x^{15} + a` over `p == 1 (mod 30)`)**: Six canonical rung primes `p in {31, 61, 151, 181, 211, 271}`. Exact Jacobian cardinality `#J(C_{7,a})(F_p) = L_3(1) * L_5(1) * L_{15}(1)` is computed in `u128` and `U256` via exact `Z[zeta_15] = Z[Z]/(Phi_15(Z))` Jacobi sums (`Phi_15(Z) = Z^8 - Z^7 + Z^5 - Z^4 + Z^3 - Z + 1`) with Frobenius eigenvalues `alpha_j = -chi_2(a) chi_15^j(-a) J(chi_15^j, chi_2)` (`j = 1..14`). Each rung selects the first `a in 1..p` with rich degree-1 factor base `|FB_1| >= max(15, (p - 1)/2)` and a primitive Prym prime subgroup `r | L_{15}(1)` satisfying `gcd(r, #J / r) == 1` so `Jac(C_7)(F_p)[r]` is strictly cyclic of prime order `r` and virtual logarithms modulo `r` are canonical and `zeta_15`-equivariant.
2. **General Dense Curves (`y^2 = f_{15}(x)`)**: Both dense 16-coefficient shifted curves `y^2 = (x + 5)^{15} + a` (with `kummer_a = None`, exercising 100% general polynomial and Cantor code paths at `p in {31, 61}`) and truly non-isotrivial curves over `F_5` counted via Newton-Girard extension-field Zeta traces (`#C_7(F_{5^k})`, `k = 1..7`).

## 3. Coordinate-Only Contract & Operation Accounting

- **Strict coordinate-only interface**: `solve(method, curve, d1, d2, r, seed)` receives ONLY public curve parameters, Mumford coordinates `(d1, d2)`, prime subgroup order `r`, and deterministic PRNG `seed` — never the planted scalar `d`.
- **Mandatory independent verification**: Before returning `solved = true`, `solve` evaluates `[d_hat] d1 == d2` on `Jac(C_7)(F_p)` and charges the full scalar multiplication to `verify` [pcc:unverified].
- **Honest cold stage-by-stage cost ledger**: Every field multiplication (`fmul`), squaring (`fsqr`), addition/subtraction/negation and sieve bucket update (`fadd`), field inversion (`finv`), and Cantor addition/doubling (`cantor_adds`, `cantor_dbls`) across `setup`, `relation`, `linalg`, `descent`, and `verify` — including ALL failed candidates, prefilters, root extractions, 2-core reductions, Wiedemann iterations, and retries — is charged to `FPM = fmul + fsqr + 10 * finv`.

## 4. Arms & Leads Benchmarked

1. **`Baseline-Rho-Neg`** & **`Baseline-Rho-Auto30`**: Cycle-free negation-map and 30-element `+-zeta_15` orbit distinguished-point Pollard rho on the exact same order-`r` target `(d1, d2)`, paired with the exact analytical generic prime-order genus-7 Jacobian reference `sqrt(pi * #J(C_7)(F_p) / 4) * FPM_per_Cantor_add` (`O(p^{3.5})`).
2. **`Baseline-IC-Deg1`**: Random Cantor walk (`1/5040` yield) + inversion-free Pellet discriminant parity prefilter + `x^p mod u` + Cantor-Zassenhaus + Sparse Wiedemann.
3. **`Baseline-IC-Dense-B2`**: Enge-Gaudry dense `B = 2` (`232/5040` yield, all `~p/2 + (p^2-p)/4` degree-1 and liftable degree-2 places in one dense column basis) + dense modulo-`r` Gaussian elimination (executed live while `|B_2| <= 1,600`, capped above with exact analytical `|B_2|` and `(1/3)|B_2|^3` elimination floor).
4. **Lead G7-L1 (`G7-L1-Quad1LP`, `G7-L1-Quad2LP-Tree`)**: Strictly degree-1 factor base (`<= p` columns) + single `h_1 = x^p mod u` and `g_1 = gcd(h_1 - x, u)` classifying `0LP` (`1/5040`), `Quad-1LP` (`22/5040`, automatic irreducibility on `deg(u/g_1) == 2`), and `Quad-2LP` (`127/5040`, Brent-Kung modular composition `h_1(h_1(x)) == x mod W_4` + deterministic zero-exponentiation Frobenius trace/norm splitting), with signed `+-V_canon` canonicalization on irreducible quadratics `[Q_2, +-v mod Q_2]`.
5. **Lead G7-L2 (`G7-L2-PencilSieve`)**: Zero-group-op degree-8 function-pencil sieve `R_t(x) = (f_{15} - (v + t u)^2)/u` over `t in F_p` with 1 Montgomery batch inversion per family, exact algebraic Vieta `1LP`/`2LP`/`Quad-1LP` cofactor extraction (`e_1 = t^2 - q_7`, `e_2 = q_6 - 2 t v_6 - t^2 u_6`), and Two-Step Target Descent bridging unknown `Quad-1LP` hits via zero-group-op degree-7 families `[Q_2, V_canon] + sum_{k=1}^5 P_{i_k}`.
6. **Lead G7-L3 (`G7-L3-Tuple8-SingleRed`, `G7-L3-Tuple8-Zeta15`)**: Amortized `7 + 1` factor-base 8-tuple single-reduction generator (`u_1 = R_t / (x - x_j)` via 1 synthetic division with zero `finv` and lazy `v_1` evaluation), compared against random Cantor walks on general curves and combined with `15x` `zeta_15` automorphism-equivariant orbit folding of both degree-1 and irreducible-quadratic places on `y^2 = x^{15} + a`.
7. **Lead G7-L4 (`G7-L4-DiffDescent-Implicit2Core`)**: Implicit 2-Core unmaterialized Sparse Wiedemann directly over `[A_FB | B_LP]` (zero LP path-fill, `operator_nnz == raw_2core_nnz`) paired with Bounded-Weight Divisor-Difference Target Descent (`T + [alpha] D_1 + eps_1 P_i + eps_2 P_j` via `O(|FB|)` slope-collision bucketing `t_i(eps_1) = t_j(eps_2)` dropping Mumford degree `7 -> 6`, instrumented alongside 1-point root-cancellation hits).

## 5. Frozen Controls & Pass Gates

- **Multi-rung ladder**: 6 Kummer primes (`p in {31, 61, 151, 181, 211, 271}`) x 5 seeds per rung + 2 general dense shifted rungs (`p in {31, 61}`) x 5 seeds per rung.
- **A/A control**: Paired 5-seed streams of identical `G7-L2-PencilSieve` at `p = 61`.
- **Negative controls**: 12 malformed/non-subgroup inputs across `p in {31, 61, 151}` (off-curve mutated `d2`, non-`r`-torsion on-curve `d2`, identity `d1`, wrong modulus `r + 2`) must all return `solved = false`, `witness = None` [pcc:unverified].
- **Deterministic replay**: Bitwise-identical replay across all 10 solver arms at `p = 31` plus independent full JSON regeneration parity.
- **Tooling gates**: `cargo test --release` (`>= 12` tests passing), `cargo clippy --all-targets -- -D warnings` (`0` warnings), `rustfmt --check src/*.rs`, and `tools/pcc/pcc.py lint-prose` (`0` findings, zero invented `PCC-*` IDs).
