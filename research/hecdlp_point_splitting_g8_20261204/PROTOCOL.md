# Genus-8 Hyperelliptic Divisor Splitting & Index-Calculus Protocol

## 1. Scope & Research Objective

This study evaluates four algebraic divisor-splitting and index-calculus mechanisms on Genus-8 imaginary hyperelliptic Jacobians `Jac(C_8)(F_p)` (`C_8: y^2 = f_{17}(x)`, monic squarefree `deg f_{17} = 17`), implemented in standalone zero-dependency Rust (`edition = "2021"`). At genus `g = 8`, random degree-8 Mumford divisors split completely into degree-1 rational places with asymptotic `S_8` probability `1 / 8! = 1 / 40,320` (`0.00248%`), while generic collision walks scale as `O~(p^4)`.

Prior art and KB receipts integrated into this benchmark protocol:
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem/Enge-Gaudry hyperelliptic factor bases)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with curve automorphisms)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding floor)
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (`MAX_GENUS = 5` ceiling), `workspace:docs/notes/higher-genus-20261121/README.md` (no Genus-8 runs; Genus-7 ran only dense `B=2` at `p = 73`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (`Phi_8` plane octic `d(8) = 8`).

## 2. Coordinate-Only Contract & Certification

Every solver arm enters exclusively through:

```rust
solve_jacobian_logarithm(curve, d1, d2, r, method, seed)
```

- Inputs consist strictly of the curve polynomial `f_{17}`, Mumford divisor coordinates `(d1, d2)`, certified prime subgroup order `r` (`U256`), method tag, and PRNG seed. No planted scalar witness is passed to any solver routine.
- Entry validation checks `d1 != O`, `is_valid(d1)`, `is_valid(d2)`, `[r] d1 == O`, and `[r] d2 == O`, rejecting off-curve or non-subgroup divisors cleanly.
- Before returning any recovered scalar `d_hat`, the solver runs an independent right-to-left scalar multiplication `mul_u256_rtl(d1, d_hat) == d2` on `Jac(C_8)(F_p)` [pcc:unverified].

## 3. Exact Group-Order Engines

1. **General Monic Curves (`y^2 = f_{17}(x)`, Track A: `p in {17, 23, 31, 43, 59}`)**:
   - For tame primes `p > 2g + 1 = 17` (`p in {23, 31, 43, 59}`), exact degree-16 Weil `L`-polynomial `L(T) = det(I_{16} - T * F)` and `#J(C_8)(F_p) = L(1)` are computed via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`), cross-checked against direct `N_1 = #C_8(F_p)` and `N_2 = #C_8(F_{p^2})` enumeration via Newton's identities `L(T) = exp(sum (N_r - p^r - 1) T^r / r)` and 16 random divisor annihilation checks `[#J] D == O`.
   - At the wild-infinity prime `p = 17 = 2g + 1`, exact `#J(C_8)(F_{17})` is certified via exact extension counts `N_1..N_4`, Cartier-Manin Hasse-Witt `L(1) mod 17`, unconditional Weil trace-Taylor window bounds, and 24-divisor annihilation checks.
2. **Cyclic Automorphism Family (`y^2 = x^{17} + a`, `p = 1 mod 34`, Track B: `p in {103, 137, 239, 307, 1021, 4421}`)**:
   - Exact `#J(C_8)(F_p) = Norm_{Q(zeta_{17})/Q}(1 - pi_1)` is computed in `Z[zeta_{17}]` via exact cyclotomic Jacobi sums (`src/order.rs`), spanning 53.5-bit to 96.9-bit Jacobians (`U256` prime subgroups `r | #J`, `r^2 \nmid #J`, `r = 1 mod 17`).

## 4. Operation Cost Model

All field arithmetic over `F_p` tracks exact counters `(fmul, fsqr, fadd, finv)` with composite metric:

```text
FPM = fmul + fsqr + 10 * finv
```

Every stage is charged separately and summed into `total_ops`:
- `setup_ops`: divisor/subgroup validation, factor-base construction, `zeta_{17}` eigenvalue discovery on `d1`, and walk jump-table setup.
- `rel_ops`: Cantor walk steps or function-pencil construction (`u, v, R_0`), Horner evaluations, Montgomery batch inversions, sieve bucket updates, failed smoothness trials, Pellet/Frobenius prefilters, modular composition, and root extraction.
- `descent_ops`: individual-logarithm target walks, pole cancellations, and collision-pencil evaluations.
- `la_ops`: `mod r` multiplications, additions, and inversions in implicit 2-core sparse Wiedemann or dense Gaussian elimination, conservatively weighted by `limbs^2` where `limbs = ceil(bits(r) / 64)`.
- `verify_ops`: independent right-to-left `[d_hat] d1 == d2` group check on `Jac(C_8)`.

## 5. Experimental Arms & Controls

1. `Baseline-Rho`: Distinguished-point negation-map (and 34x `zeta_{17}`-automorphism-folded on cyclic curves) Pollard rho, uncensored on small subgroups and calibrated over 1,024 live steps when `r > 2^{30}`.
2. `Baseline-IC-B1`: Cantor walk + Pellet-Stickelberger parity prefilter + `x^p mod u` + CZ over `B=1`.
3. `Baseline-IC-B2-Dense`: Enge-Gaudry dense `B=2` Cantor walk + dense Gaussian elimination mod `r`.
4. `Lead-G8-L1-Quad2LP`: Cantor walk + Frobenius modular composition `h_1(h_1(x)) mod q_rem` routing `(1^8)`, `(1^6, 2)`, and `(1^4, 2, 2)` into pure degree-1 FB + `+-1`-oriented irreducible quadratic LP 2-core + implicit sparse Wiedemann.
5. `Lead-G8-L2-PencilSieve`: Zero-group-op degree-9 function-pencil sieve `R_t(x) = (f_{17} - (v + t*u)^2)/u` + Montgomery batch inversion + Newton-Vieta cofactor extraction + implicit 2-core sparse Wiedemann.
6. `Lead-G8-L3-CollisionTarget`: `G8-L2` relation sieve paired with Pole-Cancellation (`u(x_j) == 0`) and Collision-Pencil pair/multi-cancellation (`t_j == t_k`) target splitting.
7. `Lead-G8-L4-Zeta17Folded`: 17x `zeta_{17}` automorphism-equivariant folding of both degree-1 FB and irreducible degree-2 LP orbits + pencil sieve + collision-pencil target splitter + `U256` implicit 2-core sparse Wiedemann.

Mandatory controls:
- **Live small-subgroup `Baseline-Rho`**: uncensored recovery on a small prime subgroup of `p = 17` [pcc:unverified].
- **A/A Control**: 5 paired independent seed streams on `p = 103` (`Lead-G8-L4-Zeta17Folded`).
- **Negative Controls**: 15 invalid instances (off-curve mutated `v`, identity generator, and valid non-subgroup torsion divisors), requiring `15/15` clean rejections.
- **Cross-Engine `L(T)` Control**: Kedlaya `p`-adic cohomology vs cyclotomic Jacobi sums on `y^2 = x^{17} + a` at `p = 103` (all 17 coefficients exact match).
- **Deterministic Replay Control**: Bitwise identical `d_hat` and `(setup, rel, la, descent, verify, total)` counters across repeated identical seeds.
