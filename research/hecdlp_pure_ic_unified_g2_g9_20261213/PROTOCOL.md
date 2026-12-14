# Round-5 Unified Multi-Genus (`g = 2..9`) Pure Index-Calculus Protocol

## 1. Mandatory Algorithmic & Curve Scope

This crate (`hecdlp_pure_ic_unified`) consolidates the zero-walk Pure Index-Calculus (Pure-IC)
primitives across all eight hyperelliptic genera `g in {2, 3, 4, 5, 6, 7, 8, 9}` into a single
zero-dependency pure-Rust library and CLI (`hecdlp_pure_ic_cli`, `edition = "2021"`,
`#![forbid(unsafe_code)]`, empty `[dependencies]`). [pcc:unverified]

Every curve instance, test fixture, and CLI invocation enforces the following guards programmatically
before running:

1. **Strictly General Ordinary Non-Special Curves**:
   - Genus `2 <= g <= 9`, prime `p > 2g + 1` (tame Kedlaya cohomology range).
   - Squarefree monic `f_{2g+1}(x)` (`Delta(f) != 0 mod p`) with `>= 4` nonzero interior
     coefficients spanning both even and odd degrees (`Aut(C_g) = {+-1}`, no affine scaling or
     reflection symmetry).
   - Explicit `j != 0, 1728 (mod p)` and `Delta != 0 (mod p)` validation on Weierstrass cubic
     parameters and leading cubic projections (`validate_non_special_elliptic_j`).
   - Exact `g x g` Cartier-Manin / Hasse-Witt matrix rank `== g` and `det != 0 (mod p)`
     (non-supersingular / ordinary).
   - Non-anomalous Jacobian order (`#J != p^g`, `r != p`) and high MOV embedding degree
     (`p^k != 1 mod r` for `1 <= k <= 12`).
2. **Strictly Pure Index Calculus (Zero Non-IC Algorithms, Zero Group Walks)**:
   - Explicit algebraic factor base `B` satisfying `4 * |B|^2 < r` (`|B| / sqrt(r) < 0.50`)
     asserted on every Known-Order solve and after order recovery on every Order-Free solve.
   - Zero BSGS, zero collision walks, zero Kangaroo, zero MITM, zero Pohlig-Hellman, and strictly
     `0` random or sequential group-walk steps (`setup_jops == 0`, `harvest_jops == 0`,
     `descent_jops == 0`, wired directly to `group_walk_steps` and emitted in `stage_jops`) across
     relation harvesting and pure-algebraic `(1, g + 1)` Padé / pencil target descent.
   - Coordinate-only solver API: `solve_unified_pure_ic_multi_target` receives only public
     `(curve, r_known: Option<U256>, d1, targets, cfg)`; secret discrete logarithms are never
     passed to the solver and every output `d_hat_j` is certified independently by right-to-left
     scalar multiplication `[d_hat_j] D_1 == D_{2,j}` on `Jac(C_g)(F_p)`.
3. **Cold Operation Accounting**:
   - Every finite-field operation is charged inside `Fp` (`fmul`, `fsqr`, `fadd`, `finv`) with
     `FPM = fmul + fsqr + finv` (plus weighted `fpm_10x_inv = fmul + fsqr + 10 * finv`) and
     exact Jacobian group-law counter `JOPS`, partitioned across `setup`, `harvest`, `sge`, `la`,
     `order_discovery`, `descent`, and `verify`.
   - Every NTT butterfly, twiddle, inverse scaling, and Garner CRT multiply is charged 1-for-1 as
     `fmul`. Every delayed-reduction Block Wiedemann row-end modular reduction is charged as
     `1 fmul + 1 fadd` per active row per lane.

## 2. Consolidated Engine Modules

- `src/bigint.rs`: Exact 256-bit `U256`, arbitrary-precision `BigNat`/`BigInt`, SplitMix64 `Prng`,
  CRT step, Wang rational reconstruction, primality, and SQUFOF/trial factorization.
- `src/field.rs`: Counted `Fp`, Montgomery `batch_inv`, stack `Poly` (`POLY_CAP = 48` covering
  `g = 2..9`), and dynamic `DPoly` with Karatsuba multiplication.
- `src/curve.rs`: Generic `CurveG` and `DivG` Mumford-Cantor arithmetic for `g = 2..9`, plus all
  curve, `j != 0, 1728`, Cartier-Manin rank/det, subgroup, MOV, and `4*|B|^2 < r` guards.
- `src/order.rs`: Generic multi-genus Kedlaya `p`-adic Monsky-Washnitzer cohomology (`L(T)`,
  Newton-Girard counts `N_1..N_g`, 16-divisor `[#J]D == O` certification).
- `src/splitting.rs` & `src/pellet_ntt.rs`: Division-free (`0 finv`) subresultant and
  Samuelson-Berkowitz Pellet-Stickelberger discriminant parity, `0-fmul` binary Jacobi symbol,
  symmetric-squaring addition-chain `x^p mod u`, and 2-/3-prime Garner CRT cyclic Bernstein-Harvey
  wrap-around Newton-reciprocal remainder tree.
- `src/even_bigray.rs`: Generic split-even model `Y^2 = F_{2g+2}(X)` and 2D Bi-Gray Padé sieve
  (`0 fmul` Gray sign-cube axis + `0 fmul` second-order finite-difference shift axis).
- `src/adjoint_pencil.rs`: Generic multi-node adjoint plane-pencil degree-drop engine verifying
  `m * d - 2 * k - a` across ordinary nodal plane models `D'_g` for `g = 3..9`.
- `src/linalg.rs`: Unimodular `+-1` Markowitz `Z`-SGE, Modular Markowitz SGE over `Z/rZ`,
  exact reverse back-substitution (`100%` FB log recovery), Sign-Split `+-1` Zero-Mul CSR `U256`
  delayed-reduction `b = 8` / adaptive `b = 4` Block Wiedemann (`0` dense fallback), and
  Order-Free (`r = None`) CRT order discovery.
- `src/solver.rs` & `src/bin/hecdlp_pure_ic_cli.rs`: Unified zero-walk coordinate-only multi-target
  solver (`K in {1, 4, 16, 32}`) and deterministic JSON CLI. [pcc:unverified]
