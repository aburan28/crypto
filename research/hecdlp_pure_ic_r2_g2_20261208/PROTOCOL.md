# Round-2 Pure Index Calculus Protocol (`g = 2`, General Ordinary Non-Special Curves)

## 1. Mandatory Invariants and Scope Gates

1. **Strictly General Ordinary Non-Special Curves**:
   - Elliptic curve guard (`validate_ordinary_non_special_elliptic` in `src/invariants.rs`) programmatically rejects singular ($\Delta \equiv 0 \pmod p$), $j(E) \equiv 0 \pmod p$, $j(E) \equiv 1728 \pmod p$, supersingular ($t \equiv 0 \pmod p$), and anomalous ($\#E(\mathbb{F}_p) = p$) curves. [pcc:unverified]
   - Genus-2 Jacobian guard (`certify_general_ordinary_g2_curve` and `validate_subgroup_security_invariants` in `src/invariants.rs`) certifies general asymmetric monic quintics $C_2 : y^2 = f_5(x)$ over $\mathbb{F}_p$, programmatically rejecting singular curves ($\operatorname{disc}(f_5) \equiv 0$), isotrivial cyclic families ($y^2 = x^5 + a$ and depressed affine shifts $(x - x_s)^5 + c_0$), dihedral families ($y^2 = x^5 + a x$), bielliptic involutions ($c_4 = c_2 = c_0 = 0$), non-ordinary Jacobians ($\det(H_{\text{HW}}) \equiv 0 \pmod p$ via the exact $2 \times 2$ Cartier-Manin / Hasse-Witt matrix $H_{i,j} = [x^{p i - j}] f_5(x)^{(p-1)/2}$), anomalous orders ($\#J = p^2$ or $r = p$), and low-embedding-degree MOV subgroups ($p^k \equiv 1 \pmod r$ for $1 \le k \le 12$). [pcc:unverified]
2. **Pure Index Calculus Only (Zero Non-IC Algorithms)**:
   - Every baseline, candidate lead, order-certification helper, and order-free discrete-logarithm solver strictly follows the algebraic Index Calculus paradigm (`factor base -> polynomial/resultant/Padé/sieve decomposition -> sparse linear algebra`). Zero BSGS, Pollard $\rho$, kangaroo, distinguished-point random collision walks, MITM, or Pohlig-Hellman subroutines exist anywhere in the crate. [pcc:unverified]
3. **Sub-Square-Root Factor Base and Cold Cost Accounting**:
   - Every run asserts $|\mathcal{B}| < \frac{1}{2}\sqrt{r}$ (`FactorBase::assert_sub_sqrt_bound`), including the $+1$ regulator column $D_\infty = [\infty_+] - [\infty_-]$ when `Lead-R2-L1-SplitEvenPade-IC` is active.
   - All setup, relation-collection, linear-algebra, and end-to-end `[d_hat] D_1 == D_2` check operations are counted from cold start under `FPM = fmul + fsqr + 10 * finv`. [pcc:unverified]
4. **Coordinate-Only API**:
   - `solve(curve, d1, d2, r_or_none, seed)` and `solve_pure_ic(curve, d1, d2, r_or_none, seed, arm)` accept only `(curve, d1, d2, r_or_none, seed)` with zero access to the planted scalar $d$, returning `Some(d_hat)` only after confirming `[d_hat] D_1 == D_2` on $\operatorname{Jac}(C_2)(\mathbb{F}_p)$. [pcc:unverified]

## 2. Frozen Pure-IC Baselines vs Round-2 Candidate Leads

- **Frozen Round-1 Pure-IC Baselines** (`crypto#6923`, `crypto#7208..7314`):
  1. `Frozen-R1-Cantor-2LP-IC`: Generic Cantor arithmetic + Pellet parity + Frobenius $x^p \bmod u$ + Cantor-Zassenhaus splitting + BFS spanning-tree 2LP elimination + Sparse Wiedemann $\bmod r$.
  2. `Frozen-R1-HarleyVieta-2LP-IC`: Explicit affine Harley chord-and-tangent addition with $W = 32$ Montgomery batch inversion + zero-Frobenius quadratic Vieta discriminant splitting + spanning-tree 2LP + Sparse Wiedemann $\bmod r$.
  3. `Frozen-R1-OddPencilSieve-2LP-IC`: Odd-model cubic-residual Nagao pencil sieve $R_t(x) = (f_5 - (v + t u)^2)/u$ ($\deg R_t = 3 = g + 1$) + spanning-tree 2LP + Sparse Wiedemann $\bmod r$.
- **Round-2 Pure-IC Candidate Leads**:
  4. `Lead-R2-L1-SplitEvenPade-IC`: Rational non-Weierstrass anchor $(x_0, y_0)$ transformation to split sextic $C_{\text{even}} : Y^2 = F_6(X)$ ($\infty_\pm \in C_{\text{even}}(\mathbb{F}_p)$) with asymptotic branch expansion $Y_\infty(X) = X^3 + \gamma_2 X^2 + \gamma_1 X + \gamma_0$ ($\deg(F_6 - Y_\infty^2) \le 2$), Half-GCD ($k = 1$, $+2 D_\infty$) and direct Padé ($k = 0$, $+1 D_\infty$) degree-$2$ ($\le g$) residual norm splitting, batched pair harvester, and 1 dedicated sparse regulator column $D_\infty = 2[(x_0, y_0) - \infty_{\text{odd}}]$.
  5. `Lead-R2-L2-RemainderTree-Quad1LP-IC`: Cold binary subproduct tree $P_{\mathcal{B}}(x) = \prod_{x_i \in \mathcal{B}} (x - x_i)$ with Karatsuba multiplication + top-down remainder propagation $P_{\mathcal{B}}(x) \bmod T_{\mathcal{U}}$ across $M$-divisor batches + 1 batched linear-remainder inversion classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` (canonicalized irreducible quadratic prime divisors).
  6. `Lead-R2-L3-GraySieve-ExteriorVieta-IC`: Shared-anchor / Gray-window `2 fmul + 2 fadd` per factor-base point sieve amortization using precomputed pairwise inverse table $(x_c - x_a)^{-1}$ + zero-walk 3-divisor Exterior-Vieta cubic decomposition $C_{s,t}(x) = v_1(x) + (s x + t) u_1(x)$ ($e_1 = (x_a - u_{11}) + (1 - 2 s \kappa_a) s^{-2} \pmod p$, `0` Jacobian walk steps).
  7. `Lead-R2-L4-BoundedContract-IC`: Bounded-degree `D_cap = 3` (`max_merged_weight <= 18`) 2-core LP hypergraph contraction balancing Krylov iteration dimension against spanning-tree fill-in.
  8. `Lead-R2-L4-OrderFree-CRT-IC`: Order-free HECDLP (`r_or_none = None`) via cascading 2-core integer peeling + Markowitz minimum-degree unimodular $\pm 1$ $\mathbb{Z}$-lattice contraction + 14-prime `U512` CRT Sparse Wiedemann + unsigned alternating-sign Euclidean rational reconstruction (`DEN_BOUND = 2^204`) recovering both $\hat{r} = \operatorname{ord}(D_1)$ and $\hat{d} = \log_{D_1}(D_2)$.

## 3. Experimental Ladder and Controls

- **5-Rung Prime Ladder**: $p \in \{131, 251, 521, 1031, 2081\}$ with `6` independent deterministic challenge seeds per rung (`30` challenges $\times$ `8` Pure-IC arms = `240` live end-to-end coordinate-only solves). [pcc:unverified]
- **Parametric Sweeps**:
  - `R2-L2` batch-size sweep $M \in \{8, 16, 32, 64, 128\}$ over `512` reduced Jacobian candidates per rung.
  - `R2-L4a` contraction sweep comparing `Implicit2Core` ($D_{\text{cap}} = 1$), `BoundedContract` ($D_{\text{cap}} \in \{2, 3, 4\}$), and `SpanningTree` on identical harvested relation sets per rung.
- **Controls**:
  - Paired-seed A/A control on `Lead-R2-L4-BoundedContract-IC` across all 5 rungs (`ratio in [0.933, 1.001]`).
  - Negative controls (`20/20` campaign off-curve rejections plus non-subgroup coset torsion and perturbed-relation unit-test rejections).
  - Deterministic bitwise replay checks (`40/40` exact `OpCount` and scalar matches across all 8 arms and 5 rungs).
