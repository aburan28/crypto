# Exotic Prime-Field Smoothness Sources (`j != 0, 1728`), Algebraic Obstructions, & Sublinear `O~(r^{3/4})` `Lambda^2(B)` SLP 2-Core Pure Index Calculus

![Pure-IC and Deuring Scaling](scaling_pure_ic_and_deuring.svg)

## 1. Scope & Admissibility Gate

This study packages the native pure-Rust module `src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs` paired with `workspace#482` (`RES-exotic-fp-smoothness-ufd-gj-deuring-20261208` and `RES-exterior-lambda2-slp-sublinear-pure-ic-20261208`), strictly restricted to ordinary non-special prime-field elliptic curves (`Delta != 0`, `j != 0, 1728`, Tate non-`F_p`-isogenous to `j in {0, 1728}`, `t_p != 0 mod p`, `r != p`, prime `r`, `ord_r(p) >= 50`) and pure algebraic Index Calculus (`|B| + |L| < 0.40 r^{1/2} = o(r^{1/2})`, zero BSGS, zero Pollard rho/kangaroo/DP walks, zero generic MITM/collision tables) [pcc:unverified].

No generic sub-`sqrt(r)` asymptotic ECDLP upper bound is claimed (`O~(r^{3/4}) > Theta(r^{1/2})`); every measurement and structural receipt in this repository report is recorded under `[pcc:unverified]`. Prior-art retrieval used in-trunk records (`RES-smoothness-fp-section-criterion-20261205`, `RES-cm-endomorphism-rings-p256-curve25519-20261206`, `RES-p256-isogeny-scalar-and-pure-ic-obstructions-20261207`, `RES-p256-cuberoot-pure-ic-20261207`; `research-kb` and `ecdb` MCP tunnels unavailable in this session) [pcc:unverified].

---

## 2. Three Verified Exotic Smoothness Sources & Dual Obstructions

1. **Source I — Punctured Real-Elliptic UFD `O_{E, G}` (`Pic = 0`), Conductor Exact Sequence, & `O~(r^{3/4})` `Lambda^2(B)`+SLP Pure IC:** Puncturing `E/F_p` at `{O, -G}` collapses `Pic(F_p[E \ {O}]) = E(F_p)` into a real-elliptic PID `O_{E,G} = F_p[u, w]/(w^2 - D(u))` with fundamental Pell–Abel unit `epsilon_G` of degree `r` (`step = 280`, `deg = 281` on `E/GF(257)`, `y^2 = x^3 + x + 7`, `j = 238`, `r = 281`) and cuspidal conductor PID persistence `|Pic(O_{(U)})| = 1`. Over `Lambda^2(B)` pairs `Z = P_i +- P_j`, the Semaev quadratic `S_3(x_Z, x_R, X_3) = 0` has an identically square discriminant `(2 y_Z y_R)^2`; pairing `1` simultaneous Montgomery batch inversion per query with `O(1)` coordinate-bounded structured large primes `L = {x_max(B) < x(P) <= L_max}`, anti-walk-collision 2-core reduction (`x_{R_1} != x_{R_2}` and `nnz_B >= 1`), and Kaltofen–Saunders Sparse Wiedemann achieves `Q = Theta(r / (B^{3/2} L^{1/2}))` queries and `O(r sqrt(B/L)) = O~(r^{3/4})` `F_p`-operations [pcc:unverified].
2. **Source II — Generalized-Jacobian Cartier–Weierstrass `zeta_{F_p}` Divisor & `o(r^{1-d/2})` 1D Section Obstruction:** For `gcd(r, p) = 1`, `tau_2 : E(F_p) -> J_{2[O]}(E)(F_p)[r]` yields the closed-form quadratic divisor `U_2(R)(X) = X^2 + (x_R - lambda^2) X + (x_R^2 + a + lambda^2 x_R + 2 lambda y_R)` with `lambda = zeta_{F_p}(R) = r^{-1} S_r(R) mod p` (`324/324` split points on `E/GF(643)`, `r = 677`), while restricting decomposition solely to the 1D subgroup `Im(tau_d)` yields `o(r^{1 - d/2}) = o(1)` hits for any `|B| = o(r^{1/2})` (`d >= 2`) [pcc:unverified].
3. **Source III — 12-to-44-Bit Deuring 4D Fractional Endomorphism Lattice & Non-Special Volcano-Crest `O_K^2` Collapse:** All-integer Bareiss 4D LLL on `L_s = {(alpha, beta) in Z[pi_p]^2 : alpha = s*beta mod (1 - pi_p)}` collapses shortest endomorphism norms from `Theta(p^2)` to `O(p)` across `12..44` bits (`1.655e25 -> 8.523e12 < p`, `1.942e12x` collapse at `44b` `p = 10,995,116,277,839`, `j = 9,115,671,726,189`, `r = 10,995,113,132,317`), and on non-special CM volcano crests `D_K in {-11, -19, -43} = 5 mod 8` (`(2)` inert, prime `r`) collapses norms to `O(sqrt(|D_K| p))` (`2.952e15 -> 1.361e8 -> 4,995`, `5.909e11x` at `D_K = -11`, `p = 146,930,947`, `f = 6,993`), whereas Vieta rank-1 parabola filtration locks single-query Coppersmith `2LP` at `lambda < 1/6` [pcc:unverified].

---

## 3. Multi-Scale Cold Scalar-Blind Pure-IC & Deuring Summary (`[pcc:unverified]`)

| Bits | `p` | `j(E)` | `r` | `|B|` / `|L|` | Cold Queries `Q` | Total `F_p` Ops | Wiedemann `F_r` Ops | 2D vs 4D Deuring Norm Collapse |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `2,579` | `1,533` | `2,521` | `6 / 1` | `166` | `48,499` | `7,258` | `6.001e5 -> 1,751` (`342.7x`) |
| `16` | `40,973` | `31,396` | `41,227` | `10 / 35` | `164` | `128,045` | `16,588` | `1.969e8 -> 25,673` (`7,669x`) |
| `20` | `655,373` | `195,671` | `655,517` | `16 / 150` | `591` | `1,306,206` | `34,338` | `5.853e10 -> 8.059e5` (`7.26e4x`) |
| `24` | `10,485,767` | `1,797,558` | `10,481,771` | `24 / 667` | `2,171` | `11,375,073` | `66,386` | `1.490e13 -> 6.595e6` (`2.26e6x`) |
| `28` | `167,772,193` | `47,934,902` | `167,772,491` | `36 / 2,725` | `9,470` | `116,035,712` | `138,498` | `3.853e15 -> 1.678e8` (`2.30e7x`) |
| `32` | `2,684,354,591` | `1,731,466,813` | `2,684,358,949` | `52 / 11,023` | `40,094` | `1,047,992,992` | `261,506` | `9.864e17 -> 2.681e9` (`3.68e8x`) |
| `36` | `42,949,672,979` | `36,100,887,376` | `42,949,309,283` | `68 / 44,557` | `209,245` | `9,474,567,485` | `442,748` | `2.525e20 -> 9.881e9` (`2.56e10x`) |
| `44` | `10,995,116,277,839` | `9,115,671,726,189` | `10,995,113,132,317` | Deuring 4D | — | — | — | `1.655e25 -> 8.523e12` (`1.94e12x`) |

Across `16..36` bits (`20` bits / six orders of magnitude in `r`), OLS log-log regression gives query slope `0.514207` and total `F_p`-operation slope `0.808632`, with `36`-bit cold total `F_p`-operations equal to `0.2206 r` and `1`-thread vs `4`-thread schedule independence asserted bitwise in unit tests [pcc:unverified].

---

## 4. Reproduction

```sh
rustfmt --edition 2021 --check src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs
rustc --edition 2021 -O -D warnings --test src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs -o /tmp/test_exotic_fp && /tmp/test_exotic_fp && rm -f /tmp/test_exotic_fp
cargo test --lib exotic_fp_smoothness_pure_ic
```
