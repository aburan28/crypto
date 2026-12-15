# Exotic Sources of Smoothness on Ordinary Prime-Field Elliptic Curves ($j \ne 0, 1728$) — Round 3: `Mont64` Lean 4.36.0 Exactness, All-$k$ Witt-Vector $W_k(\mathbb{F}_p)$ Ghost Tower, Twist-Split Elkies 3-Isogeny Null Test & 44-Bit Cold Pure IC

- **Companion Workspace PR:** `isogeny-labs/workspace#800` (`RES-exotic-fp-smoothness-r3-mont64-witt-lean4-20261214` `lean-proven`, `RES-mont64-pure-ic-44bit-and-elkies3-null-20261214` `measured-unverified`)
- **Prior Merged PRs:** Round 1 (`workspace#482`, `crypto#8032`), Round 2 (`workspace#749`, `crypto#8127`)
- **Rust Module:** `src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs` (`10/10` unit tests passing, `0` warnings under Clippy `1.93.1` and `1.100.0`)
- **Mandatory Scope:** Strictly ordinary non-special curves ($\Delta \not\equiv 0$, $j \not\equiv 0, 1728 \pmod p$, non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$, prime order $r \ne p$, $t_p \not\equiv 0 \pmod p$, MOV $\operatorname{ord}_r(p) \ge 50$) and **100% Pure Algebraic Index Calculus** (`IC-vs-IC`, zero BSGS, zero Pollard $\rho$/Kangaroo/DP walks, zero MITM/collision tables).

![Round 3 44-Bit Mont64 Pure-IC Scaling and Elkies 3-Isogeny Null](round3_mont64_44b_pure_ic.svg)

---

## 1. Machine-Checked Lean 4.36.0 Extension (`24` Cumulative Theorems, `0 sorryAx`)

Six new zero-dependency Lean 4.36.0 theorems in `workspace:docs/notes/exotic-fp-smoothness-round3-20261214/lean/` (`[propext, Classical.choice, Quot.sound]`, `0 sorryAx`) establish `Mont64` overflow-freeness (`< 2^128`) and single-subtraction exactness for every odd $3 \le p < 2^{62}$, all-$k$ Witt-vector $W_k(\mathbb{F}_p) = \mathbb{Z}/p^k\mathbb{Z}$ ghost-point existence/uniqueness and lifted Weierstrass zeta unique solvability on non-anomalous curves ($\gcd(p, r) = 1$), and prime-order twist-split Elkies 3-isogeny bijection ($r > 3$) `[pcc:unverified]`.

---

## 2. Exact $W_2(\mathbb{F}_{257}) = \mathbb{Z}/66{,}049\mathbb{Z}$ Teichmüller Lift & $p^2$-Ghost Certificate

Implemented in `certify_witt_w2_ghost_and_lifted_zeta` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`), projecting $G = (1, 3)$ onto $\widetilde{E}(\mathbb{Z}/257^2\mathbb{Z})[281]$ certifies $\zeta_{W_2}(\widetilde{G}) = 64{,}703 \equiv 196 \pmod{257}$, `78,120/78,120` exact $\bmod\, 257^2$ cocycle pairs, and explicit $p^2$-ghost point $\widetilde{H}_2 = (20{,}300, 6{,}525)$ with $[66{,}049]\widetilde{H}_2 = \widetilde{G}$, demonstrating that finite-precision Witt lifting does not break the $p^k$-ghost obstruction `[pcc:unverified]`.

---

## 3. Twist-Split Elkies 3-Isogeny Cross-Curve Null Test & 44-Bit Cold `Mont64` Pure IC

Across $p \in \{4003, 8011, 16033\}$ (`p ≡ 1 mod 3`, whereas $p \equiv 2 \pmod 3$ admits zero prime-order rational 3-isogenies), `5,718,384` exact $L(4\mathcal{O})$ $4\times 4$ determinants verify `818/818` group-law matches and zero cross-isogeny smoothness enrichment on $\mathcal{B}_E \cup \phi_3^{-1}(\mathcal{B}_{E'})$ `[pcc:unverified]`.

Implemented in `ExoticMont64` and `solve_cold_lambda2_slp_mont64_pure_ic` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`), `16x16` shared-inversion multi-walk batching with `Mont64` extends cold scalar-blind Pure IC to **44 bits** (`p = 10,995,116,277,839`, `j = 9,115,671,726,189`, `r = 10,995,113,132,317`), recovering cold `d = 8,824,944,323,925` in `488,042,064,388` $\mathbb{F}_p$-ops (`0.0444 r`, `22.53x` below $r$) and `165,142` Sparse Wiedemann $\mathbb{F}_r$-ops with $(|\mathcal{B}| + |\mathcal{L}|)/\sqrt{r} = 0.1728$ and `16..44`-bit OLS scaling $\Theta(r^{0.7630})$, bitwise-invariant across thread counts `[pcc:unverified]`.
