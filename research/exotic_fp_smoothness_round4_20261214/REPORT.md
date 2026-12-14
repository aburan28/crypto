# Exotic Sources of Smoothness on Ordinary Prime-Field Elliptic Curves ($j \ne 0, 1728$) — Round 4: 3-Level Witt Tower $W_3(\mathbb{F}_{257})$, HLP Genus-2 Pushforward Null & Zero-`from_mont` `IC5 MontFB` Pure IC

- **Companion Workspace PR:** `isogeny-labs/workspace#803` (`RES-exotic-fp-smoothness-r4-montfb-witt3-lean4-20261214` `lean-proven`, `RES-montfb-zero-from-mont-pure-ic-and-hlp-g2-null-20261214` `measured-unverified`)
- **Prior Merged PRs:** Round 1 (`workspace#482`, `crypto#8032`), Round 2 (`workspace#749`, `crypto#8127`), Round 3 (`workspace#800`, `crypto#8150`)
- **Rust Module:** `src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs` (`11/11` unit tests passing, `0` warnings under Clippy `1.93.1` and `1.100.0`)
- **Mandatory Scope:** Strictly ordinary non-special curves ($\Delta \not\equiv 0$, $j \not\equiv 0, 1728 \pmod p$, non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$, prime order $r \ne p$, $t_p \not\equiv 0 \pmod p$, MOV $\operatorname{ord}_r(p) \ge 50$) and **100% Pure Algebraic Index Calculus** (`IC-vs-IC`, zero BSGS, zero Pollard $\rho$/Kangaroo/DP walks, zero MITM/collision tables).

![Round 4 Zero-from_mont MontFB Scaling and W_3 Witt Tower](round4_montfb_vs_ic4.svg)

---

## 1. Zero-`from_mont` Montgomery-Domain Factor Base (`IC5 MontFB`)

Implemented in `solve_cold_lambda2_slp_montfb_pure_ic` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`) and certified a coordinate bijection by Lean 4.36.0 Theorem 25 (`mont_domain_bijection`, `29` cumulative theorems, `0 sorryAx`), defining $\mathcal{B}_{\text{Mont}}$ and $\mathcal{L}_{\text{Mont}}$ directly on Montgomery coordinates $1 \le x_m \le L_{\max}$ eliminates both `from_mont()` reductions from the hot inner loop (`6 -> 4` `ExoticMont64` muls/pair), beating standard `IC4` on `8/8` paired rungs from `12` to `40` bits (`1.061x..1.517x` fewer $\mathbb{F}_p$-ops; `0.1137 r` at 36 bits, `0.0664 r` at 40 bits, `16..40`-bit OLS scaling $\Theta(r^{0.7499})$), bitwise-invariant across thread counts `[pcc:unverified]`.

---

## 2. 3-Level Witt Tower $W_3(\mathbb{F}_{257})$ & HLP Genus-2 Pushforward Null

Exact verification in `workspace#803` certifies the 3-level Witt tower projection $\zeta_{W_3}(\widetilde{G}) = 12{,}944{,}258 \to 64{,}703 \to 196$ across all `78,120` non-inverse pairs on `E/GF(257)` with explicit $p^3$-ghost point $\widetilde{H}_3 = (8{,}350{,}524, 8{,}961{,}056)$, while `7,624,512` exact $L(4\mathcal{O})$ determinants across $p \in \{4001, 8009, 16001, 32003\}$ confirm `921/921` group-law matches and zero smoothness enrichment from Howe–Leprévost–Poonen genus-2 pushforward bases $\mathcal{B}_{\text{quad}}(s=0)$ and $\mathcal{B}_{\text{quad}}(s=5)$ `[pcc:unverified]`.
