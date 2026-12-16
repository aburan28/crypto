# Frozen Experimental Protocol — Stage-V Anassociative Killing Geometry (`akg_s5_dual_isogeny_ntt_wiedemann_20261213`)

## 1. Scope and Hard Constraints
Building on merged PR #8097 (`research/anassociative_killing_geometry_20261212`) and PR #8099 (`research/akg_barycentric_isogeny_etale_ic_20261213`), Stage V advances **Anassociative Killing Geometry** on strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$) across three axes:
1. **Enveloping Simplicity & Dual Barycentric Magma Isogeny Composition:** Proving $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(K)$ and global centroid rigidity $\Gamma(\mathfrak{A}_P) = K \cdot I_2$ for all $P \in E_{a,b}(K)\setminus\{\mathcal{O}\}$ (including $X = 0$ via $b \neq 0$), intrinsic Killing–Clifford tangent doubling $\mathfrak{D}_2(\mathfrak{A}_P) = \mathfrak{A}_{[2]P}$, and dual Barycentric Magma Isogeny composition $\widehat{\phi}_{\widehat{G}_3} \circ \phi_{G_3} = [3]$ yielding weight-6 scaled moduli $(3^4 a, 3^6 b)$ and invariants $(3^2 X_{[3]P}, 3^3 Y_{[3]P})$ purely from two affine superpositions of non-associative multiplication tensors.
2. **2-Prime 64-Bit NTT + Newton-Reciprocal Subproduct Remainder Tree:** Replacing Stage-IV's schoolbook subproduct remainder tree (`PROTOCOL_ERRATA.md` of PR #8099) by an exact 2-prime NTT ($P_1 = 998244353$, $P_2 = 1004535809$, `u128` CRT) + Hensel/Newton power-series reciprocal fast monic division remainder tree, charging every NTT butterfly, point multiplication, inverse-NTT scaling, and CRT multiplication honestly (`1 mul = 1 fmul`).
3. **Sparse Scalar Wiedemann Linear Algebra & Truncated Chiral Cones Up to 22-Bit Prime Order:** Replacing $O(|\mathcal{B}|^3)$ dense $\mathbb{Z}/n\mathbb{Z}$ Gaussian elimination by $O(|\mathcal{B}|^2)$ sparse Berlekamp–Massey / Scalar Wiedemann over weight-$\le 3$ relation matrices, and replacing full-$|\mathcal{B}|$ arity-3 cone scans by bounded width-$K_* = \min(6, \lceil \sqrt{|\mathcal{B}|}/2 \rceil)$ chiral cones across a 6-rung high-field ladder up to $p = 4194319$ ($n = 4194599$, $|\mathcal{B}| = 161$, $|\mathcal{B}|/\sqrt{n} = 0.0786 < 0.50$).

No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical measurements carry `[pcc:unverified]`.

Mandatory invariants enforced programmatically before every curve run:
- **Strictly ordinary non-special curves (`j != 0, 1728`):** Every source and isogeny quotient curve asserts $\Delta \not\equiv 0$, $j \not\equiv 0, 1728$ ($a \neq 0, b \neq 0$), $4a^3 + 297b^2 \not\equiv 0$, $j(E^{\mathrm{hor}}) \not\equiv 0, 1728, j(E)$, $t \not\equiv 0 \pmod p$, and $\#E(\mathbb{F}_p) \neq p$.
- **Pure Index Calculus only (`|B| = o(n^{1/2})`):** Every discrete-logarithm experiment uses $|\mathcal{B}| = \lfloor n^{1/3}\rfloor \in \{17..161\}$ with $|\mathcal{B}|/\sqrt{n} \in [0.0786, 0.2401] < 0.50$, pure univariate polynomial root evaluation $F_{\mathcal{B}}(\xi_2) \equiv 0 \pmod p$ (zero hash/lookup collision tables, zero BSGS, zero Pollard $\rho$/kangaroo, zero MITM/Wagner $k$-trees, zero Pohlig–Hellman), strict isolation of target $Q$ from Phases 1–2, $100\%$ $[\ell_i]G = B_i$ verification before Phase 3, and $[x]G = Q$ verification.

## 2. Frozen Seed Manifest and Six-Rung High-Field Ladder
Seeds follow `records/seed-manifest.json` (`experiment-seeds/v1`) under `SplitMix64(master XOR FNV1a64(domain))` with primary master `0x0000000020261215` and A/A master `0x0000000020261216`.

Six-rung prime-order ordinary non-special ladder (`3` replicates/rung $\times$ `2` master seeds $\times$ `3` Pure-IC arms = `108/108` cold instances `[pcc:unverified]`):
1. $p = 5003$, $E : y^2 = x^3 + 2x + 13$, $n = 5011$ (`13b`), $|\mathcal{B}| = 17$ (`0.2401 sqrt(n)`)
2. $p = 16411$, $E : y^2 = x^3 + 2x + 11$, $n = 16339$ (`14b`), $|\mathcal{B}| = 25$ (`0.1956 sqrt(n)`)
3. $p = 65539$, $E : y^2 = x^3 + x + 4$, $n = 65423$ (`16b`), $|\mathcal{B}| = 40$ (`0.1564 sqrt(n)`)
4. $p = 262147$, $E : y^2 = x^3 + x + 6$, $n = 262111$ (`18b`), $|\mathcal{B}| = 63$ (`0.1231 sqrt(n)`)
5. $p = 1048583$, $E : y^2 = x^3 + 2x + 22$, $n = 1048799$ (`20b`), $|\mathcal{B}| = 101$ (`0.0986 sqrt(n)`)
6. $p = 4194319$, $E : y^2 = x^3 + 3x + 22$, $n = 4194599$ (`22b`), $|\mathcal{B}| = 161$ (`0.0786 sqrt(n)`)

## 3. Preregistered Predictions
- **P1 (Enveloping Simplicity & Dual Barycentric Magma Isogeny Composition `[3]`):** Across all $1{,}043$ non-identity algebras of $E_{1009}^{(1,18)}$ ($j = 117$, full rational $E[3] \cong (\mathbb{Z}/3\mathbb{Z})^2$), $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(\mathbb{F}_{1009})$ holds $100\%$, and across all $4$ cyclic order-$3$ subgroups (`4,140` non-3-torsion algebra evaluations `[pcc:unverified]`), two consecutive affine magma superpositions yield $(a'', b'') = (3^4 a, 3^6 b)$ and $(X'', Y'') = (3^2 X_{[3]P}, 3^3 Y_{[3]P})$.
- **P2 (2-Prime NTT + Newton-Reciprocal Remainder-Tree Parity & Crossover):** Across $|\mathcal{B}| \in \{32, 64, 128, 256, 512, 1024\}$ at batch size $M = 2|\mathcal{B}|$ over $\mathbb{F}_{4194319}$ (`3,968` total multipoint query leaves `[pcc:unverified]`), `Schoolbook-RemTree`, `Monic-Horner`, and `NTT2Prime-NewtonRecip-RemTree` achieve `100%` 3-way evaluation parity (`0` mismatches), and `NTT2Prime-NewtonRecip-RemTree` crosses below `Schoolbook-RemTree` and `Monic-Horner` at sufficiently large $|\mathcal{B}|$ within `{256, 512, 1024}` under full `1 mul = 1 fmul` accounting.
- **P3 (Sparse Scalar Wiedemann LA & Truncated-Cone Pure-IC Scaling Up to 22-Bit):**
  - `S5_EtaleAdaptive_SparseWiedemann_Arity2` reduces Phase-2 linear-algebra $\mathbb{Z}/n\mathbb{Z}$-multiplications (`la_zn_muls`) substantially below `S4_Frozen_EtaleHorner_DenseGauss_Arity2` on large-$|\mathcal{B}|$ rungs (`|B| >= 63`), reaching at least `5x` lower `la_zn_muls` at $p = 4194319$ (`|B| = 161`) `[pcc:unverified]`.
  - `S5_TruncCone_NTTWiedemann_Arity3` reduces candidate group walks (`ec_walks`) below both Arity-2 arms across all 6 rungs up to $p = 4194319$ `[pcc:unverified]`.
- **P4 (A/A Repeatability & Bitwise Replay):** Primary and A/A master seeds pass `108/108` exact $[x]G = Q$ recoveries `[pcc:unverified]`, and `--replay-check` yields a `0`-byte JSON diff on `records/SUMMARY.json`.

## 4. Exact Execution Command
```bash
cargo test --manifest-path research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/Cargo.toml --release
cargo run --manifest-path research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/Cargo.toml --release -- \
  --manifest research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/records/seed-manifest.json \
  --out research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/records/SUMMARY.json \
  --replay-check
```
