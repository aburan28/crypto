# Deterministic Verification & Pure-IC Summary (`anassociative_killing_geometry_20261212`)

Every empirical measurement below carries `[pcc:unverified]` until independently replayed; no speed or sub-`sqrt(n)` claim is made.

## 1. Exact Algebraic & Cohomological Checks
- Rational $\mathbb{Q}$ frame recovery & 2-torsion anti-self-duality (`y^2 = x^3 - 2x + 4`): `True` `[pcc:unverified]`
- Scrambled $\mathrm{GL}_2(\mathbb{F}_{1009})$ Clifford spin-sphere & distance-law checks: `50/50` `[pcc:unverified]`
- Exhaustive $E(\mathbb{F}_{1009})\setminus\{\mathcal{O}\}$ global derivation rigidity $\operatorname{Der}_K(\mathfrak{A}_P) = \{0\}$: `1022/1022` `[pcc:unverified]`
- Exhaustive Kodaira–Spencer injection & $W_7$ gauge anomaly vanishing: `1022/1022` `[pcc:unverified]`
- Grassmannian $\operatorname{Gr}(4, W_7)$ collinear vs non-collinear triple checks: `50/50` `[pcc:unverified]`
- 4D tensor derivation rigidity & 3D $\operatorname{Sym}^2(\mathfrak{A}_P)$ chiral closure: `True` / `True` `[pcc:unverified]`

## 2. Four-Curve Stickelberger / Chebotarev 1D-Subalgebra Stratification

| Curve $\mathbb{F}_p$ | $j(E)$ | $j(E^{\mathrm{hor}})$ | Unramified $N$ | 1 Subalg ($1/2$) | 0 Subalg ($1/3$) | 3 Subalgs ($1/6$) | Kummer $z_1, z_0, z_3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathbb{F}_{523}$ | `411` | `387` | `502` | `242` (`0.482`) | `172` (`0.343`) | `88` (`0.175`) | `-0.57, +0.31, +0.37` `[pcc:unverified]` |
| $\mathbb{F}_{1009}$ | `969` | `513` | `1020` | `524` (`0.514`) | `310` (`0.304`) | `186` (`0.182`) | `+0.62, -1.41, +0.95` `[pcc:unverified]` |
| $\mathbb{F}_{2003}$ | `646` | `723` | `1932` | `932` (`0.482`) | `678` (`0.351`) | `322` (`0.167`) | `-1.09, +1.16, +0.00` `[pcc:unverified]` |
| $\mathbb{F}_{5003}$ | `3396` | `4209` | `5006` | `2618` (`0.523`) | `1556` (`0.311`) | `832` (`0.166`) | `+2.30, -2.39, -0.06` `[pcc:unverified]` |

## 3. Multi-Seed 3-Phase Pure Index Calculus Cold Cost Ledger (`90/90` Solves)

| Seed Arm | Rung ($p, n, |\mathcal{B}|$) | `$|\mathcal{B}|/\sqrt{n}$` | Arm 1 Walks (`FPM`) | Arm 2 Walks (`FPM`) | Arm 3 Walks (`FPM`) | Walk Reduction (Arm 2 / Arm 3) |
|---|---|---:|---:|---:|---:|---:|
| `primary` | `p=523, n=503, |B|=8` | `0.357` | `43.0` (`122085`) | `38.2` (`204900`) | `10.8` (`118195`) | `1.13x` / `3.98x` `[pcc:unverified]` |
| `primary` | `p=2003, n=1933, |B|=12` | `0.273` | `174.6` (`1208257`) | `81.8` (`1186019`) | `18.4` (`767736`) | `2.13x` / `9.49x` `[pcc:unverified]` |
| `primary` | `p=5003, n=5011, |B|=17` | `0.240` | `248.2` (`4238168`) | `142.0` (`4541445`) | `33.4` (`5316278`) | `1.75x` / `7.43x` `[pcc:unverified]` |
| `aa_replicate` | `p=523, n=503, |B|=8` | `0.357` | `47.2` (`135416`) | `44.2` (`241919`) | `12.6` (`152592`) | `1.07x` / `3.75x` `[pcc:unverified]` |
| `aa_replicate` | `p=2003, n=1933, |B|=12` | `0.273` | `128.2` (`891788`) | `68.0` (`980628`) | `22.0` (`1068668`) | `1.89x` / `5.83x` `[pcc:unverified]` |
| `aa_replicate` | `p=5003, n=5011, |B|=17` | `0.240` | `328.4` (`5636544`) | `131.8` (`4207853`) | `31.2` (`5134178`) | `2.49x` / `10.53x` `[pcc:unverified]` |
