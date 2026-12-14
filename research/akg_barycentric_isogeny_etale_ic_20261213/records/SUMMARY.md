# Stage-IV Verification & Six-Rung Pure-IC Summary (`akg_barycentric_isogeny_etale_ic_20261213`)

Every empirical count below carries `[pcc:unverified]`; no speed, leaderboard, or sub-`sqrt(n)` claim is made.

## 1. Functorial Barycentric Magma Isogeny & `Gr(4, W_7)` Transport Panel

| Field $\mathbb{F}_p$ | Kernel $\ell$ | $j(E) \to j(E/G_\ell)$ | Quotient $(a', b')$ | Algebras $\mathfrak{A}_{\phi(P)}$ | $W_7$ Coboundaries | DLog Homomorphism |
|---:|---:|---:|---:|---:|---:|---:|
| $\mathbb{F}_{1009}$ | `3` | `969 -> 684` | `(547, 344)` | `1020` | `4080` | `True` `[pcc:unverified]` |
| $\mathbb{F}_{1009}$ | `11` | `969 -> 943` | `(575, 466)` | `1012` | `4048` | `True` `[pcc:unverified]` |
| $\mathbb{F}_{2017}$ | `23` | `225 -> 1964` | `(462, 150)` | `1955` | `7820` | `True` `[pcc:unverified]` |
| $\mathbb{F}_{2017}$ | `43` | `225 -> 1483` | `(121, 1247)` | `1935` | `7740` | `True` `[pcc:unverified]` |

## 2. Three-Way Algebraic Parity (`3000/3000` Candidates, `0` Failures) `[pcc:unverified]`

| Rung $p$ | `$|\mathcal{B}|$` | `S3_Unfactored` FPM/cand | `S4_Etale_Horner` FPM/cand | `S4_Etale_RemTree` FPM/cand | Horner / RemTree Reduction vs S3 |
|---:|---:|---:|---:|---:|---:|
| `523` | `8` | `2589.5` | `162.6` | `378.0` | `15.93x` / `6.85x` `[pcc:unverified]` |
| `2003` | `12` | `6539.3` | `341.2` | `779.9` | `19.17x` / `8.38x` `[pcc:unverified]` |
| `5003` | `17` | `16423.5` | `651.2` | `1462.6` | `25.22x` / `11.23x` `[pcc:unverified]` |
| `16411` | `25` | `42002.3` | `1359.7` | `2981.7` | `30.89x` / `14.09x` `[pcc:unverified]` |
| `65539` | `40` | `125753.4` | `3389.5` | `7228.1` | `37.10x` / `17.40x` `[pcc:unverified]` |
| `262147` | `63` | `381801.9` | `8182.0` | `17256.5` | `46.66x` / `22.13x` `[pcc:unverified]` |

## 3. Six-Rung 3-Phase Pure-IC Cold Operation Ledger (`240/240` Instances) `[pcc:unverified]`

| Seed | Rung ($p, n, |\mathcal{B}|$) | `$|\mathcal{B}|/\sqrt{n}$` | S3-Arm1 Walks (`FPM`) | S4-Arm2 Horner (`FPM`) | S4-Arm3 RemTree (`FPM`) | S4-Arm4 ConeSimplex Walks (`FPM`) | Arm4 Walk / Cold-FPM Cut vs S3 |
|---|---|---:|---:|---:|---:|---:|---:|
| `primary` | `p=523, n=503, |B|=8` | `0.357` | `51.8` (`136720`) | `60.6` (`13238`) | `61.8` (`26754`) | `12.2` (`11686`) | `4.25x` / `11.70x` `[pcc:unverified]` |
| `primary` | `p=2003, n=1933, |B|=12` | `0.273` | `142.8` (`942448`) | `114.4` (`46856`) | `212.0` (`179624`) | `19.0` (`48569`) | `7.52x` / `19.40x` `[pcc:unverified]` |
| `primary` | `p=5003, n=5011, |B|=17` | `0.240` | `302.2` (`4983337`) | `275.0` (`200543`) | `192.0` (`295814`) | `28.8` (`190239`) | `10.49x` / `26.20x` `[pcc:unverified]` |
| `primary` | `p=16411, n=16339, |B|=25` | `0.196` | `656.0` (`27615954`) | `918.2` (`1335235`) | `661.2` (`2031229`) | `48.4` (`878678`) | `13.55x` / `31.43x` `[pcc:unverified]` |
| `primary` | `p=65539, n=65423, |B|=40` | `0.156` | `1526.6` (`192148940`) | `1865.0` (`6505355`) | `1972.2` (`14460388`) | `85.6` (`10392307`) | `17.83x` / `18.49x` `[pcc:unverified]` |
| `primary` | `p=262147, n=262111, |B|=63` | `0.123` | `5188.8` (`1981678456`) | `5544.8` (`46205053`) | `6906.2` (`119988280`) | `150.8` (`75622735`) | `34.41x` / `26.20x` `[pcc:unverified]` |
| `aa_replicate` | `p=523, n=503, |B|=8` | `0.357` | `59.8` (`158347`) | `43.6` (`9558`) | `50.4` (`21863`) | `12.0` (`9421`) | `4.98x` / `16.81x` `[pcc:unverified]` |
| `aa_replicate` | `p=2003, n=1933, |B|=12` | `0.273` | `120.0` (`792224`) | `113.0` (`46345`) | `143.6` (`121822`) | `22.2` (`52790`) | `5.41x` / `15.01x` `[pcc:unverified]` |
| `aa_replicate` | `p=5003, n=5011, |B|=17` | `0.240` | `206.0` (`3398470`) | `291.4` (`214524`) | `249.0` (`383716`) | `32.4` (`196774`) | `6.36x` / `17.27x` `[pcc:unverified]` |
| `aa_replicate` | `p=16411, n=16339, |B|=25` | `0.196` | `677.4` (`28520029`) | `626.8` (`909419`) | `596.8` (`1833274`) | `37.2` (`654224`) | `18.21x` / `43.59x` `[pcc:unverified]` |
| `aa_replicate` | `p=65539, n=65423, |B|=40` | `0.156` | `1909.4` (`240327946`) | `1519.6` (`5295797`) | `2347.2` (`17209374`) | `62.4` (`7831642`) | `30.60x` / `30.69x` `[pcc:unverified]` |
| `aa_replicate` | `p=262147, n=262111, |B|=63` | `0.123` | `4961.2` (`1894739424`) | `5762.0` (`48015591`) | `4409.6` (`76613661`) | `134.0` (`63958582`) | `37.02x` / `29.62x` `[pcc:unverified]` |
