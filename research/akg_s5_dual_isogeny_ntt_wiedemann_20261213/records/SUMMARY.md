# Stage-V Verification & 22-Bit Pure-IC Summary (`akg_s5_dual_isogeny_ntt_wiedemann_20261213`)

Every empirical count below carries `[pcc:unverified]`; no speed, leaderboard, or sub-`sqrt(n)` claim is made.

## 1. Enveloping Simplicity `Env(A_P) = gl_2(K)` & Dual Barycentric Magma Isogeny `[3]`
- Curve $E_{1009}^{(1,18)} : y^2 = x^3 + x + 18/\mathbb{F}_{1009}$ (`j = 117`): `1043/1043` simple (`2` on $X=0$ fiber), `1042` Killing–Clifford doublings, `4140/4140` dual-composition algebras across `4` cyclic order-3 subgroups `[pcc:unverified]`.

## 2. 2-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover (`4032/4032` 3-Way Parity, `0` Failures) `[pcc:unverified]`

| `$|\mathcal{B}|$` | Batch $M$ | Monic Horner FPM/leaf | Schoolbook RemTree FPM/leaf | 2-Prime NTT+Newton RemTree FPM/leaf | NTT vs Schoolbook / Horner |
|---:|---:|---:|---:|---:|---:|
| `32` | `64` | `32.0` | `44.4` | `44.4` | `1.00x` / `0.72x` `[pcc:unverified]` |
| `64` | `128` | `64.0` | `85.5` | `85.5` | `1.00x` / `0.75x` `[pcc:unverified]` |
| `128` | `256` | `128.0` | `166.5` | `333.2` | `0.50x` / `0.38x` `[pcc:unverified]` |
| `256` | `512` | `256.0` | `327.5` | `505.5` | `0.65x` / `0.51x` `[pcc:unverified]` |
| `512` | `1024` | `512.0` | `648.5` | `706.6` | `0.92x` / `0.72x` `[pcc:unverified]` |
| `1024` | `2048` | `1024.0` | `1289.5` | `933.2` | `1.38x` / `1.10x` `[pcc:unverified]` |

## 3. Six-Rung High-Field 3-Phase Pure-IC Ledger Up to 22-Bit Prime Order (`108/108` Instances) `[pcc:unverified]`

| Seed | Rung ($p, n, |\mathcal{B}|$) | `$|\mathcal{B}|/\sqrt{n}$` | S4-Frozen Walks (`Cold FPM` / `LA Muls`) | S5-Wiedemann Walks (`Cold FPM` / `LA Muls`) | S5-TruncCone Walks (`Cold FPM` / `LA Muls`) | LA Cut / Walk Cut |
|---|---|---:|---:|---:|---:|---:|
| `primary` | `p=5003, n=5011, |B|=17` | `0.2402` | `295.0` (`213647` / `4374`) | `304.7` (`221164` / `3384`) | `71.3` (`237710` / `4124`) | `1.29x` / `4.14x` `[pcc:unverified]` |
| `primary` | `p=16411, n=16339, |B|=25` | `0.1956` | `446.3` (`640405` / `7377`) | `743.3` (`1087523` / `6569`) | `123.0` (`948774` / `7251`) | `1.12x` / `3.63x` `[pcc:unverified]` |
| `primary` | `p=65539, n=65423, |B|=40` | `0.1564` | `1555.3` (`5403657` / `23354`) | `1413.0` (`4912098` / `38568`) | `189.3` (`4545379` / `18802`) | `0.61x` / `8.21x` `[pcc:unverified]` |
| `primary` | `p=262147, n=262111, |B|=63` | `0.1231` | `6998.7` (`58311452` / `119548`) | `5872.3` (`48988246` / `52331`) | `576.7` (`37537334` / `46377`) | `2.28x` / `12.14x` `[pcc:unverified]` |
| `primary` | `p=1048583, n=1048799, |B|=101` | `0.0986` | `12642.3` (`265307471` / `246103`) | `11563.7` (`242281064` / `632881`) | `1110.0` (`260805786` / `129838`) | `0.39x` / `11.39x` `[pcc:unverified]` |
| `primary` | `p=4194319, n=4194599, |B|=161` | `0.0786` | `35637.3` (`1877172372` / `794364`) | `34674.7` (`1825603970` / `353694`) | `3594.0` (`2254674087` / `381762`) | `2.25x` / `9.92x` `[pcc:unverified]` |
| `aa_replicate` | `p=5003, n=5011, |B|=17` | `0.2402` | `319.0` (`232392` / `3942`) | `305.3` (`221797` / `3314`) | `58.0` (`199547` / `5660`) | `1.19x` / `5.50x` `[pcc:unverified]` |
| `aa_replicate` | `p=16411, n=16339, |B|=25` | `0.1956` | `758.0` (`1097347` / `12817`) | `844.0` (`1220970` / `13039`) | `145.7` (`1145617` / `7959`) | `0.98x` / `5.20x` `[pcc:unverified]` |
| `aa_replicate` | `p=65539, n=65423, |B|=40` | `0.1564` | `1601.3` (`5542833` / `31751`) | `1176.0` (`4071779` / `38554`) | `234.3` (`5879607` / `42233`) | `0.82x` / `6.83x` `[pcc:unverified]` |
| `aa_replicate` | `p=262147, n=262111, |B|=63` | `0.1231` | `4469.0` (`37226907` / `89830`) | `4397.3` (`36624137` / `136848`) | `582.3` (`37930130` / `46945`) | `0.66x` / `7.67x` `[pcc:unverified]` |
| `aa_replicate` | `p=1048583, n=1048799, |B|=101` | `0.0986` | `13193.3` (`276768495` / `255238`) | `14814.0` (`310598042` / `139669`) | `1245.3` (`295877423` / `325411`) | `1.83x` / `10.59x` `[pcc:unverified]` |
| `aa_replicate` | `p=4194319, n=4194599, |B|=161` | `0.0786` | `37358.0` (`1968329004` / `916781`) | `31885.3` (`1679573436` / `327395`) | `3632.3` (`2274371506` / `395313`) | `2.80x` / `10.29x` `[pcc:unverified]` |
