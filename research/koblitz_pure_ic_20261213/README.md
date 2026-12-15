# Binary Koblitz Curve Pure Index Calculus (`koblitz_pure_ic_20261213`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) investigation of the five highest-ranked open Binary Koblitz Pure Index Calculus leads on strictly ordinary curves `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1` (`j(E_a) = 1 != 0, 1728 mod 2`, `0` group-walk steps, `IC-vs-IC` only). `[pcc:unverified]`

## Quick Replay

```bash
cd research/koblitz_pure_ic_20261213
cargo test --release
cargo run --release --bin koblitz_pure_ic_campaign -- --out /tmp/koblitz_replay.json
cmp -s receipts/koblitz_pure_ic_campaign.json /tmp/koblitz_replay.json
```

## Headline Findings (`receipts/koblitz_pure_ic_campaign.json`, `[pcc:unverified]`)

- **Disjoint Solve Ledger (`[pcc:unverified]`):** **`115/115` disjoint coordinate-only `[d_hat] G == Q` recoveries** (`51` known-order + `58` Order-Free `r = None` Unimodular `Z`-SGE CRT + `6` paired A/A control, `0` walk steps on all `115` recoveries, paired A/A ratio `1.000000`) + `61` separated non-DLP algebraic/density benchmark runs + `4/4` negative eligibility rejections (`9/9` release tests, `0` clippy warnings, `0`-byte bitwise replay in `2.25s`).
- **Track K1 (Exact `E_2`-Free Char-2 `S_4` Collapse & Certified `S_5`):** Proves and verifies `S_4(E_1, E_3, E_4) = (E_3^2 + E_1^2)^2 + (E_3^2 + E_1^2 * E_4) * (E_4 + 1)` (independent of both `E_2` and `a`) alongside exact 5-summand `S_5` vanishing across `n in {11, 13, 17}`; in elementary-symmetric coordinates `(e_1, e_2, e_3)`, `S_4` drops from `input_deg = 6` (`CAP_REACHED`) to `input_deg = 2`, `d_solv = 2`, `22` Macaulay cols, `197..216` word-XORs (honest caveat: enforcing `e_k in Sym^k(V)` for general `V` re-introduces symmetric-power relations).
- **Track K2 (`2E`-Coset Trace Confinement `Tr(x) = a`):** Retains **`100.00%`** (`90/90..992/992`) of `S_3` roots inside `2E_a` vs `48.39%..64.44%` unaligned (`1.55x..2.07x` lift across `n = 13..41`), translating into **`1.23x..1.58x` faster algebraic `S_3` harvesting** and **`1.080x..1.385x` lower cold E2E FPM** on `n = 23..37` (`945,537 -> 682,616` FPM at `n = 37`, `28`-bit `r = 230,603,167`).
- **Track K3 (Type-II ONB vs Polynomial Basis & `ECC2K-130` `n = 131` Density Audit):** Certifies exact `d_solv = 2` invariance across `n in {11, 23, 29, 41}` and resolves the `ECC2K-130` (`n = 131`, `2n + 1 = 263` prime, `261` ONB-II complexity) basis control: on `ell in {16, 24, 33, 44, 65}`, wrap-free polynomial multiplication has **`0.504x..0.516x` the quadratic term count of ONB-II** (`1,089` terms across `65` eqs vs `2,145` terms across all `131` eqs at `ell = 33`), showing ONB-II is ~`1.97x` denser on prefix/cyclotomic windows.
- **Track K4 (Target-Free Relative Macaulay Reuse & Fixed-`n` Surplus Separation):** Precomputing the reduced basis of `S_3(x_1, x_2, u) = 0` once (`13` pivots, `15` XORs) cuts both online and cold XOR work **`2.51x..3.93x`** across `16` unseen targets (`n in {11, 13, 17}`, `16/16` verdict parity).
- **Track K5 (`2n`-Fold Frobenius-Orbit Folding & Order-Free CRT):** Orbit folding collapses LA `fmul` **`71.94x..99.86x`** and cold E2E FPM **`22.67x..32.59x`** (`n = 19, 23`, reaching `40.42x` with `Trace2E` at `n = 23`: `1,922,270 -> 47,554` FPM); `b = 8` Block Wiedemann cuts `n = 37` sequential `SpMV` passes `1.964x` (`387 -> 197`); Order-Free (`r = None`) `Z`-SGE CRT certifies `r = 262,543` (`n = 19`, `31.97x` `K = 32` amortization) and `r = 4,196,903` (`n = 23`).

See [`PROTOCOL.md`](PROTOCOL.md) and [`RESULTS.md`](RESULTS.md) for full tables.
