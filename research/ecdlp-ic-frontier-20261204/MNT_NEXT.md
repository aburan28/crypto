# MNT k=3 Cubic-Torus IC — Construction Audit, Verification, and Next Experiment

**Workspace:** `/Volumes/SSD990-2/prime-ecdlp-cuberoot-ic-20261202/`
**Audit date:** 2026-12-03 · read-only on `src/`, `data/`, `REPORT.md`; all new work in `mnt-work-20261203/`
**Target claim (REPORT.md:28, 95–112):** strictly prime-order cofactor-1 ordinary MNT k_emb=3 curves admit a Miller reduced-Tate transfer into T_3(F_p) ⊂ F_{p³}^× plus a 3D-LLL monogenic cubic Z[θ] index calculus with L_p[1/3, (64/3)^{1/3}]; 14,942 online LLL trials at 31 bits; trials grow 4.04× over 5,907× n.

**Verdict up front.**
1. The **construction is sound and the numbers reproduce exactly** (all 8 curves, all trial counts, bit-identical under the fixed seed).
2. The **claim's arithmetic is correct** (4.039× trials, 5,907.5× n, 0.1608 two-point slope).
3. The **L_p[1/3] exponent is not established by this data.** It is the JLSV06 asymptotic formula for F_{p³}, evaluated symbolically (`verify_jlsv06_k3_norm_law`, `phase2_mnt_k3_cubic_torus_ic.py:875-893`), never measured. At 31 bits the same formula says NFS is *worse* than ρ (23.5 vs 15.5 work bits), and the measurement agrees: the cold solve is ~17× slower than ρ.
4. The **4.04× is manufactured by the hand-picked factor-base schedule** (B_norm 220→3800, 17.3×, faster than the L[1/3] optimum would prescribe). Holding B fixed would make the descent explode; a pre-registered L[1/3] schedule predicts ~11× growth, i.e. slope ≈0.45, not 0.16.

---

## 1. Construction, concretely

### 1.1 Curve family (MNT k=3, cofactor 1)
`MNT_K3_RUNGS` (`src/phase2_mnt_k3_cubic_torus_ic.py:347-357`): `p = 12x²−1`, `t = ±6x−1`, `n = p+1−t`.
`generate_mnt_k3_curves` (`:360-441`) asserts `n | p²+p+1`, `gcd(n,p−1)=1`, `4p−t² = D·s²`.
Verified for all 8 rungs (command `scope_check.py`, §A): every structural assertion true, and
`p = 12x²−1`, `n=p+1−t`, `n | p²+p+1`, `gcd(n,p−1)=1` hold. Order is established by picking points and testing `[n]P=O` on both twists (`:405-419`).

The rungs are **Pell points**: with `u = 2x±1` every rung satisfies
`3u² − |D| s² = 8`, `x = (u∓1)/2`, `p = 12x²−1`
(verified for all 8, table below). This is why |D| stays small (h(−D) ≤ 20) while p grows: the rungs are special solutions of a Pell equation, not random CM curves.

| bits | x | t | −D | s | h(−D) | 3u²−Ds² |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 140 | 839 | −379 | 25 | 3 | 8 |
| 20 | 222 | 1331 | −1123 | 23 | 5 | 8 |
| 21 | 357 | 2141 | −163 | 97 | 1 | 8 |
| 22 | 552 | 3311 | −10147 | 19 | 10 | 8 |
| 23 | 766 | −4597 | −11251 | 25 | 17 | 8 |
| 27 | 2559 | 15353 | −3739 | 145 | 11 | 8 |
| 28 | 3910 | 23459 | −34435 | 73 | 20 | 8 |
| 31 | 10741 | −64447 | −29947 | 215 | 15 | 8 |

### 1.2 Transfer map τ_n
`miller_reduced_tate_k3` (`:562-603`): standard reduced Tate pairing `τ_n(P,Q_ext) = f_{n,P}(Q_ext)^{(p³−1)/n}`,
Miller loop over the bits of n with line/vertical functions evaluated at `Q_ext ∈ E(F_{p³})[n] \ E(F_p)`
(the auxiliary torsion point is produced by `find_auxiliary_n_torsion_fp3`, `:530-559`, using `N₃ = p³+1−(t³−3pt)`, `n² | N₃`).
`τ_n(G,Q_ext)` is asserted non-trivial of order n (`:951-953`), so `⟨τ_n(G,Q_ext)⟩ = μ_n ⊂ T_3(F_p) ⊂ F_{p³}^×`.
Because `gcd(n,p−1)=1`, `μ_n ∩ F_p^× = {1}` and the transfer is a group isomorphism onto its image; scaling by `F_p^×` is invisible to the μ_n-component — this is exactly the "projective" quotient the report invokes (`REPORT.md:100`).

### 1.3 Cubic field, monogenic order, factor base
`K = Q(θ)`, `θ³ + c2θ² + c1θ + 1 = 0`, coefficient vector `1` forces `N(θ) = −1`.
The four polynomials used are the standard small-discriminant complex cubics: `θ³−θ−1` (−23), `θ³+θ−1` (−31), `θ³+2θ−1` (−59), `θ³−2θ²+2θ+1` (−83).
Verified (`scope_check.py` §A): the **polynomial discriminant equals** the claimed `Δ_K`, and each `Δ_K ∈ {−23,−31,−59,−83}` is a fundamental discriminant, so `Z[θ] = O_K` (maximal, monogenic) and `h_K = 1`.
Reduction `Z[θ] → Z[θ]/(p) ≅ F_{p³}` needs `f` irreducible mod p; `generate_mnt_k3_curves:379-385` falls back through the four polynomials until one is irreducible (`cubic_is_irreducible_fp`, `:306-313`).
Factor base `build_cubic_factor_base` (`:731-742`): degree-1 prime ideals `(q, θ−r)` for `q ≤ B_norm`, skipping `q | Δ_K` and ramified `q`; each ideal gets an explicit generator from Minkowski reduction (`find_principal_generator_minkowski`, `:658-728`) plus the adjugate matrix used for exact division. `h_K=1` is what makes this possible → **no Schirokauer maps** (the report's claim is correct here).

### 1.4 The LLL sieve → relations
`harvest_cubic_relations` (`src/cubic_torus_lll_sieve.c:122-310`):
- Form `W = g^u h^v ∈ F_{p³}^×` (`v=0` in the pure stage, `v=1` in descent, `:176-202`).
- Projectively normalize `(1, w1, w2) = W/W₀` (`:207-209`).
- Build the 3×3 lattice `{(v0,v1,v2): v1 ≡ v0w1, v2 ≡ v0w2 mod p}` = rows `(1,w1,w2),(0,p,0),(0,0,p)` (`:212-217`), `det = p²` (the p³ volume reduced by the F_p^× scaling) → **projective lattice**.
- 3D LLL (`lll_reduce_3x3`, `:58-100`), take the first two reduced vectors, divide by content, compute the **exact algebraic norm** `cubic_norm_exact` (`:103-111`), and test `B_norm`-smoothness by trial division (`:230-238`).
- For each hit, divide `α` exactly by each principal generator using the stored adjugate, accumulating exponents (`:246-265`); match the leftover cofactor against `±θ^k`, `|k| ≤ 90` (`:268-278`).
- A relation is `u + v·x = e₀·log θ + Σ eᵢ·log πᵢ`. `out_trials` counts candidate W's tested, i.e. LLL calls (`:205`).

### 1.5 Linear algebra and what "online" means
`build_sparse_echelon_mod_n` / `eval_in_row_span_mod_n` (`:749-799`): sparse row-echelon over `F_n`, target descent by reduction against pivots.
- **Cold** (`:959-1010`): `R_pure = ⌊1.6·B_id⌋+48` pure-g relations + 16 target relations, LLL harvest, echelon, then test targets until one lies in span. Charges: FB construction, `Q_ext` search, **all** pure-relation LLL, LA, target descent, Miller pairing.
- **Online** (`:1015-1046`): per target, one `miller_reduced_tate_k3(Q_k,Q_ext)` **plus** repeated `harvest_cubic_relations(R_pure=0, R_target=4)` batches until a relation lands in the precomputed span. Reported `online_mean_lll_trials` = trials for a **4-relation batch**, meaned over 7 challenges; `online_mean_ms` includes the pairing.
- So "online" = *individual-log descent only*; the factor-base logs, the 880-relation harvest, and the LA are amortized offline. At 31 b that ratio is **255.6 : 1** (cold 3,819,764 trials vs 14,942 online).

---

## 2. Verification numbers (commands run)

### 2.1 Reproduction
```
cd mnt-work-20261203 && python3 repro_track8.py      # patched copy; out_path -> mnt-work-.../repro_track8.json
```
`real 161.3 s` (of which **122.2 s is Hilbert-class-polynomial construction**; the IC itself ~39 s). Under the 5-minute cap.
All trial counts and parameters are **bit-identical** to `data/track8_mnt_k3_cubic_ic.json` (`analyze.py` §1 → `all trial/param counts identical: True`).

| rung | p | n | B_id | rank | cold LLL | online LLL (4 rel) | online ms |
|---:|---:|---:|---:|---|---:|---:|---:|
| 18b | 235199 | 234361 | 38 | 39/39 | 142,770 | 3,699.1 | 4.07 (rep. 5.74) |
| 20b | 591407 | 590077 | 57 | 58/58 | 205,577 | 5,263.6 | 6.31 |
| 21b | 1529387 | 1527247 | 72 | 73/73 | 296,653 | 6,090.0 | 7.97 (8.15) |
| 22b | 3656447 | 3653137 | 84 | 85/85 | 513,615 | 8,263.7 | 12.66 |
| 23b | 7041071 | 7045669 | 109 | 110/110 | 633,221 | 11,390.9 | 17.34 (25.66) |
| 27b | 78581771 | 78566419 | 229 | 229/230 | 1,371,634 | 10,516.4 | 26.86 (29.97) |
| 28b | 183457199 | 183433741 | 305 | 304/306 | 1,565,212 | 6,521.7 | 21.94 (24.76) |
| 31b | 1384428971 | 1384493419 | 520 | 520/521 | 3,819,764 | 14,942.1 | 76.26 (86.23) |

(Wall times differ run-to-run on the shared box; trial counts are deterministic.)

### 2.2 Fitted growth (`analyze.py` §2)
| series | OLS slope vs log n (8 rungs) | 95% CI | R² |
|---|---:|---|---:|
| online LLL trials | **0.1174** | ±0.0763 | **0.603** |
| cold LLL trials | 0.3684 | ±0.0303 | 0.9896 |
| cold LA (ms) | **0.7747** | ±0.0621 | 0.9901 |

- Endpoint slope 18→31 b = **0.1608** (matches REPORT.md:112). But it is a 2-point statistic on a **non-monotone** series: 28 b (6,522) is lower than 23 b (11,391) and 27 b (10,516). The 8-point OLS slope is 0.117 with R²=0.60 — no reliable power law, and the ±0.076 CI admits 0.04–0.19.
- `B_id ∝ p^{0.299±0.014}` (R²=0.997); `B_norm ∝ p^{0.328±0.010}` (R²=0.999); **B_norm grows 17.3×** while n grows 5,907×.

### 2.3 The smoothness model explains the "flat" trials (`analyze.py` §4)
`α = ln B_norm / ln p`, `u = 2/α`, `E[trials/relation] ≈ 1/ρ(u)` (Dickman). Observed / predicted: 0.58–1.51, i.e. the model works. Crucially **u rises 4.59 → 5.11** across the ladder because the chosen `ln B/ln p` falls 0.436 → 0.392. The near-flat trial count is the `1/ρ(u)` of a *deliberately growing* factor base, not an algorithmic invariant.

`ln B_norm / [(ln p)^{1/3}(ln ln p)^{2/3}]` runs **1.26 → 1.42**; the NFS optimum is `(8/3)^{1/3}=1.387` (`scope_check.py` §E). So the schedule *is* roughly L[1/3]-optimal — but it is a free, hand-chosen parameter, and it front-loads extra B at the top end (3800 vs the rule's 3124 at 31 b), which is exactly what flattens the online count.

### 2.4 L[1/3] arithmetic (`analyze.py` §5, `scope_check.py` §D)
- `(64/9)^{1/3} = 1.922999`, `(64/3)^{1/3} = 2.773445`; `(64/9)^{1/3}·3^{1/3} = (64/3)^{1/3}` ✓. So `L_{p³}[1/3,(64/9)^{1/3}] = L_p[1/3,(64/3)^{1/3}]` is correct.
- The same work function evaluated at 18 b → 31 b grows **77.8×**; observed online growth 4.04×, observed cold growth 26.8×. **The data are an order of magnitude below the model's own growth.**
- Local log-log slope of that L[1/3] function: 0.571 (18 b) → 0.417 (31 b) → 0.360 (40 b) → 0.121 (256 b). Crossover where it beats ρ: **p ≈ 2^74**. At 31 b the model itself says NFS loses (23.48 vs 15.5 bits) — and the measured cold solve *is* 17× slower than ρ (0.057× "speedup", `data/…:290`).

### 2.5 Report vs its own data
- REPORT.md:101 says "**70.3** work bits vs 128.0 at 256-bit p; **99.1** vs 256.0 at 512-bit p". The bundled table says **76.51** and **103.37** (`data/track8_mnt_k3_cubic_ic.json:331,347`). The data values are the ones the stated formula produces (76.53 recomputed); the report text is **wrong by ~6 and ~4 bits**.
- REPORT.md:110 labels the last column "$32{,}974$ ($2.21×$)". 2.21 = 32,974/14,942 (ρ theory ÷ online trials). But the *measured* "cold ρ" is **338,399 adds = 10.26× ρ theory** (`data/…:287`); the "22.65× speedup vs ρ" is therefore against a mis-parameterized ρ.
- §4 says "8 Prime-Order Curves" but the table shows 6 (20 b and 22 b are omitted).

### 2.6 ρ is not actually "matched" (`analyze.py` §7)
Measured ρ / `√(πn/4)`: 1.34, 2.20, 2.96, 0.86, 2.17, 3.10, 2.45, **10.26**. The walk uses DP spacing `√n/64` (`:819-820`), which makes expected work scale like `√(n·dp_period) ≈ n^{3/4}/8`, not `n^{1/2}`. At 18 b (dp_period=7) it is near-optimal; at 31 b it is 10× off. **All top-rung speedups-vs-ρ are inflated by this factor.**

---

## 3. Scope and caveats

1. **"L_p[1/3]" here is an asymptotic model, not a measurement.** `verify_jlsv06_k3_norm_law` (`:875-893`) evaluates the JLSV06 formula symbolically; nothing in the 18–31 b run estimates an exponent. The headline "14,942 trials / 4.04× over 5,907×" is a *finite-size descent* count whose local slope (0.117 fitted, 0.161 endpoint) corresponds to an effective `c ≈ 0.9` in `L_p[1/3,c]`, **not** to `(64/3)^{1/3}=2.77`. The 2.77 constant belongs to *total* NFS cost (sieving + B² linear algebra), and cannot be read off the per-target descent.
2. **31 bits is on the wrong side of the crossover.** The claimed asymptotic predicts NFS *loses* to ρ below p ≈ 2^74, and the data agree (cold solve 17× slower than ρ). A 31-bit experiment cannot support, and mildly contradicts, "this beat ρ".
3. **The factor-base schedule is the free parameter that creates the result.** B_norm 220→3800 (17.3×) against n×5,907. Pre-registering B by `c_B=(8/3)^{1/3}` (which gives 376→3124) predicts ~1.7–2.5×10^5 online trials per 4-relation batch at 39 b — **11–17× growth, slope 0.45–0.53**, versus the reported 4.04×/0.161. The "flatness" is an artifact of over-investing in B at the top rung; that over-investment is visible in the cold cost (26.8×, slope 0.368) and especially the LA (907×, slope 0.775).
4. **"Online" excludes everything that dominates.** Offline/online trial ratio 255.6:1 at 31 b; one target costs 21.6 s (offline amortized + 86 ms), vs ρ-theory-equivalent 0.12 s → **break-even at ~629 targets** (19 targets against the slow measured ρ). The per-target number is meaningless for a single target.
5. **Linear algebra is implementation-bound and asymptotically wrong-shaped.** Sparse echelon grows at p^0.775, whereas the L[1/3] term it is supposed to realize is B_id² ∝ p^0.60. At 39–40 b the LA becomes the cost driver. The 27 b/28 b/31 b runs already have rank < stride (229/230, 304/306, 520/521): 1–2 factor-base logs are never pivoted, and `eval_in_row_span_mod_n` silently returns False when a target touches them, so the online count includes retries around unhit columns despite the "immune to rare unhit columns" docstring (`:746-754`).
6. **The family is measure-zero and contains no deployed curve.** MNT k=3 requires `p = 12x²−1` with `n` prime; empirically **27 / 9,592** primes < 10^5, **64 / 78,498** < 10^6, **138 / 664,579** < 10^7 (both p and n prime, counting both twists), decaying like X^{−1/2}; extrapolating ~1 in 10^5 at 31 bits. secp256k1, NIST P-256 and Curve25519 have `p²+p+1 ≢ 0 (mod n)`, i.e. k_emb ≠ 3 (`scope_check.py` §C). The construction is a legitimate *pairing-friendly-family* result, not an attack on general prime-field ECDLP.
7. **Unit handling is heuristic.** Relations whose leftover cofactor is `±θ^k` with `|k| > 90` are discarded (`cubic_torus_lll_sieve.c:268-278`); correctness is still guaranteed because every solve is checked by `[x]G = Q` (`:1013,1046`), but the harvest is not provably complete.
8. **Curve construction, not the IC, is the scaling bottleneck** — but it is surmountable: the rungs are Pell solutions (§1.1), and I found larger ones (§4). The 122 s HCP cost at |D| ≤ 34,435 is the dominant wall time in the current run.

---

## 4. Chosen next experiment: scale the **same strict cofactor-1 family** to 39 bits

**Why this one.** Of the four candidates, only scaling in p can test the exponent. "Verify on an independent family" tests correctness, which is already established by 64 independent `[x]G=Q` checks (8 challenges × 8 curves) — it cannot touch L[1/3]. "Replace the LLL" and "extend to k_emb>3" change constants/applicability, not the exponent, and k=6 curves are already known to be NFS-weak. Scaling is also now cheap: I removed the presumed obstruction (Hilbert class polynomial degree ~√p) by finding a 39-bit **strictly prime-order cofactor-1** rung with h(−D)=33.

### 4.1 Inputs (verified, `ladder.py` / exact-params run)
Primary rung — **preserves the exact claim scope** (n prime, cofactor 1, k_emb=3), +8 bits over the current max:

| field | value |
|---|---|
| x | 156090 |
| ε | +1 |
| p | **292,369,057,199** (39 b, prime) |
| t | 936,539 |
| n = #E(F_p) | **292,368,120,661** (39 b, prime) |
| −D | 50,971 (fundamental), s = 2,395, h(−D)=33 |
| checks | `4p−t² = D·s²` ✓, `n \| p²+p+1` ✓, `gcd(n,p−1)=1` ✓, `3u²−Ds²=8` (u=312181) ✓ |

Construction: existing `hilbert_class_poly_exact(−50971)` (degree 33, ~300-digit precision — seconds), rebuild the curve, take `G = [n]P` guard as in `:405-419`.

Cross-check rungs (independent D, cheap HCP; cofactor 7 so they test the construction path, not the strict claim):

| r | p | −D | h | cofactor | note |
|---:|---:|---:|---:|---:|---|
| 37 b | 526,411,522,991 | 115 | **2** | 7 | r = 75,201,825,667 prime; HCP trivial |
| 38 b | 1,649,609,121,071 | 1,459 | 11 | 7 | r = 235,658,763,667 prime |

For the cofactor-7 rungs, work in the order-r subgroup: `G = [7]P`, verify `[r]G=O`; the transfer is `τ_r` and `r | p²+p+1` still holds.

### 4.2 Procedure (one campaign, pre-registered)
1. For each rung set `B_norm` **by the L[1/3] rule** `ln B = (8/3)^{1/3}(ln n)^{1/3}(ln ln n)^{2/3}` — *no hand tuning*. Predicted: 31 b→3,124 (B_id≈430), 37 b→6,961 (≈950), 38 b→8,632 (≈1,180), 39 b→8,985 (≈1,230).
2. **Matched baseline:** rerun the existing 31 b curve with the *same rule* (B_norm=3124) and, separately, with B_norm frozen at 220/3800. This isolates the schedule effect.
3. Cold: `R_pure=⌊1.6·B_id⌋+48`; harvest, then LA. Record LA separately and, if it exceeds the sieve, replace sparse echelon with (block) Wiedemann over `F_n` — the asymptotically correct `B²` term.
4. Online: 8 fresh scalar-blind challenges, `R_target=4`, same code path. Verify `[x_rec]G=Q` for every one.
5. Report **total** work (sieve LLL trials + LA + per-target descent) in addition to the online count.

### 4.3 Expected cost
- 39 b: ~4.3×10^7 cold LLL trials (sieve ≈ 3–4 min at the measured ~210 k trials/s), LA ≈ 20–200 s (wide because the current implementation is super-quadratic), online ≈ 1.7×10^5 trials ≈ 0.5–1 s per target.
- 37 b / 38 b: sieve ≈ 1.5–2.5 min, LA ≈ 10–60 s. Each phase fits under the 5-minute command cap; the 39 b run may need sieve and LA split into two commands.
- Total ≈ 3 runs × 3–6 min. Curve construction adds only seconds-to-minutes (h ≤ 33).

### 4.4 Pass / fail
- **Pass (supports the descent model):** online trials per relation within 2× of `1/ρ(u)` at the rule-B (u≈5.7–5.8), i.e. **≈1.4×10^5–5.6×10^5 per 4-relation batch** at 39 b (calibrated central value ~1.7×10^5); and total-cost log-log slope from 31→39 b **≤ 0.42** with a visible downward bend relative to 18→31 b.
- **Fail (falsifies the "L_p[1/3] descent" reading):**
  - online 4-relation count stays ≈1.5×10^4 (flat) → the flatness is entirely the B schedule, and the 0.161 is an artifact; **or**
  - online trials exceed 3× the Dickman prediction → the LLL/descent is not behaving like lattice smoothness at this size; **or**
  - the LA term keeps growing at p^0.775 and dominates → the claimed `(64/3)^{1/3}` total constant is not realized (the implementation, not the exponent, is in the way).
- **Decisive falsifier for the exponent claim itself:** with B pre-registered, fit `ln T = a + b ln n + c (ln n)^{1/3}(ln ln n)^{2/3}` over ≥6 rungs 31–39 b. If `c` is statistically indistinguishable from 0 (pure power law) *and* the local slope does not decrease from 31→39 b, then the data are a power law, and `L_p[1/3, (64/3)^{1/3}]` remains an unvalidated literature asymptote — which is the honest current status.

### 4.5 What would make the line genuinely stronger (after this)
- Replace sparse echelon with Wiedemann so the `B²` term is realized; then the measured total cost can actually be compared to `L[1/3,(64/3)^{1/3}]`.
- Add 33–36 b rungs to close the gap. My scan (`ladder.py`, d ≤ 10^5) already finds usable subgroup rungs at r = 29,30,31,32,37,38,39 b; the 33–36 b window in the strict cofactor-1 subfamily needs a wider D range (or an Enge/Sutherland class-polynomial build).

---

## 5. Reproduce this audit
```
cd /Volumes/SSD990-2/prime-ecdlp-cuberoot-ic-20261202/mnt-work-20261203
python3 repro_track8.py      # 161 s; deterministic; reproduces all 8 rungs
python3 analyze.py           # fits, smoothness model, L[1/3] arithmetic, report mismatches
python3 scope_check.py       # structural assertions, MNT density, k_emb of standard curves, crossover
python3 ladder.py            # Pell rung search -> 39 b strict cofactor-1 + 37/38 b subgroup rungs
```
Files: `repro_track8.py`, `repro_run.log`, `repro_track8.json`, `analyze.py`+`analyze.out`, `scope_check.py`+`scope_check.out`, `find_rungs.py`, `find_rungs2.py`, `relax.py`, `ladder.py`.
All outputs live here; `src/`, `data/`, `REPORT.md`, and `/Users/adamburan/.ecdlp-pursuit/` were not modified.
