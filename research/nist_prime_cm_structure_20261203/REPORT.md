# Complex-multiplication structure of the NIST prime curves P-192, P-224, P-256, P-384, P-521

Study `research/nist_prime_cm_structure_20261203`, 2026-12-03, Claude Code, user request
("assessing the complex multiplication structure of the NIST prime curves in exhaustive details").
Targets are the published FIPS 186-4 / SP 800-186 curves only: public standard parameters, no keys.

**Claim labels.** The arithmetic identities of §3.1–3.2 are pcc claim
[pcc:PCC-20261203-e47c25] (kind `theorem`, five Lean proofs; `pcc verify` passes locally; its standing
is `unverified` until CI signs it on `main`). Every other statement in this report is
`[pcc:unverified]`. Each was produced by the PARI/GP scripts in `gp/` and re-checked by a separate Rust
program, `native/nistcm verify`, written independently of the GP code. The re-check, the controls and the
cross-version agreement are listed in §5.

## 1. Summary

For E: y² = x³ − 3x + b over F_p with n = #E(F_p) prime, the CM structure is fixed by the Frobenius
trace t = p + 1 − n through t² − 4p = f_π² · D_K. Here D_K is the discriminant of K = End(E) ⊗ Q and
f_π = [O_K : Z[π]]. This study computes, certifies and cross-checks the following for all five curves:

- **Complete, certified factorizations of t² − 4p.** Every prime factor carries an ECPP certificate
  (`outputs/certs/`), and each certificate is re-checked step by step by `nistcm verify`. FactorDB lists
  P-384's t² − 4p as only partly factored (status CF), with a 109-digit composite cofactor. GMP-ECM
  split that cofactor here into p30 · p80. The 142-digit cofactor of P-521's n − 1 was also split here, into p25 · p118.
- **D_K and the conductor.** D_K is odd (≡ 5 mod 8) for every curve. f_π = 1 for P-192, P-256, P-384
  and P-521, so for them End(E) = Z[π] = O_K is forced. **P-224 is the only exception: f_π = 3.**
  Four independent detectors place P-224 on the **crater** of its 3-isogeny volcano, so End(P-224) = O_K,
  with [O_K : Z[π]] = 3. A control on the floor curves of the same volcano confirms that the detectors
  can tell the two levels apart. The whole volcano was mapped: 2 crater curves and 6 floor curves.
- **No small endomorphisms.** Every non-integer endomorphism has degree at least (1 + |D_K|)/4, and
  the bound is attained. That is 2^−3.5·p for P-224 and between 2^−0.06·p and 2^−0.02·p for the other
  four curves. No curve has an endomorphism of small degree, so GLV-type decompositions are impossible.
  |D_K| has between 194 and 523 bits.
- **Class groups.**
  - Genus theory gives the 2-rank of Cl(O_K) as 3, 6, 4, 2 and 5. The Rédei matrix gives the 4-rank as
    0, 0, 0, 2 and 1.
  - The full 2-Sylow subgroups, computed without GRH (§3.4), are (Z/2)³, (Z/2)⁶, (Z/2)⁴, Z/8 × Z/4 and
    Z/4 × (Z/2)⁴. So the exact power of 2 dividing h is 8, 64, 16, 32 and 64, for P-384 and P-521 too.
  - log₂ h(O_K) ≈ 94.04, 108.12, 126.87, 189.48 and 259.05. These come from Euler products for
    L(1, χ) over primes up to 10⁷; across cut-offs 10⁴ … 10⁷ each moves by at most 0.005 in log₂ h.
    Unconditional bounds are not tight here. The GRH bounds of Lamzouri–Li–Soundararajan (2015)
    put each value in an interval about 8 bits wide.
  - Exact class groups, assuming GRH (§3.4): Cl(O_K) ≅ Z/5082204085582720084312246686 × (Z/2)² for P-192
    and Z/10995362180833974556341660393090 × (Z/2)⁵ for P-224, and for P-256
    Cl(O_K) ≅ Z/19396695621463306349085143409315862462 × (Z/2)³, with h = 155173564971706450792681147274526899696
    (log₂ h = 126.87; 4.8 h of CPU). P-384 and P-521 are out of reach (§7). P-521's D_K has 158 digits,
    more than the 154-digit record reported for CSI-FiSh (2019).
  - Without GRH, each of these groups is a subgroup of Cl(O_K), so h(O_K) is a multiple of the computed h
    (§3.4). The proof combines forms of exact order e with the genus-theory 2-rank, and it is re-checked
    in Rust. Only the equality h(O_K) = computed h uses GRH.
- **Galois structure mod ℓ.**
  - For ℓ ≤ 23 and every ramified ℓ < 100, the factor-degree pattern of Φ_ℓ(j, X) and of the division
    polynomial ψ_ℓ is predicted from the matrix of π on O/ℓO. The predictions match the observations in
    all 48 cases.
  - P-224 is again special at ℓ = 3. π ≡ −1 modulo 3·End(E), so all four 3-isogenies are F_p-rational
    and E(F_p)[3] = 0. The quadratic twist has full rational 3-torsion, and E(F_{p²}) ⊇ E[3].
- **Extension and twist groups.**
  - The structure E(F_{p^k}) ≅ Z/g_k × Z/(N_k/g_k) is given for k ≤ 24 by Lenstra's theorem
    (π^k − 1 in End(E)) and checked on random points for k = 2.
  - The twist orders are fully factored. Their largest prime factors have 95 bits (P-192), 118 (P-224),
    241 (P-256), 385 (prime twist, P-384) and 461 (P-521).
  - The embedding degrees are (n − 1)/10, /3, /3, /14 and /4. They were proved exact from the complete,
    certified factorization of n − 1 [pcc:unverified].
- **Corrections to earlier repository notes.** `docs/guides/P256_PROPERTIES.md` §2 left a 216-bit
  cofactor of P-256's t² − 4p unfactored. It splits as p25 · p41 (both primes certified), so f_π = 1.
  That section's class-number formula √|D|·log|D|/π is an upper-bound shape, not an estimate. The
  measured log₂ h is ≈ 126.87, not "≈ 2¹²⁵" (§6).

None of these features is claimed to be unusual for a random curve. That would be a comparative claim,
which needs a controlled experiment against a null population (skill `controlled-experiment`). This
report is descriptive and exact, except where it says otherwise.

## 2. Method and tools

| step | tool | output |
|:--|:--|:--|
| parameters: FIPS 186-4 values from `docs/curves/standards/parameters.json`, cross-checked field by field against `openssl ecparam -param_enc explicit -text` (OpenSSL 3.0.13), G on the curve, ANSI X9.62 seed check b²c ≡ −27 (mod p) with c from SHA-1 of the seed | `native/nistcm params` (Rust) | `outputs/params.json`, `gp/params.gp` |
| factor t² − 4p, p + 1 + t, n − 1 | PARI `factor`, GMP-ECM 7.0.5, FactorDB (hints only) | `gp/factor_hints.gp`, `logs/` |
| certify every prime factor (ECPP; BPSW below 2⁶⁴) and every product | PARI `primecert` | `outputs/certs/` |
| D_K, f_π, End(E), splitting, Galois action, genus/Rédei, L(1,χ), Lenstra, twist, minimal norm | `gp/cm_structure.gp` (gp 2.15.4) | `outputs/cm_structure.json` |
| embedding degree from certified n − 1 | `gp/embedding.gp` | `outputs/embedding.json` |
| exact class group (GRH) | `native/classgroup.c`: C driver for PARI 2.19.1's `quadclassunit`, built by `native/classgroup.sh`; `gp/classgroup.gp` (gp 2.15.4) for P-192 as a cross-version check (§3.4 states whether it finished); control `gp/classgroup_control.gp` | `logs/native_classgroup_*.jsonl`, `logs/gp_classgroup_P-192.jsonl`, `outputs/classgroup_control.json`, `outputs/classgroup_provenance.txt` |
| unconditional subgroup of Cl(O_K) | `gp/classgroup_certify.gp` (gp 2.15.4); re-checked by `native/nistcm verify` | `outputs/classgroup_certificates.json`, `outputs/independent_verification.json` |
| 2-Sylow subgroup of Cl(O_K), all five curves, no GRH | `gp/two_sylow.gp` (gp 2.15.4: `qfsolve`, `qfbred`); re-checked by `native/nistcm verify` | `outputs/two_sylow.json` |
| feasibility of the P-384 and P-521 class groups | threading test, `gp/classgroup_extrapolate.gp` | `logs/classgroup_feasibility.txt` |
| P-224 floor/crater control; full 3-volcano | `gp/controls.gp`, `gp/volcano3.gp` | `outputs/controls.json`, `outputs/p224_volcano3.json` |
| independent re-check of everything above | `native/nistcm verify` (Rust, num-bigint) | `outputs/independent_verification.json` |
| certificate tamper tests, 13 negative controls | `native/nistcm tamper`, `native/negative_controls.sh` | `outputs/tamper_tests.json`, `outputs/negative_controls.txt` |
| arithmetic identities in Lean 4 (core only, `decide`) | `gp/lean_emit.gp` → `lean/NistCMIdentities.lean`, `tools/lean/proof-gate.sh` | `outputs/lean_receipt/`, `outputs/lean_negative_control.txt` |
| figures and this report's tables (layout only, from JSON) | `plot.py`, `report/build.py` (matplotlib, pandoc, typst) | `figures/`, `REPORT.md`, `report/REPORT.pdf` |

**Language rule.** A first pass used Python and cypari2 (PARI 2.19.1). It was replaced the same day by
the native path above, to follow AGENTS.md "Implementation language: no Python". The first pass is kept,
unchanged, in `superseded_python/`. All of its invariants agree exactly with the native outputs
(`superseded_python/README.md`). Python is used only to draw the figures and lay out this report.

**Seeds.** The only randomness is the random points used in the group-structure checks (`struct_ok`,
24 points per check) and the internal choices of PARI's `quadclassunit`. Both use `setrand(20261203)`;
see docs/experiment-seeds.md. All other results are deterministic.

**Point counts.** n is taken from the standard and proved to equal #E(F_p) in two steps: n is prime by
ECPP, and [n]G = O with G ≠ O. Then n divides #E. Since n² > 16p, Hasse's interval contains only one
multiple of n [pcc:unverified].

## 3. Results

### 3.1 Parameters and Frobenius traces

| curve | OpenSSL | log₂p bits | trace t = p + 1 − n | bits t | t/(2√p) | p mod 8 | t mod 8 | params ✓ |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | prime192v1 | 192 | `31607402316713927207482677199` | 95 | 0.1995 | 7 | 7 | yes |
| P-224 | secp224r1 | 224 | `4733100108545601916421827343930821` | 112 | 0.4558 | 1 | 5 | yes |
| P-256 | prime256v1 | 256 | `89188191154553853111372247798585809583` | 127 | 0.1311 | 7 | 7 | yes |
| P-384 | secp384r1 | 384 | `1388124618062372383606759648309780106643088307173319169677` | 190 | 0.1106 | 7 | 5 | yes |
| P-521 | secp521r1 | 521 | `657877501894328237357444332315020117536923257219387276263472201219398408051703` | 259 | 0.1255 | 7 | 7 | yes |

t/(2√p) is the trace as a fraction of the Hasse bound. Every trace is odd and positive, and t ≢ 0 (mod 3)
except for P-521.

### 3.2 The Frobenius discriminant, D_K and f_π

| curve | bits \|t²−4p\| | t² − 4p = −(…) (pN = N-digit prime, all ECPP-certified) | f_π | bits \|D_K\| | D_K mod 8 | ω(D_K) | log₂\|D_K\| − log₂p |
|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 194 | 5 · 11 · 31 · p56 | 1 | 194 | 5 | 4 | +1.941 |
| P-224 | 226 | 3³ · 29 · 79 · 7523 · 40927 · 11549194661 · p45 | 3 | 223 | 5 | 7 | -1.506 |
| P-256 | 258 | 3 · 5 · 456597257999 · p25 · p41 | 1 | 258 | 5 | 5 | +1.975 |
| P-384 | 386 | 17299349 · p30 · p80 | 1 | 386 | 5 | 3 | +1.982 |
| P-521 | 523 | 5 · p16 · p19 · p20 · p21 · p84 | 1 | 523 | 5 | 6 | +1.977 |

![Figure 1 – prime factors of |D_K| (bits), f_π², and log₂ p](figures/fig1_dk_factors.svg)

The fundamental discriminants, written out in full:

- **P-192**: D_K = `-24109379060336110122544161233113975664949272517896865359515`
- **P-224**: D_K = `-9493061114565352281698673660738078664961855212656825491744070162387`
- **P-256**: D_K = `-455213823400003756884736869668539463648899917731097708475249543966132856781915`
- **P-384**: D_K = `-155681134830307109642776504688282010728208281558659670869973287018687614232295158412465272949685257139190903176164947`
- **P-521**: D_K = `-27026387833023717006394879558010661621480271913819890964334078415620839627602227167727248383966407215164608200560037642817351611358118291378068537384139028395`

Each |D_K| is a product of distinct primes, so it is squarefree, and |D_K| ≡ 3 (mod 4). Hence
D_K ≡ 1 (mod 4) is fundamental, and f_π² is the square part of t² − 4p. Because D_K ≡ 5 (mod 8), the
prime 2 is inert in every K. The products, the trace identity and the congruences are Lean theorems
[pcc:PCC-20261203-e47c25]; primality comes from the ECPP certificates.

### 3.3 Endomorphism rings and the P-224 3-volcano

| curve | End(E) | [End : Z[π]] | level evidence | #isogeny class / h(O_K) | bits min non-scalar norm (1+\|D\|)/4 | log₂(norm) − log₂p |
|:--|:--|:--|:--|:--|:--|:--|
| P-192 | O_K | 1 | – (f_π = 1: End = Z[π] = O_K forced) | 1 | 192 | -0.059 |
| P-224 | O_K | 3 | ℓ = 3: Φ_ℓ roots 4, ψ_ℓ roots 4 → crater | 4 | 221 | -3.506 |
| P-256 | O_K | 1 | – (f_π = 1: End = Z[π] = O_K forced) | 1 | 256 | -0.025 |
| P-384 | O_K | 1 | – (f_π = 1: End = Z[π] = O_K forced) | 1 | 384 | -0.018 |
| P-521 | O_K | 1 | – (f_π = 1: End = Z[π] = O_K forced) | 1 | 521 | -0.023 |

For an ordinary curve, Z[π] ⊆ End(E) ⊆ O_K, and End over F_p equals End over F̄_p. When f_π = 1 there is
nothing to decide. For P-224, f_π = 3, so End(E) is either O_K (crater of the 3-volcano) or Z[π] (floor).
Four detectors agree on the crater:

1. Φ₃(j(E), X) has 4 = ℓ + 1 roots in F_p (a floor curve has 1).
2. ψ₃ has 4 roots in F_p: all four 3-subgroups are rational.
3. The twist group has full 3-torsion. Lenstra gives Z/3 × Z/(N′/3) under O_K but cyclic under Z[π],
   and the observed structure is Z/3 × Z/(N′/3).
4. E(F_{p²}) has full 3-torsion, as Lenstra predicts under O_K and not under Z[π].

`gp/controls.gp` ran the same four detectors on P-224's four 3-isogenous neighbours, which are models
with the same trace. All four detectors give "crater" on one neighbour and "floor" on the other three
(`outputs/controls.json`). So each detector separates the levels on real curves from this very class.
`gp/volcano3.gp` then maps the whole volcano by breadth-first search on the roots of Φ₃.

| vertex | level | roots of Φ₃(j,X) | 3-isogenous to | j-invariant |
|:--|:--|:--|:--|:--|
| **P-224** | crater | 4 | v1, v2, v3, v4 | `20781977079628996477063007379734849057519732242287194936686605794677` |
| v1 | crater | 4 | v5, v6, v7, P-224 | `7057794844574388761868707010233486690432484092188959592213854159309` |
| v2 | floor | 1 | P-224 | `8936408541073296526083475300838093690550321335043040543741539483976` |
| v3 | floor | 1 | P-224 | `20225937944904328765276274853132514093802544976380172061312190449939` |
| v4 | floor | 1 | P-224 | `20952568299019366598128393431194105064231416104893242605476584575416` |
| v5 | floor | 1 | v1 | `931477390928780404935298682338442139226372128552066220680212795495` |
| v6 | floor | 1 | v1 | `3569342403115991129909110839415329248292193276500967190188185953906` |
| v7 | floor | 1 | v1 | `15976089910480957473386976805590654960890899400345714126137801478426` |

![Figure 2 – the 3-isogeny volcano of P-224 (all eight curves); colour = number of rational 3-isogenies](figures/fig5_p224_volcano3.svg)

The crater has two curves. 3 ramifies in O_K (3 | D_K), and the prime 𝔭₃ above it is not principal,
because its norm 3 is smaller than (1 + |D_K|)/4. Its class therefore has order 2, which is the crater
length. Each crater curve has ℓ − (D_K/3) = 3 children on the floor, and the floor curves have
End = Z[π]. Over F_p the isogeny class of P-224 has H(t² − 4p) = h(O_K) + h(Z[π]) = h(O_K)·(1 + 3)
curves: one quarter on craters and three quarters on floors. For the other four curves it has h(O_K)
curves, all with End = O_K.

**Smallest endomorphisms.** A non-integer element α = x + y·w of O_K, with w = (1 + √D_K)/2, has
norm ≥ (1 + |D_K|)/4 whenever y ≠ 0. That bound is attained (column "min non-scalar norm"). It is within
a factor 2^±4 of p for every curve. The cheapest non-integer endomorphisms, such as π − x₀ and its
conjugates, therefore have degree about p. They give no GLV/GLS decomposition. On ⟨G⟩, π acts as 1 and w
acts as the scalar in `w_eigenvalue_on_G` (`outputs/cm_structure.json`).

### 3.4 Class groups

Genus theory and Rédei's matrix, over the prime discriminants of D_K:

| curve | prime discs | 2-rank Cl | 4-rank (Rédei) | 2-power ⎮ h | L(1,χ) (p ≤ 10⁷) | log₂ h (estimate) | log₂ h GRH interval (LLS 2015) | log₂(√\|D\|/π) |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 4 | 3 | 0 | 8 | 0.4113 | 94.04 | [91.77, 99.45] | 95.32 |
| P-224 | 7 | 6 | 0 | 64 | 0.3588 | 108.12 | [106.02, 113.76] | 109.60 |
| P-256 | 5 | 4 | 0 | 16 | 0.7225 | 126.87 | [123.74, 131.54] | 127.34 |
| P-384 | 3 | 2 | 2 | 16 | 0.2756 | 189.48 | [187.67, 195.65] | 191.34 |
| P-521 | 6 | 5 | 1 | 64 | 0.5786 | 259.05 | [256.11, 264.22] | 259.84 |

Exact class groups (`quadclassunit`, Buchmann's subexponential algorithm). PARI picks its parameters so
that the result is proved under GRH (PARI manual, `quadclassunit`) [pcc:unverified]:

**Which PARI.** gp 2.15.4, the host's only gp, scales by about 6.5× per 5 digits of |D|
(`logs/gp215_quadclassunit_scaling.txt`; the PARI 2.19.1 library scales by about 3.5×, `logs/native_quadclassunit_scaling.txt`). That puts P-224 at days and P-256 at months under gp 2.15.4, so its runs
for those two curves were stopped. The exact class groups therefore come from
`native/classgroup.c`, a C driver that calls `quadclassunit` in the PARI 2.19.1 C library. That
library ships, with its headers, in the cypari2 2.2.9 wheel, and its SHA-256 is recorded in
`outputs/classgroup_provenance.txt`, with the SHA-256 of each driver source used. Only the C library is used; no Python runs.

**Control for the driver.** On 200 random odd fundamental D in (−10¹⁸, −10⁶], the driver's h is
compared with gp 2.15.4's `qfbclassno`, which uses a different algorithm (Shanks baby-step
giant-step), and its group structure with gp 2.15.4's `quadclassunit`.

Result: 200 cases; h agrees with `qfbclassno` in 200, the structure agrees with gp 2.15.4's `quadclassunit` in 200; mismatches: 0; passed: yes (`outputs/classgroup_control.json`).

P-192: 2 runs (native/classgroup.c, PARI 2.19.1; cypari2, PARI 2.19.1 (first pass)) give the same h and the same group.

P-192 under gp 2.15.4 (the cross-version run): not completed. It needs about 3.5 h. The first attempt computed the group but lost it to a syntax error in its final `print` (`logs/gp_classgroup_P-192.attempt1.err`, since fixed). The next three were stopped by restarts of this session's host, and it was not launched again here. The class groups therefore rest on one PARI version (2.19.1) at full size; the 200-case control above compares the two versions on small D.

| curve | h(O_K) (GRH) | log₂ h | Cl(O_K) | seconds | source |
|:--|:--|:--|:--|:--|:--|
| P-192 | `20328816342330880337248986744` | 94.04 | Z/5082204085582720084312246686 × (Z/2)² | 219.4 | native driver, PARI 2.19.1 |
| P-224 | `351851589786687185802933132578880` | 108.12 | Z/10995362180833974556341660393090 × (Z/2)⁵ | 2317.5 | native driver, PARI 2.19.1 |
| P-256 | `155173564971706450792681147274526899696` | 126.87 | Z/19396695621463306349085143409315862462 × (Z/2)³ | 17304.1 | native driver, PARI 2.19.1 |
| P-384 | not computed | – | – | – | out of reach here (subexponential, \|D_K\| ≈ 2^386) |
| P-521 | not computed | – | – | – | out of reach here (subexponential, \|D_K\| ≈ 2^523) |

**The unconditional part.** `gp/classgroup_certify.gp` runs under gp 2.15.4, not the PARI 2.19.1
library of the runs above. For each finished curve:

1. Let e be the first invariant factor of the computed group, its claimed exponent. e is factored, and
   every prime factor gets a certificate.
2. Prime forms 𝔭_ℓ of small split primes ℓ are raised to the power e; each must give the identity.
3. Each form's exact order is read off from the factorization of e. Once the lcm of the orders is e,
   the abelian group Cl(O_K) contains an element g of order e.
4. Genus theory gives the 2-rank r without any hypothesis. So ⟨g⟩·Cl[2] is a subgroup of order
   e·2^r/#⟨g⟩[2], and that number divides h(O_K).

Where this order equals the GRH value, the computed group is a subgroup of Cl(O_K)
unconditionally, and the computed h divides h(O_K); only the equality rests on GRH. In addition,
64 further prime forms are each checked to be killed by e. `native/nistcm verify` repeats every one of
these checks with its own form arithmetic: Cohen Alg. 5.4.2 and 5.4.7 on num-bigint, no PARI.
[pcc:unverified]

| curve | exponent e (GRH run) | e factored | orders of 𝔭_ℓ | 2-rank (genus) | subgroup proved | order = h (GRH) | forms killed by e | Rust re-check |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | `5082204085582720084312246686` | 2 · 3^2 · 282344671421262226906235927 | ℓ = 13: e/3; ℓ = 23: e | 3 | Z/e × (Z/2)² | yes | 64/64 | ✓ |
| P-224 | `10995362180833974556341660393090` | 2 · 3 · 5 · 17 · 277 · 32027 · 2430207374431000065721 | ℓ = 11: e | 6 | Z/e × (Z/2)⁵ | yes | 64/64 | ✓ |
| P-256 | `19396695621463306349085143409315862462` | 2 · 21487 · 7224937 · 62472359183800717427961449 | ℓ = 11: e | 4 | Z/e × (Z/2)³ | yes | 64/64 | ✓ |

So, unconditionally, h(P-192) is a multiple of 20328816342330880337248986744, h(P-224) is a
multiple of 351851589786687185802933132578880, and h(P-256) is a multiple of
155173564971706450792681147274526899696 [pcc:unverified]. The Euler-product estimates of log₂ h
(94.04, 108.12 and 126.87) leave no room for a factor of 2 or more, but they are estimates, not bounds.
`git grep` finds no earlier record of the P-224 or P-256 class group in this repository; research-kb
was not reachable in this session, so no wider prior-art search was done.

**The 2-Sylow subgroup, without GRH, for all five curves.** `gp/two_sylow.gp` runs a 2-descent. It needs
only the certified factorization of D_K.

1. V₀ = Cl[2] is spanned by the prime forms of the ramified primes; their only relation is the full
   product.
2. V_k is the set of order-2 classes that are 2^k-th powers. Let c ∈ V_k have a root w with w^(2^k) = c.
   Then c lies in V_(k+1) exactly when w·t is a square for some t ∈ Cl[2^k]. That holds exactly when
   the genus vector of w lies in the genus image of Cl[2^k], which the roots of the lower levels
   generate.
3. A square root of a class s = (a, b, c) in the principal genus comes from a solution of
   a x² + b xy + c y² = z². PARI's `qfsolve` finds it; `addprimes` hands it the certified primes of
   D_K. Moving (x, y) to the first column of an SL₂(Z) matrix gives s ∼ (z², B, C) = (z, B, zC)².

The output is a certificate, re-checked by `native/nistcm verify` with its own form arithmetic and
genus characters. It consists of generators g₁, …, g_r, where r = ω(D_K) − 1, with three properties:

- (a) each gᵢ has exact order 2^(mᵢ);
- (b) no nonempty product of the socles gᵢ^(2^(mᵢ−1)) is principal, so the gᵢ generate a direct sum;
- (c) the genus vectors of the gᵢ are independent over F₂.

The genus map Cl → F₂^ω has kernel Cl² and image of dimension r. So by (c) the gᵢ span A/A² for
A = Cl[2^∞], and the Frattini argument gives ⟨gᵢ⟩ = A. Hence Cl(O_K)[2^∞] ≅ ⊕ Z/2^(mᵢ) and
v₂(h(O_K)) = Σ mᵢ, with no hypothesis [pcc:unverified].

Control: 300 random odd fundamental D (seed 20261203), 111 of them with a cyclic factor of order 8 or more; the descent agrees with the 2-part of `quadclassunit` in 300; mismatches: 0.

| curve | ω(D_K) | Cl(O_K)[2^∞] | 2^k-rank (2^k: rank) | v₂(h) | 2-part of h | Rust re-check |
|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 4 | (Z/2)³ | 2: 3 | 3 | 2^3 = 8 | ✓ |
| P-224 | 7 | (Z/2)⁶ | 2: 6 | 6 | 2^6 = 64 | ✓ |
| P-256 | 5 | (Z/2)⁴ | 2: 4 | 4 | 2^4 = 16 | ✓ |
| P-384 | 3 | Z/8 × Z/4 | 2: 2, 4: 2, 8: 1 | 5 | 2^5 = 32 | ✓ |
| P-521 | 6 | Z/4 × (Z/2)⁴ | 2: 5, 4: 1 | 6 | 2^6 = 64 | ✓ |

For P-192, P-224 and P-256 this is the 2-part of the GRH groups above. The 4-ranks agree with Rédei's
matrix for all five curves. For P-384 the descent goes one level further: its 8-rank is 1, so 32
divides h exactly. For P-521 the 2-part is Z/4 × (Z/2)⁴, so 64 divides h exactly. The odd part of h for
these two curves is not known.

**Class numbers from a relation sieve (`native/clgrp/`).** `quadclassunit` does not reach P-384, so a
second, independent pipeline was written in C (GMP, OpenMP) for that curve. It has three parts.

1. **Relations (`sieve.c`).** The self-initialising quadratic sieve for binary quadratic forms
   (Jacobson 1999). For a form (a, b, c) with a = q₁⋯q_s, a smooth value n = f(x) gives
   [(a, b)] + [(n, B)] = 0, where B = 2ax + b. Relations may carry one or two large primes (Pollard–Brent
   rho splits the cofactor).
2. **Lattice index (`la.c`).**
   - Every relation is rebuilt from its integers. A line is rejected unless its primes multiply to f(x).
   - Each large prime becomes a column. Tietze moves (eliminations with ±1 pivots; columns above Bach's
     bound 6 log²|D| dropped with their rows) reduce the lattice.
   - h_L = [Zⁿ : L] is the gcd of n × n minors. Each minor is exact, by Dixon's p-adic lifting.
   - For every small prime l, the l-part is replaced by the exact l-part of the index (Smith form over
     Z/l^k). On P-192 the gcd of random square minors kept an extra factor 2: a random square minor is
     even about 70% of the time.
3. **Certification (`gp/clgrp_certify.gp`).**
   - Under GRH the primes below Bach's bound generate Cl(O_K), so h | h_L.
   - Without GRH, h_L | h: v₂(h_L) must equal v₂(h) from the 2-descent above, and prime forms raised to
     2^v must have odd orders whose lcm is m = h_L/2^v.
   - Then h = h_L under GRH, and Cl(O_K) ≅ Z/m × Cl[2^∞].

Checks on the three class numbers known from PARI. `native/clgrp/validate.sh` uses fixed polynomial
counts, seed 20261203, workers 192000…, 224000…, 256000…, and 3 cores [pcc:unverified]:

| curve | relations | dense columns | h_L | = PARI h | h_L ⎮ h without GRH | h_L/h* (p ≤ 10⁷) | LA seconds |
|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 296373 | 1984 | `20328816342330880337248986744` | yes | yes | 0.99997 | 15 |
| P-224 | 195993 | 3401 | `351851589786687185802933132578880` | yes | yes | 0.99995 | 113 |
| P-256 | 257699 | 5238 | `155173564971706450792681147274526899696` | yes | yes | 1.00007 | 189 |

(`logs/clgrp_<curve>.json`, `outputs/clgrp_certificates.json`.)

P-384 was run on four 32-vCPU RunPod CPU pods (AMD EPYC, $0.96/h each); `native/clgrp/RUN.md` has the
parameters, seeds and cost measurement [pcc:unverified]:

- factor-base bound 4·10⁶: 141718 primes, 18064 of them below Bach's bound 429474;
- double large primes below 1.2·10⁹.

One 600 s measurement compared two factor-base bounds:

- 4·10⁶: 32 full and 533 partial relations per worker-hour;
- 2·10⁶: 2.6 full and 159 partial.

**Outcome of the single-pod cost measurement.** Relation collection scales well and is cheap: in about
4.5 h the four pods produced 6.0·10⁶ relation lines, which the phase-0 large-prime combining closed
into 148 870 relations among the 141 718 factor-base generators — full rank, with a few-percent excess.
The expensive part is the exact integer linear algebra on that 141 718-dimensional relation lattice.
The structured Gaussian elimination that must precede any determinant stalls: as columns are pruned the
surviving rows fill in (average row weight climbed past 560 while the column count fell only to about
72 000), so it does not reach the few-thousand-column dense block that `exact_det` needs. An independent
estimate via a sparse block-Wiedemann determinant modulo a prime gives on the order of 10¹⁶ field
operations per prime (≈ 148 870 relations × ≈ 300 nonzeros, 2n matrix–vector products), i.e. of order a
core-year for a verified h_L — consistent with P-384 being a 117-digit class-group computation, at the
frontier of what has been carried out. The exact class number was therefore **not** computed here; the
single-pod cost measurement, which is what was authorised, is complete, and all four pods were released.
The relations reproduce from the frozen seeds in `RUN.md`. [pcc:unverified]

**Best available characterisation of Cl(O_K) for P-384** (no full linear algebra needed),
`outputs/clgrp_hstar.json` via `gp/clgrp_hstar.gp` [pcc:unverified]:

- analytic GRH estimate h\* ≈ 1.09444·10⁵⁷ (truncated Euler product, p ≤ 10⁷; the p ≤ 10⁶ value differs
  by ≈ 1·10⁻⁴ — an estimate, not a bound);
- unconditional 2-Sylow Cl[2^∞] ≅ Z/8 × Z/4 (v₂(h) = 5, from the 2-descent, `outputs/two_sylow.json`),
  so the odd part of h is ≈ h\*/32 ≈ 3.42·10⁵⁵.

For P-521 (158 digits, further out of reach) the same two facts are h\* ≈ 9.57518·10⁷⁷ and
Cl[2^∞] ≅ Z/4 × (Z/2)⁴ (v₂ = 6).

![Figure 3 – L(1, χ) by Euler product (four cut-offs), GRH bounds (Lamzouri–Li–Soundararajan 2015, Thm 1.5 / Cor 1.3), and exact values](figures/fig2_class_number.svg)

**Reading the class numbers.**

- h(O_K) = √|D_K|/π · L(1, χ_{D_K}), since w = 2 when D_K < −4. Between cut-offs 10⁴ and 10⁷ every
  Euler product moves log₂ h by at most 0.005. That is an estimate, not a bound.
- The proved statements are the genus divisibility (unconditional) and the interval (conditional on
  GRH). Unconditional Siegel-type bounds are ineffective at these sizes. [pcc:unverified]
- The 4-rank comes from Rédei's matrix. Its implementation was checked on 400 random odd fundamental
  discriminants with at least three prime divisors in −10¹¹ < D ≤ −10⁶, against the 4-rank of the
  computed class group: 400/400 agree (`redei_control` in `outputs/cm_structure.json`).
- P-384's matrix is zero. Every genus character is trivial on the classes of the ramified primes, so
  Cl[2] ⊂ Cl², and 16 | h although the 2-rank is only 2. The 2-descent gives more: Cl[2^∞] ≅ Z/8 × Z/4,
  so the 2-part of h is exactly 32.

**Size of every isogeny orbit.** Take any prime ℓ that splits in O_K. The class [𝔩] of a prime above ℓ
has order at least log((1 + |D_K|)/4)/log ℓ, because 𝔩^k = (α) with α ∉ Z forces ℓ^k ≥ (1 + |D_K|)/4.
For the smallest split ℓ this gives the last column of the next table. The real orders are presumably of
size h, but only the lower bound is proved here [pcc:unverified].

### 3.5 Splitting of small primes and the Galois action on E[ℓ]

| curve | smallest split ℓ | split ℓ < 100 | ramified ℓ < 1000 | #split < 1000 | #inert | #ramified | order of [𝔩] ≥ (bits bound) |
|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 13 | 13, 23, 37, 43, 73, 89 | 5, 11, 31 | 78 | 87 | 3 | 52 |
| P-224 | 11 | 11, 47, 59, 61, 97 | 3, 29, 79 | 76 | 89 | 3 | 64 |
| P-256 | 11 | 11, 13, 17, 23, 29, 37, 41, 43, 47, 59, 97 | 3, 5 | 81 | 85 | 2 | 74 |
| P-384 | 19 | 19, 31, 41, 43, 53, 61 | none | 78 | 90 | 0 | 91 |
| P-521 | 7 | 7, 13, 17, 19, 29, 53, 59, 73, 79, 89, 97 | 5 | 81 | 86 | 1 | 186 |

![Figure 4 – splitting of ℓ < 200 in K](figures/fig3_splitting.svg)

**Galois action on E[ℓ].** Write π = x₀ + y₀·w in End(E). Its matrix on O/ℓO in the basis {1, w}
determines everything below; the column "π on O/ℓO" shows that matrix as its two rows.

- The orbit sizes of that matrix on P¹(F_ℓ) are the factor degrees of Φ_ℓ(j, X). These correspond to the
  ℓ + 1 cyclic ℓ-subgroups, and the number of fixed lines is the number of rational ℓ-isogenies.
- Its orbit sizes on (F_ℓ² ∖ 0)/±1 are the factor degrees of ψ_ℓ.
- Its multiplicative order is [F_p(E[ℓ]) : F_p].
- When ℓ | [End : Z[π]], which happens only for P-224 at ℓ = 3, π ≡ x₀ = (t − f_π)/2 (mod ℓ·End) is a
  scalar. Here that scalar is 2 ≡ −1 (mod 3).

Each "observed" pattern is the factorization of Φ_ℓ(j, X) and ψ_ℓ over F_p. Each "predicted" pattern was
recomputed by `nistcm verify` from t, p and f_π alone. Exponents count repeated factor degrees.

**P-192**

| ℓ | ℓ in O_K | π on O/ℓO | rational ℓ-isog. | Φ_ℓ(j,X) factor degrees | ψ_ℓ factor degrees | [F_p(E[ℓ]):F_p] | pred = obs |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 2 | inert | `1 1; 1 0` | 0 | 3 | 3 | 3 | ✓ |
| 3 | inert | `0 1; 1 1` | 0 | 4 | 4 | 8 | ✓ |
| 5 | ramified | `4 1; 1 0` | 1 | 1 5 | 2 10 | 20 | ✓ |
| 7 | inert | `5 4; 1 6` | 0 | 8 | 24 | 48 | ✓ |
| 11 | ramified | `8 8; 1 9` | 1 | 1 11 | 5 55 | 55 | ✓ |
| 13 | split | `3 2; 1 4` | 2 | 1² 3⁴ | 2³ 6¹³ | 12 | ✓ |
| 17 | inert | `2 7; 1 3` | 0 | 9² | 18⁸ | 36 | ✓ |
| 19 | inert | `2 13; 1 3` | 0 | 20 | 60³ | 120 | ✓ |
| 23 | split | `21 0; 1 22` | 2 | 1² 11² | 1¹¹ 11²³ | 22 | ✓ |
| 31 | ramified | `22 23; 1 23` | 1 | 1 31 | – | – | ✓ |

**P-224**

| ℓ | ℓ in O_K | π on O/ℓO | rational ℓ-isog. | Φ_ℓ(j,X) factor degrees | ψ_ℓ factor degrees | [F_p(E[ℓ]):F_p] | pred = obs |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 2 | inert | `1 1; 1 0` | 0 | 3 | 3 | 3 | ✓ |
| 3 | ramified (ℓ ⎮ f_π) | `2 0; 0 2` | 4 | 1⁴ | 1⁴ | 2 | ✓ |
| 5 | inert | `4 4; 3 2` | 0 | 3² | 3⁴ | 6 | ✓ |
| 7 | inert | `5 5; 3 1` | 0 | 4² | 12² | 24 | ✓ |
| 11 | split | `5 7; 3 8` | 2 | 1² 10 | 1⁵ 5 10⁵ | 10 | ✓ |
| 13 | inert | `7 3; 3 10` | 0 | 7² | 21⁴ | 21 | ✓ |
| 17 | inert | `16 16; 3 2` | 0 | 3⁶ | 3⁴⁸ | 6 | ✓ |
| 19 | inert | `1 13; 3 4` | 0 | 4⁵ | 36⁵ | 72 | ✓ |
| 23 | inert | `21 10; 3 1` | 0 | 24 | 264 | 528 | ✓ |
| 29 | ramified | `0 21; 3 3` | 1 | 1 29 | – | – | ✓ |
| 79 | ramified | `18 19; 3 21` | 1 | 1 79 | – | – | ✓ |

**P-256**

| ℓ | ℓ in O_K | π on O/ℓO | rational ℓ-isog. | Φ_ℓ(j,X) factor degrees | ψ_ℓ factor degrees | [F_p(E[ℓ]):F_p] | pred = obs |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 2 | inert | `1 1; 1 0` | 0 | 3 | 3 | 3 | ✓ |
| 3 | ramified | `0 2; 1 1` | 1 | 1 3 | 1 3 | 6 | ✓ |
| 5 | ramified | `1 1; 1 2` | 1 | 1 5 | 1² 5² | 10 | ✓ |
| 7 | inert | `5 3; 1 6` | 0 | 8 | 8³ | 16 | ✓ |
| 11 | split | `10 6; 1 0` | 2 | 1² 5² | 5¹² | 10 | ✓ |
| 13 | split | `8 12; 1 9` | 2 | 1² 4³ | 1⁶ 2³ 4¹⁸ | 4 | ✓ |
| 17 | split | `11 12; 1 12` | 2 | 1² 4⁴ | 4³⁶ | 8 | ✓ |
| 19 | inert | `7 13; 1 8` | 0 | 10² | 90² | 180 | ✓ |
| 23 | split | `8 0; 1 9` | 2 | 1² 11² | 11²⁴ | 11 | ✓ |

**P-384**

| ℓ | ℓ in O_K | π on O/ℓO | rational ℓ-isog. | Φ_ℓ(j,X) factor degrees | ψ_ℓ factor degrees | [F_p(E[ℓ]):F_p] | pred = obs |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 2 | inert | `0 1; 1 1` | 0 | 3 | 3 | 3 | ✓ |
| 3 | inert | `2 1; 1 0` | 0 | 4 | 4 | 8 | ✓ |
| 5 | inert | `3 3; 1 4` | 0 | 3² | 6² | 12 | ✓ |
| 7 | inert | `6 1; 1 0` | 0 | 8 | 8³ | 16 | ✓ |
| 11 | inert | `2 10; 1 3` | 0 | 4³ | 20³ | 40 | ✓ |
| 13 | inert | `12 1; 1 0` | 0 | 7² | 14⁶ | 28 | ✓ |
| 17 | inert | `10 9; 1 11` | 0 | 3⁶ | 6²⁴ | 12 | ✓ |
| 19 | split | `3 11; 1 4` | 2 | 1² 9² | 9²⁰ | 9 | ✓ |
| 23 | inert | `20 22; 1 21` | 0 | 8³ | 88³ | 176 | ✓ |

**P-521**

| ℓ | ℓ in O_K | π on O/ℓO | rational ℓ-isog. | Φ_ℓ(j,X) factor degrees | ψ_ℓ factor degrees | [F_p(E[ℓ]):F_p] | pred = obs |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 2 | inert | `1 1; 1 0` | 0 | 3 | 3 | 3 | ✓ |
| 3 | inert | `1 1; 1 2` | 0 | 2² | 2² | 4 | ✓ |
| 5 | ramified | `1 1; 1 2` | 1 | 1 5 | 1² 5² | 10 | ✓ |
| 7 | split | `1 6; 1 2` | 2 | 1² 6 | 1³ 3 6³ | 6 | ✓ |
| 11 | inert | `0 10; 1 1` | 0 | 3⁴ | 3²⁰ | 6 | ✓ |
| 13 | split | `4 2; 1 5` | 2 | 1² 12 | 3² 6 12⁶ | 12 | ✓ |
| 17 | split | `12 2; 1 13` | 2 | 1² 8² | 8¹⁸ | 16 | ✓ |
| 19 | split | `8 6; 1 9` | 2 | 1² 9² | 3³ 9¹⁹ | 9 | ✓ |
| 23 | inert | `17 15; 1 18` | 0 | 24 | 264 | 528 | ✓ |

For ℓ ∤ f_π, the number of rational ℓ-isogenies is 1 + (D_K/ℓ): 2 if ℓ splits, 0 if inert and 1 if
ramified. This reproduces Figure 4. P-224 at ℓ = 3 is the one exception, with 4 = ℓ + 1, because there
π ≡ −1 is a scalar on E[3]. The ψ_ℓ patterns and Galois degrees for ℓ = 29, 31 and 79 were not computed
(–), because those division polynomials are large. The Φ_ℓ patterns for them were checked.

### 3.6 Groups over extensions and the quadratic twist

**Extension fields.** By Lenstra (1996), E(F_{p^k}) ≅ End(E)/(π^k − 1) ≅ Z/g_k × Z/(N_k/g_k), where g_k
is the gcd of the coordinates of π^k − 1 in a Z-basis of End(E).

| curve | E(F_p²) | k : g_k for k ≤ 24 with g_k > 1 (g_k = 1 elsewhere: E(F_p^k) cyclic) |
|:--|:--|:--|
| P-192 | cyclic (checked) | 3:2, 6:4, 8:3, 9:2, 10:59, 12:104, 15:2, 16:3, 18:4, 20:295, 21:2, 22:23, 24:361296 |
| P-224 | Z/3 × Z/(N₂/3) (checked) | 2:3, 3:2, 4:3, 6:6120, 8:3, 9:2, 10:33, 12:12240, 14:3, 15:2, 16:3, 18:18360, 20:33, 21:26, 22:3, 24:171360 |
| P-256 | cyclic (checked) | 3:2, 4:13, 6:36, 8:221, 9:2, 10:55, 11:23, 12:936, 15:2, 16:1547, 17:103, 18:108, 20:715, 21:2, 22:23, 24:31824 |
| P-384 | cyclic (checked) | 3:2, 6:4, 8:3, 9:38, 10:101, 12:680, 15:62, 16:21, 18:76, 20:101, 21:86, 24:12240 |
| P-521 | cyclic (checked) | 3:2, 4:3, 6:308, 7:1189, 8:3, 9:38, 10:5, 12:72072, 14:1189, 15:2, 16:51, 18:5852, 20:15, 21:2378, 24:144144 |

![Figure 5 – g_k for k ≤ 24](figures/fig4_lenstra.svg)

**Quadratic twists.** j ∉ {0, 1728}, so the only twist is the quadratic twist E′, with #E′(F_p) = p + 1 + t.

| curve | bits N′ = p+1+t | N′ factorization | bits largest prime | E′(F_p) structure | twist by d = |
|:--|:--|:--|:--|:--|:--|
| P-192 | 193 | 23 · p29 · p29 | 95 | cyclic | 11 |
| P-224 | 225 | 3² · 11 · 47 · 3015283 · 40375823 · p15 · p36 | 118 | Z/3 × Z/(N′/3) | 11 |
| P-256 | 256 | 3 · 5 · 13 · 179 · p73 | 241 | cyclic | 3 |
| P-384 | 385 | p116 | 385 | cyclic | 19 |
| P-521 | 522 | 5 · 7 · 69697531 · 635884237 · p139 | 461 | cyclic | 3 |

Rho on the twist costs about √(largest prime), or 2^47.5 for P-192. That matters only for invalid-curve
or twist attacks on implementations that skip point validation (for example, x-only ladders). P-224's
twist, with its full 3-torsion, is the only twist here with non-cyclic structure.

### 3.7 Embedding degree and Frobenius eigenvalues on E[n]

| curve | n − 1 | embedding degree k = ord_n(p) | bits k | k exact (all q ⎮ n−1 checked) | eigenvalues of π on E[n] (p ≡ t − 1 mod n) |
|:--|:--|:--|:--|:--|:--|
| P-192 | 2⁴ · 5 · 2389 · p25 · p28 | (n − 1)/10 | 189 | yes | 1, t − 1 |
| P-224 | 2² · 3⁶ · 5 · 17 · 2153 · p59 | (n − 1)/3 | 223 | yes | 1, t − 1 |
| P-256 | 2⁴ · 3 · 71 · 131 · 373 · 3407 · 17449 · 38189 · 187019741 · 622491383 · p13 · p28 | (n − 1)/3 | 255 | yes | 1, t − 1 |
| P-384 | 2 · 3² · 7² · 13 · p28 · p85 | (n − 1)/14 | 381 | yes | 1, t − 1 |
| P-521 | 2³ · 7 · 11 · 1283 · 1458105463 · p25 · p118 | (n − 1)/4 | 519 | yes | 1, t − 1 |

π acts on E[n] with eigenvalues 1 (on ⟨G⟩) and p mod n. The embedding degree k = ord_n(p) has 189 to
519 bits, so MOV/Frey–Rück transfers are out of reach, and n ≠ p rules out the anomalous attack. These
are standard facts; they are re-derived here from certified factorizations of n − 1, with every prime
q | n − 1 checked.

### 3.8 What the CM structure does and does not imply

- **Isogeny walks.** Every curve isogenous to a NIST curve over F_p has the same order n. The ECDLP
  moves along an isogeny with no change in group order. Orbits under any split prime are huge (≥ 52 to
  186 steps by the bound above; size h presumably). The floor curves of P-224's volcano have a smaller
  endomorphism ring, Z[π], but they are still curves of prime order n with the same cost for rho. This
  study makes no claim that any curve in these classes is weaker; no DLP cost was measured.
- **Endomorphisms.** No efficiently computable non-scalar endomorphism exists, so there is no GLV
  decomposition. The only automorphisms are ±1 (j ∉ {0, 1728}), so rho on equivalence classes gains
  only the standard factor √2 from negation.
- **The P-224 feature.** f_π = 3 comes from 3³ ∥ t² − 4p. It shows up as the 3-volcano, the rational
  3-isogenies, the 3-torsion of the twist and of E(F_{p²}), and t ≡ 1 (mod 3) with p ≡ 1 (mod 3)
  (`p_mod_3_4_8`, `t_mod_2_3_4_8_9`). It does not change E(F_p), which has prime order.

## 4. Lean proof map

Instance statement (skill `lean-instance-gate`):

1. **Structure above.** Init's `Nat` with its kernel-accelerated arithmetic (`Nat.add`, `Nat.mul`,
   `Nat.pow`, `Nat.mod`, `Nat.decEq`), and `List.Nodup`.
2. **Theorem used as stated.** `of_decide_eq_true` (through the `decide` tactic) on `Nat.decEq` and on
   the `Decidable` instances of `∧` and `List.Nodup`.
3. **Missing components.** None. The only definitions are `fprod` (the product of a factor list) and
   `distinctBases`.
4. **Floor.** Study-level instance obligations: concrete numerals for five curves. Nothing here is a
   law a second study could reuse, so there is no upstream candidate.
5. **Not formalized.** Primality of the factors (ECPP certificates, checked by `nistcm verify`), the
   point count n, and every class-group, Galois and isogeny statement. Formalizing those would need
   Mathlib's `WeierstrassCurve` group law and a certified ECPP checker, which is out of scope here.
6. **Receipt.** `tools/lean/proof-gate.sh research/nist_prime_cm_structure_20261203/lean/NistCMIdentities.lean`
   gives PASS: 65 theorems, every one with an empty axiom list (`outputs/lean_receipt/`). Two corrupted
   copies fail to build (`outputs/lean_negative_control.txt`).

| theorem (namespace `NistCM.P192 … NistCM.P521`) | statement |
|:--|:--|
| `trace_identity` | n + t = p + 1 |
| `frobenius_discriminant` | 4p = t² + f²·\|D_K\| |
| `hasse_strict` | t² < 4p |
| `dK_mod_four` | \|D_K\| mod 4 = 3 |
| `dK_factorization`, `dK_factors_distinct`, `dK_factors_squarefree` | the listed primes multiply to \|D_K\|, distinct, exponent 1 |
| `f_factorization` | listed factors of f_π multiply to f_π |
| `twist_order_factorization`, `twist_factors_distinct` | factor list of p + 1 + t |
| `n_minus_one_factorization`, `n_minus_one_factors_distinct` | factor list of n − 1 |
| `pinned_identities` | the first, second, fourth and fifth rows with every number written as a literal (pcc statement binding) |

## 5. Verification and controls

| curve | ECPP certs | ECPP steps | #E = n | factorizations | Kronecker + genus | Lenstra | min norm | embedding k | Galois ℓ |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| P-192 | 9 | 20 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | 10/10 |
| P-224 | 15 | 20 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | 11/11 |
| P-256 | 10 | 27 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | 9/9 |
| P-384 | 6 | 52 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | 9/9 |
| P-521 | 12 | 77 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | 9/9 |

- **Tamper tests** (`outputs/tamper_tests.json`). The Rust ECPP checker accepts an untouched
  certificate. It rejects a corrupted t, s, a₄ or point, a broken chain, two strong pseudoprimes
  (3215031751 and 3825123056546413051) and a composite claimed as a small prime. [pcc:unverified]
- **Negative controls** (`outputs/negative_controls.txt`). Thirteen corrupted copies of the outputs were
  fed to `nistcm verify`. Each is rejected with the expected reason:
  - End set to "floor";
  - a flipped D_K;
  - a flipped Kronecker symbol;
  - a changed Galois pattern;
  - a changed Lenstra g;
  - a changed Rédei rank;
  - a non-minimal embedding degree;
  - a dropped certificate;
  - the two class-group cases and the two 2-Sylow cases below.

  The untouched copy is accepted.
- **Detector controls.** The P-224 floor/crater control (§3.3) and the Rédei control (§3.4).
- **Class-group controls.**
  - The driver control: 200/200 against `qfbclassno` and gp 2.15.4's `quadclassunit` (§3.4).
  - The Rust form arithmetic reproduces known answers: Cl(−23) ≅ Z/3 and Cl(−47) ≅ Z/5.
  - Five tampered class-group certificates are rejected: a witness order halved, a witness order
    tripled, a form with the wrong discriminant, a dropped prime of D_K, and a false equality flag.
    The untouched certificate is accepted, and so is one whose kill list has a form replaced by a
    witness. All are listed in `outputs/tamper_tests.json`.
  - Two class-group negative controls are rejected: h changed by one, and a witness order changed to
    e/5. Both are listed in `outputs/negative_controls.txt`.
- **2-Sylow controls.**
  - The descent agrees with the 2-part of `quadclassunit` on 300 random odd fundamental D (seed
    20261203); 111 of them have a cyclic factor of order 8 or more.
  - Six tampered P-384 certificates are rejected by the Rust check. The changes are: an order doubled,
    an order halved, a duplicated generator, a generator replaced by its square, a flipped genus bit,
    and false 2^k-ranks. The untouched certificate is accepted (`outputs/tamper_tests.json`).
  - Two negative controls are rejected: P-384's order-8 generator claimed to have order 16, and
    P-521's 4-rank dropped.
- **Cross-version agreement.** PARI 2.19.1 through cypari2 (the superseded first pass) and gp 2.15.4
  (this pass) give identical values for: D_K, f_π, End, the 4-rank, the minimal norm, all 24 Lenstra
  invariants, the twist invariant and the embedding degrees, on all five curves.
- **Agreement with earlier lab records.**
  - P-224: `research/p224_hypothesis_ranking_20261008/run/cm_discriminant.json` has the same conductor 3
    and the same D_K, with its largest factor marked "probable" there; it is certified here. That study
    also placed P-224 on the crater.
  - P-192: `research/split_prime_ecdlp_20261107/rationales/data/cl/structure_p192-139.json` has the same
    D_K and h = 20328816342330880337248986744 with Sylow-2 subgroup (Z/2)³. This matches the class group
    in §3.4 and the Rédei 4-rank 0.

## 6. Corrections to earlier repository documents

`docs/guides/P256_PROPERTIES.md` §2 was corrected in this PR:

- **Before:** "|D| = 3 · 5 · 456597257999 · (216-bit composite)", with the class number "≈ √|D|·log|D|/π ≈ 2¹²⁵".
- **Now:** the cofactor is 1428624589419343516204097 · 46523541035814968339936406074986559003387
  (both certified), so f_π = 1 and End = O_K. h(O_K) has log₂ h ≈ 126.87, inside the GRH interval
  [123.74, 131.54], and 16 | h. The section points here.

`research/notes/cm-isogeny/RESEARCH_P256.md` keeps its history and gains a dated correction note with the same facts.

## 7. Limitations

- For P-384 and P-521, h(O_K) is known only as an estimate, a GRH interval and its exact 2-part (32 and
  64, from the 2-Sylow subgroup). Their exact class groups were not computed (`logs/classgroup_feasibility.txt`):
  - PARI's `quadclassunit` runs on one thread, even with `nbthreads` = 4, so a many-core machine does not
    help it.
  - Extrapolating its timings from 50–78 digits gives about 0.3–1.7 core-years for P-384 (117 digits)
    and 86–2200 core-years for P-521 (158 digits) [pcc:unverified].
  - The largest imaginary quadratic class group we found reported has a 154-digit discriminant
    (CSI-FiSh, 2019), with 130 digits the record before it. So P-521 would exceed the published record.
    P-384 needs parallel index-calculus software, which this host does not have.
- Exact class groups are conditional on GRH. The Euler-product values are estimates.
- At full size the class groups come from one PARI version (2.19.1). The gp 2.15.4 rerun of P-192 needs
  about 3.5 h and did not complete on this host (§3.4). The two versions are compared only by the
  200-case control on small D. The unconditional subgroup certificate does not depend on either version's
  `quadclassunit`.
- The Galois patterns cover ℓ ≤ 23 plus the ramified ℓ < 100 (Φ_ℓ only for ℓ = 29, 31, 79).
- Lean covers the arithmetic identities only (§4).
- The research-kb catalog (MCP server and CLI) was not reachable in this session: no executable and no
  catalog. Prior lab work was found by searching the repository for the exact D_K values (§5).

## 8. Sources

- FIPS 186-4 (2013), App. D.1.2; NIST SP 800-186 (2023) §3.2.1; ANSI X9.62-2005 A.3.3 (seed → b).
- D. Kohel, *Endomorphism rings of elliptic curves over finite fields*, PhD thesis, Berkeley 1996
  (volcanoes, levels).
- M. Fouquet, F. Morain, "Isogeny volcanoes and the SEA algorithm", ANTS 2002.
- H. W. Lenstra Jr., "Complex multiplication structure of elliptic curves", J. Number Theory 56 (1996).
- H. Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138: §5.3 (class number formula),
  §5.4.2 (Buchmann–McCurley).
- L. Rédei, "Arithmetischer Beweis des Satzes über die Anzahl der durch vier teilbaren Invarianten der
  absoluten Klassengruppe im quadratischen Zahlkörper", J. reine angew. Math. 171 (1934).
- Y. Lamzouri, X. Li, K. Soundararajan, "Conditional bounds for the least quadratic non-residue and
  related problems", Math. Comp. 84 (2015); arXiv:1309.3595v3, Thm 1.5 and Cor 1.3.
- E. Bach, "Explicit bounds for primality testing and related problems", Math. Comp. 55 (1990).
- A. O. L. Atkin, F. Morain, "Elliptic curves and primality proving", Math. Comp. 61 (1993) (ECPP).
- D. J. Bernstein, T. Lange, SafeCurves (CM-discriminant and twist entries, for comparison).
- The PARI/GP manual: `quadclassunit`, `primecert`, `polmodular`, `elldivpol`, `qfsolve`.
- D. Simon, "Solving quadratic equations using reduced unimodular quadratic forms", Math. Comp. 74
  (2005) (the algorithm behind `qfsolve`).
- W. Beullens, T. Kleinjung, F. Vercauteren, "CSI-FiSh: Efficient isogeny based signatures through class
  group computations", ASIACRYPT 2019, IACR ePrint 2019/498 (the 154-digit class-group record and the
  earlier 130-digit one, as stated in its abstract).

## 9. Reproduce

```sh
cd research/nist_prime_cm_structure_20261203
(cd native && cargo build --release)
native/target/release/nistcm params ../.. .          # parameters, OpenSSL cross-check, seeds
gp -q -s 6G gp/run_cm_structure.gp                    # outputs/cm_structure.json, certs
gp -q -s 4G gp/embedding.gp                           # outputs/embedding.json
gp -q -s 4G gp/controls.gp; gp -q gp/volcano3.gp      # P-224 control and volcano
native/target/release/nistcm verify . && native/target/release/nistcm tamper . && native/negative_controls.sh
gp -q gp/lean_emit.gp && (cd ../.. && tools/lean/proof-gate.sh research/nist_prime_cm_structure_20261203/lean/NistCMIdentities.lean)
PARI_SITE=<site-packages of the cypari2 2.2.9 wheel> native/classgroup.sh build
native/classgroup.sh run P-224 -9493061114565352281698673660738078664961855212656825491744070162387
native/target/classgroup --control 200 > logs/native_classgroup_control.txt && gp -q gp/classgroup_control.gp
gp -q -s 1G gp/classgroup_certify.gp && native/target/release/nistcm verify .   # unconditional subgroup + re-check
gp -q -s 1G gp/two_sylow.gp && native/target/release/nistcm verify .           # 2-Sylow subgroups + re-check
gp -q gp/classgroup_extrapolate.gp                                              # P-384/P-521 cost extrapolation
python -I plot.py && python -I report/build.py        # figures, REPORT.md, report/REPORT.pdf (venv: matplotlib, typst)
```
