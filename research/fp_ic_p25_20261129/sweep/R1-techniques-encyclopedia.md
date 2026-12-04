# R1 sweep: the cost model behind "m = 4 gives r^{2/5}", and every prime-field exponent claim

Reader R1 (techniques + encyclopedia). Date 2026-11-29. Read-only desk sweep; nothing run,
nothing built, nothing committed. Every lab number is `[pcc:unverified]` (none of the cited
records names a pcc claim id). Status labels: **measured** (a record measured it),
**claimed** (a note asserts it, no derivation or measurement re-checked here),
**derived** (algebra on quoted inputs; the working is shown, by the cited note or here),
**open**, **refuted**.

Sources checked: research-kb MCP server not reachable in this container (ToolSearch
"research-kb" returned no tool); swept by grep and direct reads. The
crypto-autoresearcher checkout is not on disk (`/home/user/workspace/repos/crypto-autoresearcher`
is empty), so `AR:KN-FIND-007` itself was not read; the local Lean file
`crypto:research/factor_base_designs_20261015/lean/FactorBaseDesigns/Yield.lean` was read as
the in-repo corroboration.

Files read: `crypto:docs/ic/factor-base-encyclopedia/README.md` (all 1845 lines; §0, §2, §7,
§8 in detail), `crypto:docs/ic/ECDLP_RESEARCH_TECHNIQUES.md` (prime-field parts),
`crypto:research/cost_per_relation_analysis_20261123/README.md` (all) and `REDTEAM.md`
(first 80 lines), and the sources the encyclopedia line rests on:
`crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` §2.3, §3.1–3.7, §5.2;
`crypto:research/pdp_root_finder_requirements_20261012/README.md` §6.4 and the slope rows;
`crypto:RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §2.4;
`crypto:research/notes/index-calculus/RESEARCH_IC_BOUNDARY_LEDGER.md` §11.2–11.3.

---

## 1. Where the encyclopedia line comes from

`crypto:docs/ic/factor-base-encyclopedia/README.md:157-159` paraphrases
`crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md:453-467` (§3.7, "The
linear-algebra floor: only m >= 4 can matter"). The encyclopedia adds nothing to the model;
it quotes it. The same model, with explicit constants, is
`crypto:RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md:117-142` (§2.4) and is re-used, with a
saturation correction, in `crypto:research/pdp_root_finder_requirements_20261012/README.md:416-438`
(§6.4).

### 1.1 The exact cost model (PKM note §3.7, lines 455-457)

> "With per-target cost `T`, a base of `|V|` points and sparse linear algebra, the
> end-to-end cost is roughly `m!·r·T / |V|^{m−1} + m·|V|²`. The optimum is
> `|V| ≈ (m!·r·T)^{1/(m+1)}`, giving a total of about `r^{2/(m+1)}` for `T = r^{o(1)}`."

Constant-explicit twin (breakthrough program, line 124):
`cost(B) ≈ (m!/2^m)·p·T_dec/B^{m−1} + m·B²`, `B` = signed points, `r ≈ p`.

### 1.2 Derivation (reconstructed; status derived)

1. **Yield per attempt.** A uniformly random target `R = [a]P + [b]Q` is a sum of `m`
   factor-base points with probability `≈ |V|^m/(m!·r)` (PKM §2.3,
   `RESEARCH_PKM_TOWER_ORACLE.md:289`). This is the mean over uniform targets of the count
   of size-`m` multisets, `C(|V|+m−1, m)/r` — exactly the `KN-FIND-007` identity
   (encyclopedia `:637-641`; Lean `Yield.lean:71-74`, `sum_count`: total yield over all
   targets equals the domain size, so mean yield = `|D|/|G|` for every pattern).
2. **Relations needed.** `≈ |V|` (one per column, full rank).
3. **Relation phase.** attempts = `|V| · m!·r/|V|^m = m!·r/|V|^{m−1}`; cost
   `m!·r·T/|V|^{m−1}`.
4. **Linear algebra.** Sparse Wiedemann/Lanczos on a `|V| × |V|` matrix with `m` non-zeros
   per row: `m·|V|²` (breakthrough program line 120: "nothing sub-quadratic is known for
   these random-sparse systems").
5. **Balance.** `m!·r·T/|V|^{m−1} = m·|V|²` gives `|V|^{m+1} ≈ (m−1)!·r·T`, so
   `|V| ≈ (m!·r·T)^{1/(m+1)}` up to constants and total `≈ |V|² ≈ (r·T)^{2/(m+1)}`.
6. **Exponents at `T = r^{o(1)}`:** m=2: `r^{2/3}`; m=3: `r^{1/2}` (ties rho);
   **m=4: `r^{2/5}`**; m=5: `r^{1/3}`.

### 1.3 Every assumption in that line

| # | Assumption | Where stated | Status |
|--|--|--|--|
| A1 | Mean yield `|V|^m/(m!·r)` for a uniform random target | PKM `:289` | **established** as a mean (KN-FIND-007; `Yield.lean`); per-target variance only moves coverage, headroom ≤ 1.582 (encyclopedia `:639-640`) |
| A2 | Per-attempt cost `T` is the same for failing (refuted) attempts as for successes; nearly every attempt fails at the optimum, so `T` is a **refutation** cost | implicit in PKM `:455`; `D_ref` is a §5.2 statistic (`:653`) | assumption |
| A3 | **`T = r^{o(1)}`** (polylog per attempt) | PKM `:457`; §3.6 `:448-451` says this needs F4 solving degree bounded or `o(N/log N)` | **the crux; measured against** (§3) |
| A4 | `≈ |V|` relations suffice (no large-prime / graph shortcut) | PKM `:463`: "A large-prime variation shifts this balance; it is a Stage B lever" | assumption, explicitly left open |
| A5 | LA is quadratic, `m·|V|²`, in a unit comparable to a group op | breakthrough `:119-121` | assumption; units differ (`Z/r` multiply vs group op), constants only |
| A6 | Setup (building `V`, auxiliary curve) is `≤ |V|·polylog` and ignored | not stated in §3.7 | holds for Kummer (`2^t` mults, encyclopedia `:101`) and supersingular `E'` (one draw, `:477-479`); ordinary `E'` search `≈1.05·2^t` curves (`:438`) is also `O(|V|)` |
| A7 | No separate individual-log phase (targets are `[a]P+[b]Q`, so the target is in every row) | implicit | fine |
| A8 | `r ≈ p` (prime-order curve; tower grid `2^N` with `N = m·t` lives in `F_p`) | breakthrough §2.4 uses `p` throughout | holds for the deployed prime-order shapes |
| A9 | **No saturation**: the optimum keeps `|V|^m < m!·r` (yield < 1) | not stated in PKM §3.7 or breakthrough §2.4; stated in requirements `:426-429` for m=5 | **only valid for `T ≤ (m!·r)^{1/m}`** (derived below) |

### 1.4 The general per-target-cost law and its saturation correction (derived)

PKM §3.6 (`RESEARCH_PKM_TOWER_ORACLE.md:445-446`): for `T = r^γ` the balance "becomes about
`r^{2(1+γ)/(m+1)}`". Derived here: the unsaturated optimum has
`|V|^m = (m!·r·T)^{m/(m+1)}`, which reaches `m!·r` (every target decomposes) exactly when
`T ≥ (m!·r)^{1/m}`, i.e. `γ ≥ 1/m`. Past that point `|V|` is pinned at `(m!·r)^{1/m}` and
the cost is `|V|·T + m·|V|²`. So the correct law is

```
exponent(m, γ) = 2(1+γ)/(m+1)        if γ ≤ 1/m
               = max(1/m + γ, 2/m)    if γ ≥ 1/m      (continuous at γ = 1/m: both 2/m)
```

Consequences (derived):

| m | `T` budget to beat rho (exponent < 1/2) | `T` budget for exponent exactly 2/5 |
|--:|--|--|
| 3 | none (`2(1+γ)/4 ≥ 1/2`) | impossible |
| 4 | `γ < 1/4` (agrees with requirements `:423`, `T_dec < p^{1/4}/32`) | **`γ = 0`, i.e. `T = r^{o(1)}`**; 2/5 is the floor at m=4 even with a free oracle |
| 5 | `γ < 3/10` (saturated branch; agrees with requirements `:426-429`, `T_dec ≲ 2^76 ≈ p^{0.297}` at 256 bits) | `γ ≤ 1/5` (exactly at the saturation boundary) |
| 6 | `γ < 1/2 − 1/6 = 1/3` | `γ ≤ 2/5 − 1/6 = 7/30 ≈ 0.233` |
| m→∞ | `γ < 1/2` | `γ ≤ 2/5` (but LA `r^{2/m}` and `N` grow; m is bounded by the solver) |

**Inconsistency found (derived):** `crypto:RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md:133`
says m=5 beats `√p` "iff `T_dec ≪ p^{1/2}`". That uses the unsaturated formula past its range;
the correct condition is `T_dec ≪ p^{3/10}`, which the later requirements README already
uses (`:426-429`). PKM §3.6's `r^{2(1+γ)/(m+1)}` carries the same silent restriction `γ ≤ 1/m`.

### 1.5 What the model says about each phase

- **Setup:** not charged in §3.7; `O(|V|)` for every tower variant (A6). Derived P-192
  ordinary aux search `2^74` GAE at `t=48` (encyclopedia `:441-445`) is below rho; the
  supersingular `E'` makes it free (`:516-519`).
- **Per-attempt:** `T`, a polynomial-system decision over the grid `V^m` of `2^N` points,
  `N = m·t ≈ (m/(m+1))·log₂(r·T)` at the optimum (derived from `|V| = 2^t`). Must be
  `r^{o(1)}` at m=4.
- **Yield:** `|V|^m/(m!·r)`, fixed in the mean by the base size alone (KN-FIND-007); at the
  m=4 optimum (`|V| ≈ r^{1/5}`, `T = r^{o(1)}`) it is ≈ `|V|^4/(4!·r) ≈ r^{-1/5}` per attempt (derived).
- **Linear algebra:** `m·|V|² ≈ r^{2/5}` at m=4 — the floor that sets the exponent.
  Memory `|V| ≈ r^{1/5}`.

---

## 2. What the measurements say about A3 (the crux)

All from the PKM Kummer/isogeny tower F4 programme; all `[pcc:unverified]`.

- **Solving degree is not bounded** (measured). Kummer at `p₁`, `m = 4`: `D = 6, 7, 7` at
  `N = 8, 12, 16` (encyclopedia `:178-180`) and **`D ≥ 8` at `N = 20`** (msolve, raw
  presentation, 5 GB cap; `:181`, `:212-218`, verdict NEGATIVE). `m = 3`: `6, 6, 7, 7` at
  `N = 9…18`, `D ≥ 7` at `N = 21, 24` inconclusive (`:216-217`). `m = 2`: `5,5,5,5,6,6`
  (`:169-173`).
- **Cost slope** (measured, derived on rows): `log₂(F4 multiply-adds)` grows **1.6 / 2.1 /
  2.4 bits per tower variable** at `m = 2 / 3 / 4`, against enumeration of `V^{m−1}` at
  `(m−1)/m` = 0.50 / 0.67 / 0.75 and the pair table at 0.50 / 0.33 / 0.50
  (`crypto:research/pdp_root_finder_requirements_20261012/README.md:260-266`; encyclopedia
  `:228-231`). Derived here: extrapolating 2.4 bits/variable at m=4 with
  `N ≈ (4/5)·log₂ r` gives `T ≈ r^{1.9}`, i.e. `γ ≈ 1.9` — far past the `γ < 1/4` budget. This
  is an extrapolation of a 3-point toy slope, not a measurement.
- **Admissible vs measured degree at a 256-bit prime** (derived in requirements
  `:416-438`): admissible Macaulay degree **3 at m=4, 4–5 at m=5**; measured **7 at m=4,
  N ≤ 16, rising** (`:437-438`). Encyclopedia `:233-239` restates it.
- **Theory predicted this** (claimed/derived in the PKM note): Proposition 2
  (`RESEARCH_PKM_TOWER_ORACLE.md:367-392`) gives XL solving degree `≈ N + d` unless `1/S̄`
  is structured; Kummer and Dickson towers are degenerate at infinity, BFS degree of
  regularity `N + 1` (`:394-410`); isogeny towers are not degenerate (`:416-418`). The tower
  "moves the exponent of the degree from `2^t` to `t`; it does not make the degree small"
  (`:391-392`). F4 can beat XL only via falls; the last fall degree is "the one question
  Stage A exists to answer" (`:423-433`).
- **Pre-registered rule** (`RESEARCH_PKM_TOWER_ORACLE.md:663-669`): H0 if the lower 95%
  bound of `β` in `D = α + β·N` is above 0.25; H1 only if upper bound below 0.10. Readings
  so far: m=2 "H0, at the threshold", m=3 and m=4 "inconclusive" (encyclopedia `:222-226`),
  then m=4 NEGATIVE at `N = 20` (`:351-353`).
- **Prime size does not matter** (measured): `D`, width and step count at the P-224 prime
  equal the 31–32-bit values in all 82 cells; multiply-add count identical at 45–224 bits
  (encyclopedia `:311-327`). So the toy `D` ladder is the right object; the open question
  is growth in `N`, not in `p`.
- **Isogeny tower at P-192** (measured, 2026-11-01): `m = 4`, `D = 7` at `N = 12`, the same
  staircase as Kummer (`:1675-1685`).
- **End to end** (measured, ecbench 20–28 bits): Kummer tower 30.3 → 141.3× rho at `w = 0`,
  31.0 → 238.7× at `w = 1` (`:336-346`); tower ÷ plain base of equal size 0.999–1.012
  (`:246-252`): "PKM's structure helps an algebraic solver, not a table" (`:254`).

---

## 3. KN-FIND-007 and the "live lever" (cost-per-relation README)

- `C_collect ≈ |F| × (1/yield) × (cost per attempt)`
  (`crypto:research/cost_per_relation_analysis_20261123/README.md:22`). Same three factors
  as §3.7 steps 2–3.
- **Yield is an exact invariant** (established, per the README `:26-29`): `Σ_r c_D(r) =
  C(B+m−1, m)` is a double count; measured ratio 1.000000 in 288 cells (encyclopedia
  `:629-630`). The **1.582** is a *coverage* headroom, not a yield multiplier (README
  `:30-33`); Sidon `B₃` coverage 1.107/1.1071 (`:31`; encyclopedia `:640-641`).
- **Biased-sampler escape** (conjecture, red-teamed STANDS-WITH-CAVEAT): no cheap
  `o(|mD|)`-memory known-coefficient sampler raises the *independent*-relation rate by a
  super-constant factor; only Frobenius/negation preserve both known logs and `mD`, giving the
  constant `|Aut|` fold of dependent rows (README `:51-61`, `:81-84`; `REDTEAM.md`). MITM is a
  per-attempt check-cost lever, not a yield lever (README `:67-69`).
- **Per-attempt**: ~10× prime-toy probe throughput, not a cost-per-relation number (README
  `:89-93`); binary port unrun, budget-blocked (`:94-97`). Engineering.
- **Exponent via m / relation graph**: double-large-prime graph 2.1× over equal-envelope
  control; constants only, one rung (README `:106-109`).
- **The live lever** (README `:118-125`): not cost per relation but the **solving degree of
  the algebraic presentation**: towers / auxiliary-variable presentations escape the Bézout
  bound (encyclopedia §7 item 5, `:1593-1595`) and Proposition 1's scope (`:1577-1583`), so
  KN-FIND-007 does not govern them. In §3.7 terms: yield (A1) and LA (A5) are fixed; the only
  free variable that can move the exponent toward 2/5 is `T` (A3), plus the relation count
  (A4).
- Citation drift (minor): the README cites encyclopedia `:631-637`, `:1567-1570`,
  `:1587-1589`; in the current file the same text is at `:637-641`, `:1573-1576`,
  `:1593-1595`.

---

## 4. Ledger of every prime-field exponent claim found

| Claim | Source | Status | Derivation / basis |
|--|--|--|--|
| Total ≈ `r^{2/(m+1)}` at `T = r^{o(1)}`; m ≤ 3 cannot beat rho; m=4 `r^{2/5}`; m=5 `r^{1/3}` | PKM `:453-467`; encyclopedia `:157-159` | derived (conditional on A1–A9) | §1.2 above |
| `r^{2(1+γ)/(m+1)}` for `T = r^γ` | PKM `:445-446` | derived; **valid only for γ ≤ 1/m** (this note) | §1.4 |
| β ≥ 1/2 ⇒ width ≥ `2^{N−1}` ⇒ each target ≥ √r | PKM `:442-444` | derived | width `Σ_{k≤βN} C(N,k) = 2^{H(β)N}` (`:437-440`) |
| m=4 beats rho iff `T_dec < p^{1/4}/32`; 256-bit: `T_dec ≲ 2^59`, `|V| ≈ 2^64`, `t = 64`, `N = 256` | requirements `:423-425` | derived | §2.4 model with constants |
| m=5 saturates; `B ≈ 2^51.6`, LA `2^105.5`, `T_dec ≲ 2^76` | requirements `:426-429` | derived | saturation (A9) |
| m=5 "yes iff `T_dec ≪ p^{1/2}`" | breakthrough `:133` | **derived but wrong range** (should be `p^{3/10}`) | this note §1.4 |
| Admissible degree 3 at m=4, 4–5 at m=5; measured 7 rising | requirements `:437-438` | derived vs measured | `C(256,D)` widths, `W²–W^{2.8}` elimination (`:433-437`) |
| Optimal tower `|V| ≈ 2^39` at m=4 for P-192 | encyclopedia `:419-422` | derived | `(m!·r·T)^{1/(m+1)}` |
| XL solving degree ≈ `N + d` (Prop. 2) | PKM `:367-392` | derived (proof sketch) | normal form in `R ≅ F_p^{V^m}` |
| Kummer/Dickson BFS degree of regularity `N + 1` | PKM `:394-405` | derived | top forms `y²` |
| F4 `D` at m=4: 6, 7, 7, ≥ 8 (N = 8…20) | encyclopedia `:178-181`, `:212-218` | measured (`[pcc:unverified]`) | f4_fp_tower; msolve for N=20 |
| F4 cost slope 1.6/2.1/2.4 bits per variable vs enumeration 0.50/0.67/0.75 | requirements `:260-266` | measured rows, derived slopes | three-to-seven times faster growth |
| Pair-table family `S = 0.75·r^{1/6}` (ops `∝ r^{2/3}`); crosses rho only at `r ≈ 22`; ~1.58·10⁶× rho at `2^128` | ledger `:1419-1500`; encyclopedia `:1584-1588` | derived ("a model, not a bound", ledger §11.2) | `ops(F) = F²/(4t) + c·#E/(2kF)` |
| m=3 MITM same `F ∝ #E^{1/3}` optimum, 2–3× worse constant | ledger §11.2 | derived | `3ρ·#E/(kF)` |
| `ksum` cost exponent `p^{2/3}` (pairs) → `p^{5/9}` at k=5, "approaches BSGS, never below" | techniques `:636-638` | claimed (no derivation at that line) | — |
| ksum5 0.700/0.446/0.324/0.217 of tuned pair table at 20/24/28/32 bits; still 5.3–7.3× negation rho | techniques `:648-658` | measured, **gate-validated** (`VALIDATION.json`), no pcc id | constant/slope improvement inside the table family |
| Small-root: decomposition needs `δ ≥ 1/(2(m−1))`; Coppersmith reach `1/(m(m+1)2^{m−2})` = 1/6, 1/24, 1/80 | encyclopedia `:602-606`; breakthrough `:93-96` | derived | m=4 needs δ≈1/5 vs reach 1/80 |
| Lattice MITM: `p/B² = p^{2/3}` per relation for every m | breakthrough `:144-148` | derived | reach cap `B ≤ p^{1/6}` |
| AR EXP-ALPF-032: LA alone `n^{2/m}` > √n at m=3 "even with a free decomposition oracle" | encyclopedia `:590-592` | claimed (AR) | uses `|F| ≈ n^{1/m}` (saturated sizing), not the §3.7 optimum `r^{1/4}` |
| Fitted exponents, ledger A1: S₃ 0.905, subtraction 0.850, mitm2 0.662, mitm3 0.601 vs rho 0.274 | encyclopedia `:579-584` | measured (unit as in source) | 8 sizes `2^9.7…2^23.4` |
| AR engine: exhaustive `N^{1.0}`, MITM m=3 0.67, m=7 0.58, rho 0.50; msolve `|F|^{3.80}` (m=2), `|F|^{4.41}` (m=3) | encyclopedia `:593-598` | measured (AR) | 12–32 bits |
| Subgroup base exponent 0.97 (m=2), 1.00 (m=3) | encyclopedia `:680-685` | measured (AR) | "behaves like a random set" |
| Eisenstein base 0.825 vs orbit 0.752 vs generic 0.691 | encyclopedia `:779-785` | measured, verdict falsified | — |
| Frontier campaign: pair table 0.620 [0.557, 0.663] vs rho 0.435 [0.331, 0.501]; "no IC arm has a fitted cost exponent below rho's" | encyclopedia `:1602-1615` | measured, band-priced, L0 counts | — |
| Kummer tower ecbench ratio grows `0.26 ± 0.28` bits per bit of r | encyclopedia `:254-255` | measured | — |
| AR KN-OPEN-020 Bézout no-go: degree-d predicate ≤ 3d points; descent `Ω(N/B^m)` | encyclopedia `:854-856`, `:1593-1595` | derived (open entry) | towers escape it |
| AR twisted group algebra `Õ(B^m)`, "still worse than MITM" | encyclopedia `:276-279` | claimed (Stage 0) | solving degree `B − 1` |
| Hashed bases: "composed exponent above rho by ≥ 120 bits"; LA alone exceeds rho for every m ≤ 6 | encyclopedia `:950-957` | derived (desk audit), refuted lead | — |
| `S·T² ≳ r/|Aut|` for every table-lookup decomposition | encyclopedia `:1589-1592` | claimed (leads note §6) | — |

---

## 5. What this means for a p^{2/5} target (derived; for the orchestrator)

1. `p^{2/5}` is **exactly** the m=4 linear-algebra floor of the standard IC model; it is
   reachable at m=4 only if per-attempt cost is `p^{o(1)}` *including refutations*. At m=5 it
   needs `T ≤ p^{1/5}`; at m=6 `T ≤ p^{7/30}`; larger m relaxes `T` toward `p^{2/5}` but needs
   a decision oracle for `S_{m+1}` with m unknowns on a grid of `N ≈ log₂ p` variables.
2. Yield (A1) and LA (A5) are fixed by theorem/standard knowledge; relation count (A4) is the
   one structural lever the model leaves untouched (large primes / graph — "Stage B", PKM
   `:463`), and the ledger notes the multigraph cycle threshold is `√K` not `K/2` for m=2
   (ledger §11.2, end), which the pair-table law does not exploit asymptotically.
3. The only measured algebraic oracle with polylog hope (PKM towers) has `D` rising with `N`
   at m=4 and an F4 cost slope ~3× enumeration's; no measured or derived evidence places any
   oracle inside the `γ < 1/4` budget at m=4. The m=3 `N = 21` cell is open and hardware-blocked
   (encyclopedia `:1631-1642`, backlog `XP-20261015-pkm-m3-n21-m4-n20`), but m=3 cannot beat
   rho in this model anyway.
4. The "generalized root finding" route (rootfind oracles) is exact and cheap per table probe
   but "their slopes sit on the pair-table and enumeration floors" (encyclopedia `:265-269`):
   table-class, so inside `S = 0.75·r^{1/6}` scaling.

## 6. Open items

- O1: Is `T` a refutation cost? `D_ref` on non-decomposable targets at m=4 past `N = 16` —
  not separately tabulated in the files read.
- O2: The isogeny tower (non-degenerate at infinity, PKM `:416-418`) has no m=4 cell past
  `N = 12`; it is the only family whose `D` theory does not predict `N + 1`.
- O3: The saturation-corrected law (§1.4) should be checked against the remaining notes that
  quote the m=5 budget (breakthrough `:133`).
- O4: Large-prime / graph relation-count reduction at m = 4 (A4) is an unpriced lever; no
  prime-field record found that fits its exponent.
- O5: KN-FIND-007 text not read directly (AR checkout absent); the in-repo Lean `sum_count`
  proves the mean identity for arbitrary patterns.
- O6: `ksum` `p^{5/9}` claim (techniques `:637`) has no derivation at that line.

## 7. Second-reader spot check (2026-11-29)

Re-checked against the files, all matched: encyclopedia `:157-159` (m<=3 / r^{2/5} / r^{1/3}
quote); PKM `RESEARCH_PKM_TOWER_ORACLE.md:453-457` (cost formula and optimum);
cost-per-relation README `:22` and `:118-121` (C_collect formula, live lever, and the
stale `:1567-1570` cite); breakthrough `:133` ("yes iff T_dec << p^{1/2}") and requirements
`:423-429` (m=4 and saturated m=5 budgets); techniques `:636-638` (ksum p^{5/9} claim).
Re-derived: m=4 optimum |V| ~ r^{1/5}, yield ~ r^{-1/5}; saturation threshold gamma = 1/m;
m=5 beats rho iff gamma < 3/10. No corrections needed. research-kb MCP still unreachable.
