# Lattice-based PDP over prime fields: proof-based evaluation (v2, audited)

Benchmark: p = 2^31 − 1 = 2147483647, curve y² = x³ − 3x + 21, factor base
V = {x ∈ [1,B]}, B = 1536, m = 3 points per relation, S₄ from Semaev's
summation polynomials. Incumbent: ~104 ms per target relation budget,
relation-stage slope α = 0.716.

v2 incorporates two hostile audits (delphi: gpt-6.2-astra and
claude-mythos-5-1). Both found that the v1 inference "large determinant ⟹ no
usable vector" was too weak; astra supplied the stronger argument used here.
The result is now **reduction-independent**: it excludes every algorithm (LLL,
BKZ, exact SVP), not just LLL. The audits also found three presentation errors
in v1, corrected in §3.

---

## 1. Theorem (pivot bound): no Howgrave–Graham vector at the benchmark

Construction C_t: f ∈ Z[x₁..xₙ] with lm(f) = δ·(1,…,1) and leading coefficient
exactly 1. Lattice rows

    x^a · f^j · p^(t−j),     0 ≤ j ≤ t,  a ∈ {0,…,δ−1}ⁿ,

column m scaled by X^|m|. N = δⁿ(t+1) rows.

**Claim.** If X^(nδ) ≥ p, then every nonzero v ∈ L_t has ‖v‖_∞ ≥ p^t. Hence
λ₁(L_t) = p^t (attained by the constant row p^t·1), while the Howgrave–Graham
threshold is p^t/√w < p^t. No vector satisfies the HG norm condition — for any
reduction algorithm, including exact SVP.

The argument uses only three facts: shifts are non-negative, leading monomials
are distinct, and the leading coefficient is 1. It therefore applies verbatim
to every standard shift family x^a f^j p^(t−j) with a ≥ 0 — including the larger
"square" family (N = (tδ+1)ⁿ) whose determinant gives the p^(2/((n+1)δ)) = p^(1/8)
bound quoted in the earlier programme brief. The 1/8 and 1/4 figures are two
estimates for two shift sets; both are blocked by the same pivot condition at
B. This is why the disagreement about the constant does not matter.

*Proof.* Row (a,j) has leading monomial a + jδ and leading coefficient 1. The
map (a,j) ↦ a + jδ is injective because each coordinate of a lies in [0,δ−1].
In any nonzero integer combination, let (a*,j*) be the row with the largest
leading monomial under a monomial order. Every other row's support lies weakly
below its own leading monomial, so none can touch the coordinate a* + j*δ; that
coordinate equals the combination coefficient times

    p^(t−j*) · X^|a* + j*δ|  ≥  p^(t−j*) · X^(nδ j*)  ≥  p^t.

The row (0,0) is exactly p^t·1, so the bound is attained. ∎

**Condition at the benchmark.** n = 3, δ = 4, so the hypothesis is X¹² ≥ p.
At X = B:

    B¹² = 172,462,464,674,787,958,108,367,218,731,066,064,896
    p   = 2,147,483,647

B¹² has 128 bits, p has 31; the hypothesis holds with 97 bits to spare. The
boundary is X = p^(1/12) = 5.993, so the theorem applies to *every* factor-base
bound from 6 upward — not merely at 1536. The measurement in §2 crosses exactly
this boundary.

**Univariate analogue.** Same argument with rows xⁱ f^j p^(t−j), 0 ≤ i < δ:
the condition is X^δ ≥ p, i.e. X ≥ p^(1/4) = 215.27, and then λ₁ = p^t and no
HG vector exists. B⁴ = 5,566,277,615,616 > p by 12 bits.

**What the theorem does and does not say.** It is a statement about the family
C_t and the HG extraction criterion. It does not say no polynomial in the row
span vanishes at the root over Z: such vectors exist (the span has codimension
1 in the ambient monomial space), but they have norm ≥ p^t and are not
certified by any norm bound; finding one is the open problem, and §2 measures
that it does not happen at B in 144 runs. It also does not cover other shift
sets or other lattice encodings — see the evasion analysis in §4.

**Relation to the v1 determinant estimate.** The determinant route gave the [pcc:unverified]
same threshold asymptotically: per-variable β(t) = t/(n(δ−1)+nδt) → 1/(nδ) =
1/12, certified volume p^(1/4). The determinant identity was verified exactly
(`projection_check.sage`: the 128×128 and 192×192 leading-monomial projection
matrices match the closed form bit-for-bit, 16211 and 39486 bits). The pivot
argument supersedes it: it is stronger (no algorithm, not just LLL) and simpler.
The LLL-guarantee shortfall table from v1 (131.0, 195.2, 259.4, 387.7, 708.2,
1348.8 bits at t = 1,2,3,5,10,20) is retained only as a statement about the
LLL *guarantee*, which is loose here because the lattice is anisotropic; it is
not the actual distance to a usable vector. The actual gap is the factor √w
(22.6 at t = 1, 41.6 at t = 2).

---

## 2. Measurements

**Univariate** (`univariate_test.sage`, 60 + 60 planted roots, all reduced rows
scanned, exact integer evaluation at the root):

| regime | X | recovered |
|---|---|---|
| inside the theorem | 100 (< 215.27) | 46 / 60 |
| at the benchmark | 1536 (> 215.27) | **0 / 60** |

By t: inside gives 2/10, 6/10, 8/10, 10/10, 10/10, 10/10 for t = 1,2,3,5,8,12;
at X = 1536, 0/10 at every t. 95% Clopper–Pearson upper bound on the benchmark
failure rate: 4.9%. The theorem, not the statistic, is the proof.

**Multivariate** (`jm_experiment.sage`, 144 runs, seed 23, 6 trials per cell, [pcc:unverified]
all revised rows scanned, genuine decompositions verified by f(root) ≡ 0 mod p,
144/144):

| beta | X | Semaev t=1 | Semaev t=2 | control t=1 | control t=2 |
|---|---|---|---|---|---|
| 0.02 | 2 | 0/6 | **6/6** | 5/6 | **6/6** |
| 0.03 | 2 | 0/6 | 4/6 | 5/6 | **6/6** |
| 0.05 | 4 | 0/6 | **6/6** | **6/6** | **6/6** |
| 0.17 | 39 | 0/6 | 0/6 | 0/6 | 1/6 |
| 0.25 | 115 | 0/6 | 1/6 | 0/6 | 0/6 |
| 0.3415 | 1538 | 0/6 | 0/6 | 0/6 | 0/6 |

The small-beta rows are the positive control, and they sit exactly where the
theorem says recovery is possible (X < p^(1/12) = 5.99: X = 2, 4). At X = 39
and above there is nothing systematic. Two isolated hits (control 1/6 at 0.17,
Semaev 1/6 at 0.25) are reported; they are non-HG coincidences of the kind the
theorem explicitly leaves open, at ~1/6 in a single cell, and they vanish by
beta ≥ 0.30. A relation source needs ~3.6 hits per target at B = 1536.

**False-negative diagnostic** (`l0_diagnostic.sage`, audit request O4b). The
attack lattice L contains exactly the polynomials h with h(root) ≡ 0 mod p^t.
The sublattice L₀ = {h ∈ L : h(root) = 0 over Z} is the set an attacker must hit;
it is computable because the root is planted. If some short vanishing vector
existed and LLL merely missed it, λ₁(L₀) would be below the HG threshold. At
X = B, t = 1: λ₁(L₀) = 2^{32.79} and 2^{32.90} over two instances, i.e.
3.46 and 3.74 × p^t, against an HG threshold of 2^{26}; t = 2: 2^{63.79} and
2^{63.90} = 3.46/3.74 × p^t against 2^{56}. So even with the root handed over,
the shortest vanishing vector is ~5–7 bits above the extraction threshold and
strictly above p^t, as the pivot theorem requires. There is no missed short
vector to find.

**Canary** (`canary.sage`, audit request A5): f = (x₁x₂x₃)⁴ − 1, root (1,1,1),
t = 1, X = 1. This polynomial vanishes exactly at the root, so a short witness
is in the row span by construction. The pipeline reports 64 hits (all 64
translates of f), dimension 128 → 128. The multivariate construction, reduction
and recovery loop is therefore functional independently of the Semaev
coefficient generator.

**Shape facts** (`s4_shape.sage`): S₄(x₁,x₂,x₃,x_R) has total degree 12, degree
4 per variable, full 5×5×5 = 125-monomial box support, and leading coefficient
exactly 1 as a polynomial in x_R (so there is no bad x_R; checked symbolically).
The theorem's hypotheses hold on the real object.

---

## 3. Audit: what was accepted and what changed

Two hostile reviews were run (delphi, gpt-6.2-astra and claude-mythos-5-1; [pcc:unverified]
prompt and answers in audit/audit-prompt.txt, audit/audit-astra.txt, audit/audit-mythos51.txt).
Verdicts: astra "BROKEN as a no-go ... the narrower no-go for HG certificates in
C_t is sound"; mythos "SOUND WITH FIXES". Both converged on the same repair: the
determinant/LLL route is the wrong instrument, the pivot argument is the right
one, and the multivariate path needed a positive control. Accepted:

1. **Replaced the determinant inference with the pivot proof** (§1). New result
   is stronger and does not rely on LLL's guarantee or on any heuristic about
   shortest vectors.
2. **HG display error (v1).** The condition rearranges to
   `X^(D/2) < p^(t/2)·2^(−(N−1)/4)/√w`, i.e. √w in the denominator. v1 printed
   it multiplicatively; the displayed inequality was looser than the real one by
   a factor w/2^(1/4). The code and the bit-shortfall computation already used
   the denominator form; only the prose was wrong.
3. **"131-bit gap" was mislabelled.** It is the shortfall of the LLL guarantee,
   not the true distance. The true distance at t=1 is the factor √w ≈ 22.6.
4. **Row scan.** v1 checked only the first 5 reduced rows; changed to all rows,
   and all reported numbers above are from the all-rows version.
5. **Positive control for the multivariate path** added (small-beta rows and the
   canary), since v1's only positive control exercised the univariate code.
6. **Unscale divisibility** should be impossible to fail (every reduced vector
   is an integer combination of scaled rows); it is now an assertion, not a skip.
7. **False-negative diagnostic** added (`l0_diagnostic.sage`): the shortest
   vector of the exact-vanishing sublattice is 3.5–3.7 × p^t, above the HG
   threshold even with the root known. This closes the "LLL missed it" gap.
8. **Theorem generalised** from C_t to any non-negative shift family with
   distinct leading monomials, which subsumes the square family behind the
   old 1/8 figure.
9. **Centring does not rescue.** Writing x_i = B/2 + y_i halves the box to 768;
   768^12 = 2^115 still exceeds p, so the pivot condition still holds. The
   audit's 10.5-bit saving is real but three orders of magnitude short.
10. **Coefficient handling confirmed.** The polynomial ring is over ZZ (not
    GF(p)), and coefficients are centred to [−p/2, p/2] before the lattice is
    built, so the observed absence of j = 2 collapses is not a floating-mod-p
    artefact. The univariate post-normalisation polynomial is re-centred, so its
    integer leading coefficient is exactly 1.

Not accepted: nothing material. The open scope that remains is *non-shift*
encodings (group/relation lattices, CVP/SVP formulations without a small-root
shift family) and non-HG witnesses inside a shift family. Both are stated as
limits in §1 and §4 rather than claimed away; the audits produced no concrete
candidate in either class that survives the budget.

---

## 4. Evasion: the one construction that escapes the theorem (and its price)

The audit's concrete evasion: guess an unordered pair (x₁,x₂), specialize the
third coordinate, and cover [1,B] by 91 intervals of width ≤ 17; translate each
interval to |u| ≤ 8 and run univariate Coppersmith with X = 8, which is inside
the theorem's regime (8⁴ = 4096 < p). Dimension 7 per block, rows
`p·uⁱ (0≤i<4)`, `uⁱg(u) (0≤i<3)`.

This is a genuine escape from the *per-block* bound: each block is small enough
that a short witness exists. It is not an escape from the *budget*:

    91 × C(1537,2) = 91 × 1,180,416 = 107,417,856 blocks per target,

before factoring or verification. The 104 ms budget therefore allows
0.104/1.074e8 = **0.97 ns per block** — below one cache-missing memory access,
so the evasion fails before any constant-factor argument. At a realistic 1 µs
per block it is 107 s per target, ~10³× over; at 10 µs, ~10⁴×. It is also
dominated by the direct quartic root-finder on the same fibers, which searches
the whole fiber without the 91-way split, and that direct path is the
already-closed tableless enumeration (~1,400× over budget).

So the negative stands at the operational level, with the precise statement:
*no construction in C_t can produce an HG witness at B for any t; the only
known escape pays a B/17 block factor on top of enumeration that is already
three orders of magnitude over budget.*

---

## 5. Status of the model reports

| claim | status |
|---|---|
| "JM gives β ≤ 1/8" | Reproduced for the larger square shift family (determinant p^(2/((n+1)δ)) = p^(1/8)); C_t gives p^(1/4). Both are moot: the pivot theorem blocks every such family at X ≥ p^(1/12) = 5.99, and B = 1536. |
| "β ≤ 1/8 vs needed log_p B = 0.3415" (astra v1) | Conflates per-variable and product bounds. Correct: certified volume p^(1/4) vs required p^1.0244. |
| "all small-root lattices have β < 1 by construction" (mythos v1) | Now proved for C_t in the strong form (λ₁ = p^t whenever X^(nδ) ≥ p); not proved for arbitrary lattices. |
| "no lattice-based PDP has ever been measured" | Negative literature claim; no counterexample found, not proof. |
| Oct-2026 subexponential line | Unverified; excluded from every claim. |

---

## 6. Reproduce

```sh
cd ~/.delphi/tasks/pdp-lattice-20261203/proof
python3 pivot_check.py                         # exact pivot inequality, t=1..40
python3 lattice_bound.py                       # determinant route (v1, retained)
python3 verify.py                              # machine-checked summary -> CERTIFICATE.json
~/.local/bin/sage projection_check.sage        # det identity, exact integers
~/.local/bin/sage canary.sage                  # multivariate loop canary
~/.local/bin/sage univariate_test.sage 3 uni3.jsonl
~/.local/bin/sage jm_experiment.sage 23 6 jm_trials.jsonl 1,2 0.02,0.03,0.05,0.17,0.25,0.3415
```

Artifacts: `uni3.jsonl` (per-run records: seed, root, t, X, dimension,
first-vector norm vs HG bound, hit rows), `jm_trials.jsonl` (same, Semaev and
same-support control), `CERTIFICATE.json`, `s4_shape.txt`,
`projection_check.json`, `canary.json`, `pivot_check.json`, `l0_diagnostic.json`.

### Artifact hashes

```
fecd702c25ebb8f79027093f6c0da9c98f3fcba3bbbc0b2ef9b10c7856bee5be  lattice_bound.py
30e25ea87d5f49ab2d07039aa4c7b37efdcb3a6319a2b5d3e0ce3ebb4542ab3b  verify.py
121c673add54b6489eadbf67ca9d3d69acd122b2239b89a52af860e5240f23df  pivot_check.py
91186f1fb6ab3fc8614245adf0f98fa5ec8f1394867c8e06ee14a18367dbce62  projection_check.sage
ed59f17b48aa1ccfd4bacd4498fac9be245bcbca2edc55723f6fd676e8943249  univariate_test.sage
da72f735bb791e45c79424508ee8db499885ed669016e1ef3cf02eafcd88f4a4  jm_experiment.sage
2d706e806e5aa0fdc3940c1973f622e9405ee439adc9af2838ebaa59080ed1b7  s4_shape.sage
7d118c1111fbd49738df6e8279812879fd06569b150de04ac90784b59a2d4b0c  canary.sage
1f459a2c1c7ad18893cf06f10e6ea29fa72917b63bb11957cbc04bead2ad76c2  l0_diagnostic.sage
35bab853b13093256eab73c877f99af9d1cc31ee83b0234d2dfa61664cd9f3ea  uni3.jsonl
7fb355abd5fbb86fbf733c06cef6c8d83370751e33fdbe198b3d8be50dda928e  jm_trials.jsonl
61f448818918ffee6f0fadf8869c2a294c396e448c2f20d84e2272a303b0c04e  CERTIFICATE.json
84359d73ee975bfb15bc7be194747d596c93aed7db3f55bc1e6dffb68d20fc4d  s4_shape.txt
c140caf37515b18b566d44d0f764cd52563a5bd2ae1bc2f958a0c8aa5747f5d8  projection_check.json
428475b859427f6980386da712bc25019ccf9810859a27135d5cdb97d952a9e6  canary.json
9a852539083eb16db66b3f2b66bb49fa57accd91d5f01de2117569be1b2f947c  pivot_check.json
137de514b1647f003462c7485a16f4e655c74ce7d2933e9b3df2e5c2a1e2b8d5  l0_diagnostic.json
```
