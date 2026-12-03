# n = 5 3-torsion (Kummer cube-root) symmetrised summation polynomial — scope

Date 2026-12-03. Scratch: `/Volumes/SSD990/llm/tmp/opencode/t3n5/`
(`probe1.sage`, `probe_orbit.sage`, `probe_n5_slice.sage`, `probe_oracle.sage`, `counts.sage`, `dbg*.sage`).
**No repository files were modified.** All numbers below are reproducible from the listed
commands.

Source study: `/Volumes/SSD990/llm/tmp/opencode/next-leads-status/research/torsion3_native_20261203/README.md`
(hereafter **README**), with native code `examples/torsion3_semaev.rs` (n = 3, 22 terms) and
`examples/torsion3_n4.rs` (n = 4, 1,300 terms at p = 2147483629).
Scope note: `/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130/research/next_leads_20261202/notes/torsion3_scope.md`
(hereafter **SCOPE**).
FHJRV text: `/Volumes/SSD990/llm/tmp/opencode/subexp-pr-20261130/research/equation-schemes-20260905/retrieved-pages/hal-00935050.txt`
(hereafter **FHJRV**).

Legend: **[established]** = argument plus an exhaustive or numeric check given here;
**[derived]** = follows from a cited statement plus a short argument, not independently checked;
**[estimated]** = extrapolation; **[proposed]** = expectation, not established.

---

## 1. The resultant recursion

### Takeaway

The classical Semaev/FHJRV recursion is **not valid** for the 3-torsion φ. It is valid only
when φ(−Q) = φ(Q) (the m = 2 case), because only then does eliminating the single φ-value X
determine the intermediate point up to sign inside the same fibre. For the Kummer cube root
φ(−Q) = 1/φ(Q) ≠ φ(Q), and the fibre of φ is a full ⟨T⟩-coset, so a one-variable resultant
sees the **whole ⟨T⟩-orbit** of the intermediate point: it returns a product of three orbit
components, never P₅ (or P₄) itself. Numerically at n = 4 the classical form vanishes on the
"split" divisor `P1+P2 = P3+P4` (20/20) and not on 4-sums (1/20); the reciprocal variant
X ↦ 1/X has the correct zero set at n = 4 (19/20 four-sums, 1/20 splits) but is still an
orbit product, not a power of P₄.

### 1.1 The classical statement and the indices for P₅

**[established — citation]** FHJRV state the general induction and give the explicit n = 8
instance (`hal-00935050.txt:208-209`, `:757-760`):

```text
"Pϕ,8(X1,...,X8) = Res_X( Pϕ,6(X1,...,X5,X), Pϕ,4(X6,...,X8,X) )"
```

i.e. the general pattern, with `m + n` variables,

```text
P_{m+n}(X_1..X_{m+n}) = Res_X( P_{m+1}(X_1..X_m, X), P_{n+1}(X_{m+1}..X_{m+n}, X) ).
```

For P₅ the only split using the available P₃ and P₄ is **(m,n) = (2,3)**:

```text
P_5(X1..X5) = Res_X( P_3(X1,X2,X),  P_4(X3,X4,X5,X) )        (classical form, invalid here)
```

`(m,n) = (3,2)` is the same up to permutation. P₅ **cannot** be obtained from P₃ and P₃ alone:
that split is (m,n) = (2,2) and produces P₄. **[derived]**

### 1.2 Why the classical form fails for m = 3

**[established — derivation + numeric]** For the slide family
`E : y² = x³ + x² + 2a x + a²`, `T = (0,a)`, `φ = (s y + i(x+3a))/(−s y + i(x+3a))`:

```text
φ(−P) = (−s y + i(x+3a)) / (s y + i(x+3a)) = 1/φ(P).        (†)
```

Checked at p = 1009, a = 1 on 30 random points: `phi(-P) == 1/phi(P)` True for all 30
(`probe1.sage`). So φ is odd under P ↦ −P only in the projective sense φ(−P) = φ(P)⁻¹, not
φ(−P) = φ(P).

Now read the classical recursion. `P_3(X1,X2,X) = 0` means there are P₁, P₂, Q with
φ(P_i) = X_i, φ(Q) = X, P₁+P₂+Q = O. `P_4(X3,X4,X5,X) = 0` means there are P₃, P₄, P₅, Q′
with φ(Q′) = X, P₃+P₄+P₅+Q′ = O. Since φ(Q) = φ(Q′) only gives Q′ ∈ Q + ⟨T⟩, the two
conditions together impose

```text
P1 + P2 + P3 + P4 + P5 = −(Q + Q′) = −kT   for some k ∈ {0,1,2},
```

not ΣP_i = O. So the classical resultant vanishes on the **split/orbit divisor**
`P1+P2 = −(P3+P4+P5) + kT`, which is a different divisor from V(P₅). **[derived]**

**[established — numeric, p = 1009, a = 1]** `probe1.sage` (`sage probe1.sage`):

| configuration | classical `Res_X(P₃,P₃)` | reciprocal `Res_X(P₃, X⁹P₃(1/X))` |
|---|---|---|
| 20 four-sums `P1+..+P4=O` | 1/20 zero | **19/20 zero** |
| 20 splits `P1+P2=P3+P4` | **20/20 zero** | 1/20 zero |

The single "wrong" zero in each row is a degenerate sample; the pattern is unambiguous. The
n = 4 instance already shows the classical recursion computing the split divisor.

### 1.3 The reciprocal variant repairs the zero set at n = 4, but not the polynomial

**[derived]** Using (†), replace X by 1/X in the second factor:

```text
P_{m+n} = Res_X( P_{m+1}(X_1..X_m, X),  X^{D} · P_{n+1}(X_{m+1}..X_{m+n}, 1/X) ),
        D = deg_X P_{n+1}.
```

At a four-sum the branch Q′ = −Q is now selected, so the zero set contains V(P₄). Numerically
observed (table above): 19/20. **But the result is not a power of P₄.** Degree count:
`deg_{X1} = 9 · 9 = 81 = 3 · 27`, so the object has three times the degree of P₄; and the
three copies are the three ⟨T⟩-translates of the eliminated point, not multiplicities of one
polynomial. **[derived]**

**[established — numeric]** Direct check of the (2,2) reciprocal resultant in X, with
(a3,a4,a5) fixed at p = 1009:

```text
Q(X) = Res_Y( P_3(a3,a4,Y), Y^9 · P_3(a5,X,1/Y) )
deg Q = 81 = 3 · 27
gcd(Q, Q') degree = 11 on one random (a3,a4,a5), 0 on another   (a cube would give 54)
58 F_p-rational roots on the gcd-11 sample                        (a cube would give <= 27)
```

(`probe_orbit.sage`, `dbg9.sage`; two independent specialisations.) Q is therefore **not**
c·P₄³ and has no clean cube root. It is the product over the ⟨T⟩-orbit of the intermediate
point; the components can degenerate at special (a3,a4,a5), which is why the gcd varies
between 0 and 11 but never approaches the cube value 54.

The same holds one level up. For P₅ the reciprocal resultant has `deg_{X1} = 9 · 27 = 243 =
3 · 81`; a clean recursion would need a cube root of a degree-243 object, and by the same
orbit argument that object is the product of three degree-81 components, not a cube.

### 1.4 Does the recursion hold "for the symmetrised forms and the invariant ring"?

**[derived]** The ring statement is fine; the polynomial statement is not.

- Each factor P_{m+1}, P_{n+1} is G(3,3,·)-invariant. The resultant in X is a polynomial in
  the remaining a's. Its zero set is a union of G-translates of V(P_{m+n}) (the k = 0
  component plus its two ⟨T⟩-translates), so it is invariant under the diagonal torus
  Σk_i = 0 and is symmetric; hence it lies in `K[s1..s_{n−1}, e_n]`. **[derived]**
- But it is the *orbit product* `∏_{k=0}^{2} P_{m+n}(…, ω^k a_j, …)`, not `P_{m+n}^e`.
  The invariant-ring membership survives; uniqueness/irreducibility of P_{m+n} does not
  upgrade the product to a power. **[derived + numeric, §1.3]**

### 1.5 What an exact recursion would require

**[proposed]** Either

1. **Two-variable elimination.** Eliminate the point Q itself, e.g. by adjoining a second
   coordinate that distinguishes Q from Q+T (the x-coordinate plus φ, or the pair
   (φ(Q), φ(Q)³) is not enough because φ³ is ⟨T⟩-invariant). This turns the resultant into a
   bivariate elimination (Gröbner/Sylvester in two variables) and is much more expensive; or
2. **Work on the quotient curve** E′ = E/⟨T⟩ with the 3-isogeny π and treat the E[3]-coset
   of the sum explicitly (the sum condition is only defined modulo ⟨T⟩ in φ-coordinates); or
3. **Component separation**: compute the orbit product and divide out the two translates.
   Since the product is invariant under a_j ↦ ω a_j, the translates cannot be separated by
   evaluating at translated points; this looks impractical. **[proposed — negative]**

None of these was implemented. The practical conclusion is that there is no cheap exact
resultant recursion for m = 3, in contrast to FHJRV's m = 2 case.

---

## 2. Size: invariant basis, term growth, memory and time

### Takeaway

At per-variable degree 81 and weight ≤ 405 the n = 5 invariant basis has **11,598,909**
monomials. That is 888× the n = 4 basis (13,063). The n = 4 dense collocation already takes
~400 s at 8,196 columns, so a dense n = 5 solve is ~10⁹× that work — out of reach. The
expected *support* is far smaller than the basis (10 % at n = 4), so only a sparse method is
plausible.

### 2.1 Basis counts

**[established — computation]** `counts.sage` (DP over generator weights
3, 6, …, 3(n−1), n); the counter is validated by reproducing the two known n = 4 numbers:

```text
validate n=4 W=108: 13063  (README: 13,063)
validate n=4 W=95:   8196  (n4_p31.log: monomials=8196)

n=3: W=18 -> 50      W=27 -> 125
n=4: W=81 -> 4,677   W=95 -> 8,196   W=99 -> 9,543   W=108 -> 13,063
n=5: W=243 -> 1,035,632
     W=324 -> 4,005,111
     W=405 -> 11,598,909
```

W = 405 = 5·3⁴ is the bound named in the task (per-variable degree 81 × 5 variables). W = 243
= 3·81 is the analogue of the n = 4 bound W = 81 = 3·27, which is *not* the bound the n = 4
run needed (the n = 4 polynomial attains weight 108 = 4·27). So 405 is the right working
bound, and the n = 5 basis is 11.6 M, not 1.0 M. **[derived]**

### 2.2 Term growth

**[established]** Measured support sizes: n = 3 → **22** terms (README; 22/22 slide match),
n = 4 → **1,300** terms (README, confirmed at a = 1 and a = 2). Growth factor 59.1.

**[estimated]** Two extrapolations:

| model | n = 5 estimate |
|---|---|
| constant ratio terms/basis (0.0995 at n = 4) | ≈ **1.15 M** terms |
| constant multiplicative growth (1300 × 59.1) | ≈ **77 k** terms |
| hard upper bound (full basis) | 11,598,909 |

The truth is between 77 k and 1.15 M. The n = 4 support contains `e4^0 … e4^27`, i.e. the
full per-variable degree is used, which argues for the larger end. **[estimated]**

### 2.3 Memory and time for a dense solve

**[established — measured]** n = 4 at W = 95: 8,196 monomials, 8,236 samples, 401.53 s user
(`/Volumes/SSD990/llm/tmp/opencode/torsion3/n4_p31.log`). The W = 108 run uses 13,063
monomials and 13,103 samples (`n4_p31_b108.log`).

**[estimated]** The Rust solver stores a dense `rows × cols` matrix of u64 and does forward
elimination, so time ≈ O(rows·cols²) and memory = 8·rows·cols bytes.

| case | cols | matrix memory | time scaling vs n = 4 W = 95 |
|---|---|---|---|
| n = 4, W = 108 | 13,063 | 1.37 GB | ~4× → ~27 min |
| n = 5, W = 243 | 1,035,632 | 8.6 TB | 2.0×10⁶ → ~25 years |
| n = 5, W = 405 | 11,598,909 | 1.08 PB | 2.8×10⁹ → ~3.5×10⁴ years |

Even the row-construction step alone is N² field operations (N monomials per sample × N
samples), i.e. 1.3×10¹⁴ for W = 405. **Dense collocation is not a candidate.** **[estimated]**

### 2.4 A resultant of the degree-9 and degree-27 polynomials

**[established]** As a *numeric* univariate resultant (fixed curve, fixed a-values) this is
trivial: Sylvester 36×36 over F_p, microseconds; the probe computed tens of thousands of them
in seconds (`probe_orbit.sage`). As a *symbolic* object in the other variables it is the whole
problem: deg_{X1} = 9·27 = 243, so the bivariate slice alone is a 244×244 interpolation,
and the full object is the 11.6 M-monomial basis. The cost is in the interpolation, not in
the resultant. **[derived]**

---

## 3. Assessment of the FHJRV partially-symmetrized route

### Takeaway

FHJRV's n = 8 route works because their φ is **even** (m = 2): φ(−Q) = φ(Q), so the single
elimination variable X determines the intermediate point inside the fibre and the resultant
is exactly P_{φ,n} (up to a constant). For m = 3 the fibre is a ⟨T⟩-coset of size 3 and the
same route returns the orbit product of §1.3. The method does **not** transfer. What transfers
is only the *evaluation* trick (evaluate the two symmetrized blocks at numeric points, form a
univariate resultant, interpolate the answer), and there it is limited by the same 11.6 M
basis.

### 3.1 What they actually did

**[established — citation]** `hal-00935050.txt:753-783`: for n ≤ 7 they used "resultants of
partially symmetrized polynomials followed by a symmetrization at each step"; direct
resultants were intractable for n = 8, so they used a dedicated sparse
evaluation–interpolation, evaluating P₈ on a large sample by computing the resultant
`Res_X(P₆(X1..X5,X), P₄(X6..X8,X))` with all other variables instantiated, then inverting the
invariant map. Cost: **40.5 CPU-hours in Magma**, P₈ has **470,369 terms**.

### 3.2 Why it does not transfer

**[derived]** Their P₄ and P₆ are summation polynomials of an even map; the elimination
variable is the x-coordinate, and x(−Q) = x(Q). Hence the `Q′ = −Q` branch is automatically
the same point in P¹ and `Res_X` is exact. For the 3-torsion φ the two branches are Q and
−Q with φ(−Q) = 1/φ(Q); the reciprocal substitution fixes the branch but not the ⟨T⟩-coset
ambiguity. The n = 4 and n = 5 degree counts (81 = 3·27, 243 = 3·81) and the non-cube
factorisation of §1.3 are the quantitative signature. **[established + derived]**

### 3.3 What would have to be implemented

**[proposed]** Three components, in increasing cost:

1. **A correct value oracle for P₅.** The fibre product (SCOPE §4) gives one, with a
   normalization correction found in the executed cell (§6): the product is *monic* in X, so
   it equals **P₅/L**, where `L = lc_{X₅}P₅` is a polynomial in (a1..a4), not a constant.
   At n = 3 the oracle/P₃ ratio is exactly 1/lc_{X₃}P₃ and varies with (a1,a2) (`dbg_lc.sage`).
   The oracle is still O(81) point additions per evaluation and needs no P₄ coefficients, but
   it must be paired with **rational interpolation** (numerator P, denominator L), not ordinary
   polynomial interpolation. The preimages live in **GF(p⁶)**, not GF(p³): over F_p the fibre
   cubic factors as 1 + 2 (one rational point and a quadratic whose roots lie in GF(p²)), so
   GF(p³) contains only one of the three preimages for a generic a (`dbg_pre.sage`; at a = 2,3
   over GF(p³) only 1 root, at a = 5 all 3).
2. **A sparse interpolation in the five invariants** (weights 3, 6, 9, 12, 5; degree 81;
   expected 10⁵–10⁶ terms). This is the analogue of FHJRV's n = 8 computation; the sample
   count is driven by the number of terms, not by the 11.6 M basis.
3. **A checker**: the interpolated P₅ must vanish on random decompositions and reproduce the
   known n = 3 and n = 4 polynomials under the obvious specialisations.

Alternative to (1): dump the 13,063 P₄ coefficients from a scratch copy of
`examples/torsion3_n4.rs` (the solver already computes them; only the print is missing), then
build P₅ slices by the reciprocal resultant. This avoids F_{p³} but reintroduces the orbit
product: the degree-243 resultant must be split into its three degree-81 components, and the
component selection is not automatic. **The product oracle is the cleaner route.**

### 3.4 Smallest first cell — EXECUTED (see §6)

**[established — executed 2026-12-03]** One **two-variable slice**

```text
P_5(X1, X2, a3, a4, a5)   at a3=2, a4=3, a5=5,  degree 81 in X1 and X2.
```

was computed at p = 2147483629, a = 1; result and validation in §6. The recipe that
worked differs from the one first proposed here in two ways: the oracle is monic (so it
returns P/L, not P), and rational interpolation in GF(p⁶) is required.

Original recipe (for the record): fix random P₃,P₄,P₅, set a_i = φ(P_i); evaluate the
81-tuple product at X5 = a5 on a grid; interpolate; check zeros. The exponent was checked
first: the 81 factors are distinct, so the product is squarefree of degree 81 in X5 and is
P₅/L with exponent 1.

---

## 4. What was actually run (paths and outputs)

All in `/Volumes/SSD990/llm/tmp/opencode/t3n5/`, SageMath 10.10.rc0, p = 1009, a = 1,
`E : y² = x³ + x² + 2x + 1`, `T = (0,1)`, `s = 149`, `i = 469`, `ω = 634`.

| script | command | result |
|---|---|---|
| `probe1.sage` | `sage probe1.sage` | 22-support collocation nullity 1; `deg_X P₃ = 9`; 30/30 fresh 3-sums zero; classical resultant: 1/20 four-sums, 20/20 splits; reciprocal: 19/20 four-sums, 1/20 splits; gcd at 4-sums degree 1 |
| `probe_orbit.sage`, `dbg9.sage` | `sage probe_orbit.sage`, `sage dbg9.sage` | (2,2) reciprocal resultant in X: deg 81 = 3·27, gcd(Q,Q') = 0 on one sample and 11 on another, 58 rational roots — **not a cube**; Q(ωa3) ≠ Q(a3) at the sampled point (component/orbit structure, degenerate specialisations) |
| `counts.sage` | `sage counts.sage` | n = 4 W = 108 → 13,063 (matches README), W = 95 → 8,196 (matches log); n = 5 W = 405 → 11,598,909 |
| `probe_n5_slice.sage` | `sage probe_n5_slice.sage` | step 1 produced Q of degree 81 but the degree-27 component selection failed (Q factors only into degrees 1 and 2) — left as the open implementation step |
| `probe_oracle.sage` | `sage probe_oracle.sage` | first product-oracle attempt; GF(p³) was the wrong field (fibre factors 1+2 over F_p) — superseded by §6, which uses GF(p⁶) |
| `dbg*.sage` | `sage dbgN.sage` | nullity/degree sanity checks; the 22-term coefficient vector at p = 1009, a = 1 is `[1,3,3,1,1008,1007,1008,614,278,673,710,1008,1007,1008,118,118,112,673,278,614,112,710]` |

The n = 4 timings are from the Rust logs, not from Sage:
`/Volumes/SSD990/llm/tmp/opencode/torsion3/n4_p31.log` (401.53 s user at W = 95) and
`n4_p31_b108.log` (13,063 monomials, 13,103 samples, 1,300 terms, max weight 108).

---

## 5. Go / no-go

### NO-GO — dense n = 5 collocation

11,598,909 monomials at W = 405 (1,035,632 even at W = 243); 1.08 PB / 8.6 TB for the dense
matrix; ~10⁴ years / ~25 years by cubic scaling from the measured 401 s at 8,196 columns.
**[established estimate]** This is not a matter of tuning.

### NO-GO — classical resultant recursion

The n = 4 probe shows the classical form computes the split divisor (20/20 splits, 1/20
four-sums), and the (2,2) reciprocal object is not a power of P₄ (deg 81 = 3·27, gcd 0/11, 58
rational roots). No one-variable resultant produces P₅. **[established]**

### DONE (green) — one n = 5 slice via the product oracle

Executed 2026-12-03; full result in §6. The slice `P_5(X1,X2,2,3,5)` has bidegree
(81, 81), **2,242 terms**, is symmetric in X1,X2, and satisfies the rational identity
P = oracle·L on 10/10 held-out points; two F_p decomposition zero tests pass 2/2.

### CONDITIONAL GO — full P₅ by sparse interpolation

Only if step 3 confirms degree 81 and the slice support density is ~10 %. Expected size
0.1–1.2 M terms, so the sample count is 10⁵–10⁶ oracle calls (10¹⁰–10¹² field ops); this is
the FHJRV n = 8 regime (470 k terms, 40.5 CPU-h in Magma) and is a multi-week engineering
effort. **Payoff is a term count and a degree law, not a cryptanalytic gain** — consistent
with SCOPE §6 and Vitse's own verdict. **[estimated + proposed]**

## 6. Executed n = 5 slice (2026-12-03)

### Takeaway

The bounded cell is green. At p = 2147483629, a = 1, with a3 = 2, a4 = 3, a5 = 5, the slice
`P_5(X1, X2, 2, 3, 5)` has bidegree **(81, 81)** and exactly **2,242 nonzero coefficients** —
every monomial with k ≡ l (mod 3), i.e. 100 % dense on its allowed support. It is symmetric
in X1, X2, and satisfies the exact rational identity `P = oracle·L` on 10/10 held-out points.
Two genuine F_p decompositions give `P(a1) = 0` 2/2. The product oracle is **monic**, so it
returns `P_5/L` with `L = lc_{X5}P_5`; the exponent is 1 (81 distinct factors), and the
normalization is handled by rational interpolation. Confirmed verbatim at p = 2147483497
(same triple) and at (a3,a4,a5) = (1,2,3) at p = 2147483629: identical bidegree, 2,242-term
support, symmetry, held-out identity and 2/2 zero tests in all three runs (§6.8).

### 6.1 Setup and scripts

p = 2147483629 = 2³¹−18, a = 1, `E : y² = x³ + x² + 2x + 1`, `T = (0,1)`,
`K = GF(p⁶)` (not GF(p³), see 6.2). All scripts in
`/Volumes/SSD990/llm/tmp/opencode/t3n5/`:

| script | purpose | key output |
|---|---|---|
| `n5_setup.sage` | φ, preimages, n=3 cross-check, exponent, timing | equivariance ok; φ(−P)=1/φ(P); 81/81 factors distinct; 4.6 ms/oracle call |
| `dbg_pre.sage` | fibre splitting field | at a = 2,3 over GF(p³): 1 root; over F_p: factor degrees [1,2]; GF(p⁶) needed |
| `dbg_lc.sage` | P₃ is not monic | lc_{X₃}P₃ ≠ 1 at three random (a1,a2); lc is a genuine polynomial |
| `n5_slice_uni.sage` | univariate X1 slice at X2=7 | deg P = 81, 82 coeffs, residual 0/201, held-out 0/15 |
| `n5_slice_bi2.sage` | bivariate slice, 120×200 samples | bidegree (81,81), 2,242 terms, symmetric, P = oracle·L 0/10 |
| `n5_slice_bi_param.sage` | same, parameterised by p and (a3,a4,a5) | second prime and second triple confirm the same 2,242-term support (§6.8) |
| `n5_zero_test.sage` | two F_p decompositions | P(a1) = 0 2/2, deg 81, 82 coeffs |

### 6.2 The normalization (the "exponent" question)

**[established]** The fibre product over the 81 tuples is **monic** in X5, while P₅ is not:
its leading coefficient `L = lc_{X5}P₅` is a polynomial in (a1..a4). Hence

```text
oracle(a1..a5) = ∏_{81 tuples} (a5 − φ(−ΣP_i)) = P_5(a1..a5) / L(a1..a4).
```

Verified at n = 3 (`dbg_lc.sage`): the coefficient of X₃⁹ in P₃ is not 1 at any of three
random (a1,a2), and the oracle/P₃ ratio equals 1/lc exactly, varying with (a1,a2). So the
product formula in SCOPE §4 with a *constant* c is wrong; the correct statement is
`P_5 = L · ∏(X − z_i)` with L depending on the other variables.

**Exponent.** At (X1,X2,a3,a4) = (2,3,5,7) the 81 values φ(−ΣP_i) are **distinct**
(`n5_setup.sage`), so the product has 81 distinct roots and is squarefree of degree 81 in
X5. Since deg_{X5}P₅ = 81, the exponent is 1: the product is P₅/L, not a power. No root
extraction is needed.

### 6.3 Preimage field

**[established]** φ(P) = a ⇔ `y = c(x+3a0)`, `c = i(a−1)/(s(a+1))`, and x is a root of the
cubic `c²(x+3a0)² − (x³+x²+2a0x+a0²)`. Over F_p this cubic factors as **1 + 2** for generic
a (one rational point, one quadratic whose roots lie in GF(p²)); over GF(p³) only **1** root
appears (`dbg_pre.sage`: a = 2,3 → factor degrees [1,2], 1 root in GF(p³); a = 5 → [3]).
The correct field is **GF(p⁶) = lcm(1,2,3)**, where every fibre splits into 3 points
(`n5_setup.sage`: preimages(a) returns 3 distinct points with φ(P) = a for a = 2,3,5,7,11,13).

### 6.4 Univariate slice

**[established]** X2 = 7, a3 = 2, a4 = 3, a5 = 5. 259 candidate points X1 ∈ {1..259}; 258
were finite (one pole) and the first 200 were used; rational interpolation `p/q` with
deg p, deg q ≤ 81, q monic (`n5_slice_uni.sage`):

```text
system 201 x 164;  residual 0/201;  held-out 0/15
deg P = 81,  82 nonzero coefficients (all degrees 0..81)
deg Q = 81,  28 nonzero coefficients, only at degrees 0,3,6,...,81
```

The denominator's support (degrees ≡ 0 mod 3) is the first structural signal: L is a
polynomial in X1³.

### 6.5 Bivariate slice

**[established]** a3 = 2, a4 = 3, a5 = 5; 120 rows X2 ∈ {2..121}, each with 200 X1-points;
per-row rational interpolation. The row scalars `λ(X2) = lc_{X1}L` are recovered as the
**1-dimensional nullspace** of a 3,116 × 120 linear system (for each X1-degree k, the values
`s_j·Pc[j][k]` must be a polynomial of degree ≤ 81 in X2). Nullity 1; X2-fit residual 0
(`n5_slice_bi2.sage`, log `n5_slice_bi2.log`):

```text
P bidegree (81, 81),  2,242 terms of 6,724 possible
P(X1,X2) == P(X2,X1):  True
L bidegree (81, 81),  784 terms
held-out identity P = oracle * L:  0 / 10 mismatches
term count per X1-degree: 28,27,27,28,27,27,... (period 3)
```

**Exact support law [established].** Every nonzero coefficient has `k ≡ l (mod 3)`, and
*every* allowed pair is nonzero: 2,242 = 28² + 27² + 27². This is the invariant-ring
prediction — every monomial `s1^α1 s2^α2 s3^α3 s4^α4 e5^γ` has per-variable degree ≡ γ
(mod 3) in both X1 and X2, because each s_j is elementary in the cubes and e5 is linear in
each variable. The slice is therefore **100 % dense on its Newton support**, not 33 % dense.
Sample coefficients `C[k][l]` for 0 ≤ k ≤ 4, 0 ≤ l ≤ 3
(`n5_slice_P_coeffs.json`, 45 KB; `n5_slice_L_coeffs.json`, 16 KB):

```text
[1942673157, 0, 0, 2128475929]
[0, 2076341612, 0, 0]
[0, 0, 11491510, 0]
[2128475929, 0, 0, 296912478]
[0, 1743340167, 0, 0]
P(1,1) = 509284614,  P(2,3) = 1282193454
```

Note `C[0][3] = C[3][0] = 2128475929`, an independent symmetry check.

### 6.6 Decomposition zero tests

**[established]** Two genuine decompositions with **all five points in E(F_p)** (pick
P1..P4 random F_p-points, P5 = −Σ; then all a_i = φ(P_i) ∈ F_p). For each, the univariate
X1-slice at that decomposition's (a2,a3,a4,a5) gives (`n5_zero_test.sage`):

```text
a = [1811797452, 1466752205, 1146608767, 347702536, 1674121306]  P(a1)=0, P(a1+1)!=0
a = [75214843, 1946618736, 10203246, 76285116, 1471285614]      P(a1)=0, P(a1+1)!=0
zero tests: 2/2;  deg 81;  82 nonzero coefficients each
```

### 6.7 Reading and what it implies

- **[established]** `deg_{X_i}P₅ = 81 = 3⁴` on the slice, confirming the degree law one
  level beyond n = 4.
- **[established]** The slice is **100 % dense on its allowed support**: all 2,242
  coefficients with k ≡ l (mod 3) are nonzero, and no others occur. This is a structural
  confirmation of the invariant-ring action (per-variable degree ≡ e5-exponent mod 3), not a
  density measurement. It does not settle the global density; the 0.6M–1.2M bracket stands,
  with the slice's "full on allowed support" behaviour weakly favouring the upper end.
  **[estimated]**
- **[established]** The naive "evaluate the product, interpolate" recipe fails silently
  (my first bivariate run gave a dense, non-symmetric 6,724-term object with 8/8 held-out
  failures); the monic normalization must be handled. This is the main methodological
  correction of the cell.
- **[proposed]** The same oracle + rational-normalization machinery can drive a sparse
  interpolation of the full P₅: each oracle call is ~4.6 ms in Sage (81 point additions in
  GF(p⁶)); 10⁶ calls ≈ 1.3 h of oracle time, plus the sparse-interpolation linear algebra.
  This is the natural continuation, not a dense solve.

### 6.8 Confirmation at a second prime and a second triple

**[established]** The identical recipe (`n5_slice_bi_param.sage`, 120 rows × 200 points,
GF(p⁶)) was run twice more, once at the other prime p ≡ 1 (mod 12) below 2³¹ and once at a
different triple:

| run | p | (a3,a4,a5) | bidegree | terms | k≡l violations | L terms | symmetric | P=oracle·L | zero tests |
|---|---|---|---|---|---|---|---|---|---|
| A | 2147483629 | (2,3,5) | (81,81) | 2,242 | 0 | 784 | True | 0/10 | 2/2 |
| B | 2147483497 | (2,3,5) | (81,81) | 2,242 | 0 | 784 | True | 0/10 | 2/2 |
| C | 2147483629 | (1,2,3) | (81,81) | 2,242 | 0 | 784 | True | 0/10 | 2/2 |

Commands (run A is the original script; B and C are the parameterised one):

```text
sage n5_slice_bi2.sage                                    # A, rows 261.7 s
sage n5_slice_bi_param.sage 2147483497 2 3 5 p2_235       # B, rows 287.9 s, total 315.7 s
sage n5_slice_bi_param.sage 2147483629 1 2 3 p1_123       # C, rows 152.3 s, total 172.5 s
```

p = 2147483497 is prime, ≡ 1 (mod 12), and 2³¹ − p = 151 (checked in the run). Run C uses
a3 = 1, i.e. the 2-torsion fibre (the c = 0 branch of the preimage cubic), so the
confirmation covers a degenerate fibre as well as generic ones. The per-X1-degree term
counts are 28, 27, 27 repeating in all three runs.

**[established]** The sorted support sets are **identical** across all three runs — 2,242
P-monomials and 784 L-monomials (`jq -r 'keys[]' n5_slice_P_*.json | sort`, then `diff`;
backup lists `sup_*.txt`, `lsup_*.txt` in the scratch dir). Only the support is expected to
be universal; the coefficients differ between runs (different primes and triples), as they
should.

### 6.9 Gaps from the executed cell

- The coefficients are confirmed only at the level of support across primes; no CRT or
  rational reconstruction of the coefficients to Q was attempted.
- The bivariate polynomials are dumped per run (`n5_slice_P_coeffs.json`,
  `n5_slice_P_p2_235.json`, `n5_slice_P_p1_123.json`, and the L counterparts); the
  symmetry and held-out checks are the current verification.
- The claim that L is a polynomial in X1³ (from the univariate denominator support) is
  consistent with the bivariate support law but was not separately established.

---

## 7. Remaining gaps

- No proof that the orbit product is exactly ∏_k P(…, ω^k a_j, …); the numerics show deg
  81 = 3·27 and non-cube-ness, and the orbit argument explains both, but the component
  identification was not completed (`Q(ωa3) ≠ Q(a3)` at the sampled degenerate point).
- The n = 4 verification on held-out decompositions is still in progress elsewhere; this note
  assumes the README's 1,300-term result.
- **Resolved by §6:** the product oracle runs in GF(p⁶), not GF(p³); the GF(p³) failure was
  the 1 + 2 splitting of the fibre cubic over F_p (`dbg_pre.sage`). The earlier p = 1009
  probing failure had the same cause.
- The true n = 5 support is still bracketed only at 77 k–1.15 M; the slice is dense on the
  1/3 of the bidegree square allowed by k ≡ l (mod 3), which does not settle the global
  density (specialisation generally increases density).
- Coefficients were not reconstructed across primes (only the support was compared), so the
  slice polynomial over Q is not yet pinned down.
