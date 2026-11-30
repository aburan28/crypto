# Structured degree-five norm-label fibers at n=9

## Outcome

The prior independent-uniform-label screen was not enough to reject the actual
degree-five construction. The exact map is highly concrete, label-surjective
on every transported n=9 class, and has positive-size target fibers. The
exhaustive primary arm completed all 32,965,632 registered candidates with no
reconstruction, residue-norm, projected-sum or subgroup failure.
[pcc:unverified]

The best **ordinary relation-calculus use** of the measured 2+3 fibers is still
screened out, but for a different and stronger reason. Even granting an exact
target-fiber inverse at unit cost, a two-label factor-base design costs

```text
B^2 + r/B,
```

balancing at `B=r^(1/3)` and total `r^(2/3)`. At the actual n=83 order this is
54.0 leading bits, 13.5 bits above source rho's 40.5. A generously modeled
one-large-prime pairing route has the same `r^(2/3)` balance.
[pcc:unverified]

This is a scoped rejection of the degree-five **factor-base matrix calculus**,
not of the structured inverse map. A direct algebraic use that avoids the
`F+F` membership and `B`-column matrix obligations remains open.

## Exact primary census

The primary arm used every nonidentity transported class
`X=phi^*([a]G)`, `a=1..126`, and every

```text
(k0,k1) in GF(2^9) x GF(2^9)^*,
```

for `126*512*511=32,965,632` candidates. Every support was reconstructed,
factored with multiplicity and pushed component-by-component through the
residue-field Frobenius norm and cofactor-four projection.

Selected aggregate factorization counts were:

| type | count | fraction |
|---|---:|---:|
| `2+3` | 5,559,012 | 0.168631 |
| `1+4` | 8,234,262 | 0.249783 |
| `5` | 6,650,982 | 0.201755 |
| `1+1+3` | 5,428,836 | 0.164682 |
| `1+2+2` | 4,117,014 | 0.124888 |
| `1+1+1+2` | 2,658,636 | 0.080649 |

Repeated-support types were retained rather than silently treated as
squarefree. The four-worker release run took 1,336,731 ms (22.28 minutes) on
the shared managed host; elapsed time is diagnostic, not an n=83 forecast.
[pcc:unverified]

## Actual 2+3 fibers

For every one of the 126 RHS classes, the quadratic projected label attained
all 127 values. Across all class/label fibers:

- size ranged from 275 to 420;
- occupied `k1` slices ranged from 210 to 308 of the 511 nonzero slices;
- no complete fiber was an affine line in `(k0,k1)`;
- the worst deterministic first hit occurred after 8,023 candidates.

The matched control preserved the exact 2+3 candidate locations and assigned
the quadratic label uniformly with the registered seed. It also reached all
labels; its fiber sizes ranged from 286 to 427 and its worst first hit was
8,920 candidates.

The actual map is not literally the independent-uniform null. Averaged over
classes, total variation from uniform was 0.03260 for the actual labels versus
0.02113 for the seeded control; the corresponding mean Pearson statistics
were 264.43 and 123.46. The structured bias did not remove any label or reveal
an affine fiber, but it is another reason not to describe the old model as a
proof. [pcc:unverified]

## Explicit inverse equation

For a quadratic factor `g=u^2+s*u+t` and
`V=A*u+B (mod g)`, write `d=t+s^2` and `C=A*s+B`. When `d != 0`, the
unprojected closed-point norm is

```text
lambda = C/d,
X_N = lambda^2+lambda+s*d,
Y_N = lambda*(s*t+X_N)+X_N+A*t+1.
```

The development inverse arm checked this formula against the independent
Frobenius-orbit implementation for 43,594 type-2+3 factors, with zero
failures; 354 `d=0` equal-x cases were isolated. For each projected target
label in that complete class, its fiber occupied 220--281 distinct `s` values
and 285--416 distinct quadratic supports, with support multiplicity at most
two. [pcc:unverified]

This turns the proposed inverse into a precise constant-degree system: two
coefficient equations from `g|U`, plus the norm-coordinate equation. Fixing
`s` gives a zero-dimensional system in `(k0,k1,t)`, and the n=9 data says a
random `s` has constant observed success probability. A resultant/root solver
for general `GF(2^n)` is not yet implemented, so polynomial-time inversion is
not claimed.

## Why a free inverse still does not save the matrix route

Let `F` be a projected factor base of size `B`. For a relation RHS `R`, a 2+3
representation over `F` requires a pair

```text
L2 in F,  L3=R-L2 in F,
```

so `R` must lie in `F+F`. A `B^2` pair-sum table gives unit membership lookup,
but a random RHS is admitted with probability about `B^2/r`. Obtaining `B`
independently useful rows therefore needs `r/B` RHS samples. Including the
pair table and optimistic `B^2` linear algebra gives

```text
T(B) >= B^2+r/B,
B=r^(1/3),
T>=r^(2/3).
```

This argument grants the inverse fiber, factorization, norms, projection and
verification for free. Charging them can only worsen this particular route.
It does not apply to a future direct attack that avoids pair-sum membership or
the factor-base matrix entirely.

## Evidence and limitations

- Compact primary certificate: `PRIMARY.json`, SHA-256
  `f29519754aef172351c1b2d92e3c96950c3438d9cb06c64323e97c03cd926b1a`.
  It retains every per-label count and geometry vector, all class digests, and
  the worst first-hit witness per class/arm. The full producer certificate's
  pinned SHA-256 is
  `9fccfd93c906b541b30baee0f2abbba1fa1fa8c6b90a365d74ba544aa9f67fd5`.
- Aggregate validator: `VALIDATION.json`, SHA-256
  `89a3fff5154ead6fa72bb0311abd485922edefa3ef2d9b627e380d5d593b7bd9`;
  all 13 replay groups pass. It independently recomputes compact count and
  digest identities but does not re-execute the geometry.
- Inverse development certificate: `DEVELOPMENT_INVERSE_CLASS1.json`, SHA-256
  `2266cd3f820e04a9df930e03a9ab007ae29d5ebe542f44d05f4f067e908b48a1`.
- Optimistic cost model: `COST_MODEL.json`, SHA-256
  `5a9a2f33c4aa8fd205f6725b908aebedeb5dce80f98cd6e0ae2f59c9f39ea79a`.

The exhaustive primary arm covers transported classes, not all Prym cosets or
ordinary ambient classes. The registered Prym/ambient/exceptional controls
remain unrun in this follow-up. They are not needed for the optimistic
`r^(2/3)` outer-cost floor, but they are still required before making a broader
distributional claim. All measurements and interpretations remain
producer-local `[pcc:unverified]`.

## Decision

Do not pursue the ordinary degree-five projected factor-base matrix calculus
at n=13,19,23 or 83: its best case has no crossover against source rho.

Do retain the explicit fixed-`s` inverse system as an open formula-level lead.
Its next gate is not another ambient relation census; it is a resultant/root
solver and a demonstration of a direct use that avoids the `r^(2/3)` pair-sum
and matrix barrier.
