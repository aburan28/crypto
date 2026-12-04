# Protocol 015 result: exact Cremona pair code, generic dominated

Status: `[pcc:unverified]`

Frozen decision:
`CREMONA_CODE_REPLACES_SYMBOLIC_PENCILS_BUT_GENERIC_DOMINATED`.

## Outcome

The five quadrics of the elliptic-normal-quintic embedding contracted all
4,508 frozen factor-base secants exactly. Across 9,016 projective secant
checks there were zero endpoint, zero-code, contraction, or pair-code
collision failures. The fixed degree-two map

```text
[c0*c2 : c0*c3-c1*c2 : c0^2]
```

recovered the standard signed pair sum for every code. The target-complement
table recovered the exact direct four-point witness set in every cell:
2,390 candidate, 2,390 direct-control, and 2,390 ground witnesses. Every
planted source replayed and the wrong-target control replayed zero witnesses
to the original target.

The independently reconstructed degree-one calibration systems had nullity
zero in all 22 cells. The degree-two systems had nullity six in every cell;
the frozen map lay in every calibration kernel and matched all 1,508 held-out
pairs. Deterministically permuted output labels had degree-two nullity zero in
all cells and zero best-basis holdout matches. This is finite evidence for the
frozen degree-two representation, not a minimal-degree theorem on arbitrary
curves.

## Frozen operation comparison

The candidate charged 607,806 field operations:

| arm | additions | multiplications | inversions | total |
|---|---:|---:|---:|---:|
| Cremona code | 319,732 | 243,254 | 44,820 | 607,806 |
| direct pair sums | 297,192 | 162,110 | 44,820 | 504,122 |

The candidate therefore cost `1.205672x` the direct control in aggregate and
was above it in all ten OOS cells. Its extra cost was 22,540 additions and
81,144 multiplications; complement lookup, replay, and inversion counts were
otherwise matched.

The same candidate was below Protocol 014 in every OOS cell and reduced the
bound aggregate charged count from 126,415,807 to 607,806, a factor of
`207.987100`. This is the scoped symbolic-pencil replacement named by the
frozen decision; it is not a win over the primary direct-pair control.

| OOS cell | code ops | direct ops | Protocol-014 ops | below direct | below 014 |
|---|---:|---:|---:|:---:|:---:|
| `p=41,n=20,fresh` | 3,495 | 2,115 | 842,554 | no | yes |
| `p=41,n=20,planted` | 3,495 | 2,115 | 738,878 | no | yes |
| `p=41,n=40,fresh` | 165,617 | 154,577 | 27,049,171 | no | yes |
| `p=41,n=40,planted` | 165,617 | 154,577 | 27,049,171 | no | yes |
| `p=181,n=20,fresh` | 35,285 | 25,625 | 5,981,820 | no | yes |
| `p=181,n=20,planted` | 35,825 | 26,165 | 6,082,858 | no | yes |
| `p=241,n=20,fresh` | 12,315 | 7,255 | 3,127,350 | no | yes |
| `p=241,n=20,planted` | 13,755 | 8,695 | 3,010,998 | no | yes |
| `p=241,n=40,fresh` | 37,913 | 27,563 | 23,813,995 | no | yes |
| `p=241,n=40,planted` | 38,651 | 28,301 | 23,569,568 | no | yes |

## Controls and custody

- All 22 ideal-basis changes round-tripped every code through their exact
  inverse.
- The nonideal-quadratic control produced 44,625 nonzero endpoint evaluations
  and 22,258 contraction failures.
- All six vertical, repeated, zero-coordinate, infinity, singular and
  projective-rescaling synthetic controls passed.
- The two 89,313-byte qualified outputs are byte-identical at SHA-256
  `e2657f261895fae04fc854b02fd16fdb995e0f5c51fc77e0f09ab26a07e54208`.
- The independent verifier rebuilt all 22 cells, 4,508 pair codes and 2,390
  witnesses, then rejected mutations to the curve, a quadric, a polar
  coordinate, a `Sigma` coordinate, the basis inverse, target, witness hash,
  operation count, Protocol-014 digest and decision. Its receipt SHA-256 is
  `036a7863c65ae7e018c657a46d701f1e59f9b2aba517152535150908e04c144b`.
- Lean 4.34.1 with pinned Mathlib checks the local algebraic obligations with
  no `sorry` or `admit`.

The first full invocation is retained separately as a nonqualifying failed
A/A trial. Its only differences were 22 serialized diagnostic wall-clock
values; `cmp` stopped before verification. The deterministic refreeze removed
only that field before the qualified rerun.

## Interpretation and next lead

The experiment identifies the geometric meaning of the first four Cremona
coordinates: after projective normalization they encode the secant slope,
the exact pair-sum abscissa, and the line intercept, and the degree-two map
recovers the ordinate. That explains why the representation removes the
degree-`Theta(n)` Dickson/gcd layer. It also explains the primary loss: the
map is an inversion-free projective repackaging of the ordinary chord
addition, while construction of the unused fifth code coordinate and the
degree-two output adds multiplications before the same quadratic hash join.

A distinct successor should not construct all pair sums in another coordinate
system. The remaining algebraic lead is to use the code surface globally:
derive the Abel--Jacobi fiber divisor for `Sigma(c)=S` as a low-rank
bihomogeneous section and test whether its evaluation over the root-of-unity
factor-base image can be performed by a product/remainder tree without
materializing `Theta(B^2)` codes. The stop rule is immediate if the section's
separation rank grows with `n`, if its evaluation materializes all pairs, or
if its complete cost is not below direct pair construction.

This result establishes an exact finite component representation and a
measured replacement for Protocol 014 only. It does not establish a
non-generic relation oracle, subquadratic or subexponential runtime, scalar
decoder, novelty, or complete prime-field ECDLP algorithm.
