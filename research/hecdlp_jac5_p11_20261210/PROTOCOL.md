# Protocol v1 — `Jac[5](F_p)` on `p=11` `(3,4)`

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_jac5_p11_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to PR #7651
(`5 | #Jac` on isotropic `p=11` `(3,4)`, `#Jac=90`). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

Does `Jac[5](F_p)` on the named isotropic model have `F_5`-rank 2 and
trivial Weil pairing `e_5` (a rational `(5,5)` kernel)? PR #7651 showed
`5 | 90` and that Cosset–Robert `(3,3)` over `F_p` is blocked by
`#Jac[2]=2`. Odd `(ℓ,ℓ)` formulae remain unimplemented
(`isogeny_algos/docs/SURVEY.md`); this census stops at kernel existence.

## Formulae (fixed)

`[5]D` by Cantor: `D2=[2]D`, `D4=[2]D2`, `[5]D = D4 + D`. `Jac[5](F_p)`
is the reduced divisors with `[5]D = 0`. Count must be `5^r` with
`r ∈ {0,1,2,3,4}`. `μ_5 ⊂ F_p` iff `5 | (p−1)`. Miller `f_5` is
double-and-add through bits of 5 (`101₂`), using the same line/vertical
ratio as PR #7648. Tate exponent `(p−1)/5` when `μ_5 ⊂ F_p`. Weil
`e_5(A,B) = tate_5(A,B) / tate_5(B,A)`. Rank ≤ 1 is isotropic. Rank 2
is isotropic iff every independent pair has `e_5 = 1`.

## Hypotheses

- **H-enum.** Enumerated `#Jac(F_p)` equals Weil `w.jac` on every named
  model.
- **H-pos.** Target `p=11` `(3,4)` has `5 | #Jac` and `#Jac[5] ≥ 5`.
- **H-neg.** Named controls with `5 ∤ #Jac` have `#Jac[5]=1`.
- **H-rank2.** Target `#Jac[5] = 25` (`F_5`-rank 2).
- **H-iso.** Target `Jac[5](F_p)` is isotropic for `e_5`.
- **H-kernel.** H-rank2 and H-iso (a rational `(5,5)` kernel).
- **H-mu5.** `5 | (p−1)` on the target (pairing valued in `F_p`).
- **H-img.** Vacuous / not attempted (no `(5,5)` formulae).

## Bounds (frozen)

- target: `p=11`, `(t,s)=(3,4)`, lex-first rank-2 isotropic odd quintic
- negative controls: `p=11` `(−3,4)`, `p=13` `(1,6)`, `p=13` `(−1,14)`,
  `p=13` `(5,26)` (the other PR #7651 named models)

No full class census, no genus 3, no invented `(5,5)` map.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive
on the named models; the PRNG is unused. Holdout: symplectic control
`p=13`, `(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[5]` is not a power of 5, or if rank 2
has every independent pair undefined. Success is a recorded true/false
for each hypothesis. A negative is a valid outcome. `H-img` is not
attempted.
