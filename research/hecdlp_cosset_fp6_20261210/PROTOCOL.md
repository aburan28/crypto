# Protocol v1 — Cosset–Robert `(3,3)` over `F_{p^6}` with Galois descent

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_fp6_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to PR #7657 (`25 ∤ #Jac(F_{p^4})`
on `p=11` `(3,4)`), PR #7649 (Cosset gate closed over `F_p`), and PR #7651
(type `2+3`, `k=6`). Not a discrete-log solver, not a Jac-versus-rho ranking,
not genus 3.

## Question

Does the level-2 theta structure exist over the 2-torsion field `F_{p^6}`
on the named isotropic `Jac[3](F_p)` models, and is the order-9 kernel
Galois-stable so that a `(3,3)` image computed there could descend?

Odd `(ℓ,ℓ)` formulae remain unimplemented (`isogeny_algos/docs/SURVEY.md`).
This census does not invent Cosset–Robert / BFT maps. `H-img` is not
attempted unless an executable `(3,3)` is in bound.

## Formulae (fixed)

Odd quintic `y² = f`, type `2+3`. `K = F_{p^2}[α]/(g)` for the
irreducible cubic remainder `g`. Affine Weierstrass roots: two
`F_{p^2}`-roots of the quadratic factor, plus the `α`-orbit
`{α, α^{p²}, α^{p⁴}}`. Full `Jac[2](F_{p^6})` has order 16 iff those
five affine roots are distinct (plus infinity). The 15 pairings of
six Weierstrass points are the Richelot `(2,2)` kernels over `F_{p^6}`
(`hecdlp_fp6_2torsion_20261210::quadratic_splittings_fp6`). Predicted
`#Jac[2](F_{p^6}) = 2^{t(6)−1}` from PR #7651 (`t(d) = Σ gcd(n_i, d)`).

`Jac[3](F_p)` of order 9, isotropic, is already `F_p`-rational on the
named isotropic models (PR #7648 / #7649), hence Galois-stable.

## Hypotheses

- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target has `Jac[3](F_p)` of order 9,
  rank 2, isotropic.
- **H-neg.** Named symplectic controls are rank 2 and not isotropic.
- **H-formula.** PR #7651 `jac2_pred` at `d=6` equals 16 on every
  named model, and equals `2^{t(1)−1}` against enumerated `#Jac[2](F_p)`.
- **H-theta2.** Each isotropic target has 15 `F_{p^6}` Richelot
  splittings (full `Jac[2](F_{p^6})`).
- **H-kernel.** H-pos (an `F_p`-rational isotropic kernel of order 9).
- **H-gal.** That kernel is Galois-stable (automatic if `F_p`-rational).
- **H-img.** Vacuous / not attempted (no `(3,3)` formulae).

## Bounds (frozen)

- isotropic targets: `p=11` `(−3,4)`, `p=11` `(3,4)`, `p=13` `(1,6)`
- symplectic controls: `p=13` `(−1,14)`, `p=13` `(5,26)`

No full class census, no genus 3, no invented `(3,3)` map.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive
on the named models; the PRNG is unused. Holdout: symplectic control
`p=13`, `(5,26)`.

## Stop / success

Stop if `H-enum` or `H-formula` fails, or if `quadratic_splittings_fp6`
errors. Success is a recorded true/false for each hypothesis. A
negative is a valid outcome. `H-img` is not attempted.
