# Protocol v1 — 2-torsion field of isotropic `Jac[3]` models

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_theta2_ext_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the Cosset–Robert theta2
gate (PR #7649) and `problems/cosset-robert-theta2-split-quintics.md`.
Not a discrete-log solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7649 found `#Jac[2](F_p)=2` on every isotropic target
(`p=11` `(−3,4)`, `(3,4)`; `p=13` `(1,6)`) and both symplectic
controls. Cosset–Robert over `F_p` is blocked. This census asks the
named next discriminator:

- what is the 2-torsion field degree `k` of each named odd quintic
  (`k = lcm` of the degrees of the irreducible factors of `f` over
  `F_p`)?
- does the odd-degree formula `#Jac[2](F_{p^d}) = 2^{t(d)−1}` hold at
  `d=1` against the enumerated `#Jac[2](F_p)` from PR #7649, where
  `t(d) = Σ gcd(n_i, d)` over those factor degrees?
- is `#Jac[2](F_{p^2})` predicted to be 16 (a rational level-2 theta
  structure over the quadratic field), or only at `d=k`?
- does `5` divide `#Jac(F_p)` on any named model (`H-5`, the
  `F_p`-rational `(5,5)` alternative on this panel)?

A hit of predicted `#Jac[2](F_{p^k})=16` with `k>1` means the
level-2 theta structure exists over that extension, not over `F_p`.
Galois-stable `Jac[3](F_p)` of order 9 is already recorded (PR #7648);
this protocol still does not invent Cosset–Robert / BFT `(3,3)`
formulae. `H-img` is not attempted.

`isogeny_algos/docs/SURVEY.md`: odd `(ℓ,ℓ)` in dimension 2 is
unimplemented (only `(2,2)`).

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5. Factor `f` over
`F_p` by stripping `F_p`-roots then testing a remaining quartic for
quadratic factors. `k = lcm(n_i)`. For each `d ∈ {1,2,3,k}`,
`t(d) = Σ_i gcd(n_i, d)` and `jac2_pred(d) = 2^{t(d)−1}`.
At `d=1`, `jac2_pred(1)` must equal the enumerated `jac2` from
`hecdlp_cosset_33_20261210::jac2_of` (stop on mismatch).
`#Jac(F_p)` replay of Weil `w.jac` as in PR #7649.

## Hypotheses

- **H-enum.** Enumerated `#Jac(F_p)` equals Weil `w.jac` on every model.
- **H-kernel.** Each isotropic target still has isotropic `Jac[3](F_p)`
  of rank 2.
- **H-formula.** `jac2_pred(1) = jac2_of` on every named model.
- **H-fp2.** Predicted `#Jac[2](F_{p^2}) = 16` on every isotropic
  target (a quadratic theta2 structure).
- **H-k.** For every isotropic target, `k > 1` and
  `jac2_pred(k) = 16`.
- **H-5.** `5` divides `#Jac(F_p)` on some named isotropic target
  (an `F_p`-rational `(5,5)` kernel is possible on this panel).
- **H-neg.** Symplectic controls are not treated as `(3,3)` kernels.
- **H-pos.** Lex-first `p=11` `(−3,4)` remains isotropic of order 9.
- **H-img.** Vacuous / not attempted (no `(3,3)` formulae).

## Bounds (frozen)

Same named models as PR #7649:

- isotropic: `p=11` `(−3,4)`, `p=11` `(3,4)`, `p=13` `(1,6)`
- symplectic controls: `p=13` `(−1,14)`, `(5,26)`

No full class census, no genus 3, no invented `(3,3)` map.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive
on the named models; the PRNG is unused. Holdout: symplectic control
`p=13`, `(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `H-formula` fails, if a factorisation is
not a partition of 5, or if `#Jac[2]` is not in `{1,2,4,8,16}`.
Success is a recorded true/false for each hypothesis. A negative is
a valid outcome. `H-img` is not attempted.
