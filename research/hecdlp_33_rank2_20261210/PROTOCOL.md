# Protocol v1 — Weil pairing isotropy of `Jac[3](F_p)` on rank-2 split models

Frozen before the census. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_33_rank2_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the `F_p` 3-torsion census
(PR #7645). Not a discrete-log solver, not a Jac-versus-rho ranking, not
genus 3, not a Cosset–Robert image of a `(3,3)`.

## Question

PR #7645 found `F_3`-rank of `Jac[3](F_p)` equal to 2 on three lex-first
no-`Δ=0` no-even-sextic split odd quintics: `p=11`, `(t,s)=(-3,4)`;
`p=13`, `(-1,14)` and `(5,26)`. A rank-2 group has order 9. An
`F_p`-rational `(3,3)`-isogeny kernel is a maximal isotropic subgroup of
`Jac[3]` of order `3^2`. Rank 2 is necessary and not sufficient: the
Weil pairing `e_3` on that `F_3`-plane may be symplectic.

This census asks:

- is `Jac[3](F_p)` isotropic for `e_3` on each lex-first rank-2 target
  (`H-iso`)?
- when `3` does not divide `p-1`, does Galois force `e_3 ≡ 1` on
  `Jac[3](F_p)` (`H-gal`)? (Then `μ_3 ∩ F_p = {1}`.)
- do lex-first and lex-last models of the same class agree on isotropy
  (`H-AA`)?

A miss of `H-iso` means that rational 3-torsion is a symplectic plane,
so it is not an `F_p`-rational `(3,3)` kernel. A hit is a candidate
kernel, not a constructed isogeny and not a product `E1 × E2`. Honda–Tate
split still holds either way. Cosset–Robert evaluation is not in this
bound.

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5. Reduced Mumford
divisors and Cantor as in `research/hecdlp_odd_degree_20261210/`
(PR #7645). `Jac[3](F_p)` is `{ D reduced : [3]D = 0 }`. Rank is
`log3(#Jac[3])`. The count must be in `{1,3,9,27,81}`; any other value
is a stop.

Weil pairing `e_3: Jac[3] × Jac[3] → μ_3` via Miller lines from Cantor
composition: for `D1+D2` with unreduced interpolant `V` and unreduced
`U`, the line is `y - V(x)` evaluated at `E=(u_E,v_E)` as
`Res(u_E, v_E - V) / Res(u_E, U)`. Miller for scalar 3 is one double
then one add. When `3 | (p-1)`, the reduced Tate pairing is
`f_{3,D}(E)^{(p-1)/3}` and `e_3(D,E) = t(D,E)/t(E,D)`. When
`3 ∤ (p-1)`, `e_3` on `F_p`-rational torsion takes values in
`μ_3 ∩ F_p = {1}` (Galois), so isotropy is forced; the Miller ratio
without the missing final exponent is still required to be `1` as a
control.

A rank-2 group is isotropic iff `e_3(D,E)=1` for every pair in
`Jac[3](F_p)` (equivalently, for any `F_3`-basis). A rank-1 group is
always isotropic and is **not** a `(3,3)` kernel (order 3).

Lex-first rank-2 targets from PR #7645 arm A: `p=11 (-3,4)`,
`p=13 (-1,14)`, `p=13 (5,26)`. Extra scan: every squarefree odd quintic
in a target class whose 3-torsion has rank ≥ 2.

## Hypotheses

- **H-iso.** Every lex-first rank-2 target model has isotropic
  `Jac[3](F_p)`.
- **H-gal.** At every authorised `p` with `3 ∤ (p-1)` (here `p=5,11`),
  every scanned `F_p`-model has isotropic `Jac[3](F_p)`.
- **H-AA.** Lex-first and lex-last agree on isotropy of each class that
  is rank-2 on either arm.
- **H-enum.** Enumerated `#Jac(F_p)` equals Weil `w.jac` on every model
  scanned. A mismatch is a stop.
- **H-neg.** A rank-1 lex-first target at `p=5` has isotropic 3-torsion
  of order 3 (not a `(3,3)` kernel).
- **H-pos.** The lex-first rank-2 model at `p=11`, `(t,s)=(-3,4)`, is
  isotropic (forced by `H-gal`).

## Bounds (frozen)

Lex-first and lex-last odd quintics of each no-`Δ=0` no-even-sextic
split class; extra scan of squarefree odd quintics in those classes
that have rank ≥ 2. Primes `{5,7,11,13}`. No Cosset–Robert evaluation,
no `(5,5)`, no genus 3.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive;
the PRNG is unused. Holdout: largest `(t,s)` target class at `p=13`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[3]` is not a power of 3, or if Miller
is undefined on every candidate basis of a rank-2 group. Success is a
recorded true/false for each hypothesis. A negative is a valid outcome.
