# Protocol v1 — `Jac[5](F_{p^2})` on `p=11` `(3,4)`

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_jac5_fp2_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to PR #7654
(`Jac[5](F_p)` rank 1 on isotropic `p=11` `(3,4)`). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

Does `Jac[5](F_{p^2})` on the named isotropic model have `F_5`-rank 2
and trivial Weil pairing `e_5` (an `F_{p^2}`-rational `(5,5)` kernel)?
PR #7654 showed `Jac[5](F_p)` cyclic of order 5. Odd `(ℓ,ℓ)` formulae
remain unimplemented (`isogeny_algos/docs/SURVEY.md`); this census
stops at kernel existence over `F_{p^2}`.

## Formulae (fixed)

Honda–Tate split `(t,s)` with traces `t1 ≥ t2` gives
`#E_i(F_{p^2}) = p^2 + 1 − (t_i^2 − 2p)` and
`#Jac(F_{p^2}) = #E1(F_{p^2}) #E2(F_{p^2})`.

Reduced Mumford divisors of `y^2 = f` over `F_{p^2}` (`O(q^3)` deg-2
loop, `q = p^2`). `[5]D` by Cantor: `D2=[2]D`, `D4=[2]D2`,
`[5]D = D4 + D`. `Jac[5](F_{p^2})` is those with `[5]D = 0`. Count
must be `5^r` with `r ∈ {0,1,2,3,4}`. If `25 ∤ #Jac(F_{p^2})` then
rank ≤ 1 (group order). `μ_5 ⊂ F_{p^2}` iff `5 | (p^2−1)`. Rank ≤ 1
is isotropic. Rank 2 would need every independent pair `e_5 = 1`;
Miller/`e_5` over `F_{p^2}` is only attempted if rank ≥ 2.

## Hypotheses

- **H-enum.** Enumerated `#Jac(F_{p^2})` equals Honda–Tate
  `#E1(F_{p^2}) #E2(F_{p^2})` on every named model.
- **H-pos.** Target has `5 | #Jac(F_{p^2})` and `#Jac[5](F_{p^2}) ≥ 5`.
- **H-neg.** Named controls with `5 ∤ #Jac(F_{p^2})` have
  `#Jac[5](F_{p^2})=1`.
- **H-val25.** Target `25 | #Jac(F_{p^2})`.
- **H-rank2.** Target `#Jac[5](F_{p^2}) = 25` (`F_5`-rank 2).
- **H-iso.** Target `Jac[5](F_{p^2})` is isotropic for `e_5`.
- **H-kernel.** H-rank2 and H-iso (an `F_{p^2}`-rational `(5,5)` kernel).
- **H-mu5.** `5 | (p^2−1)` on the target (pairing valued in `F_{p^2}`).
- **H-img.** Vacuous / not attempted (no `(5,5)` formulae).

## Bounds (frozen)

- target: `p=11`, `(t,s)=(3,4)`, lex-first rank-2 isotropic odd quintic
- negative / named controls: `p=11` `(−3,4)`, `p=13` `(1,6)`,
  `p=13` `(−1,14)`, `p=13` `(5,26)` (the other PR #7654 named models)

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
