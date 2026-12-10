# Protocol v1 — `#Jac(F_{p^4})` 5-valuation on `p=11` `(3,4)`

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_jac5_fp4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to PR #7656
(`Jac[5](F_{p^2})` rank 1 on isotropic `p=11` `(3,4)`). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

Does `25` divide `#Jac(F_{p^4})` on the named isotropic model (necessary
for `F_5`-rank ≥ 2, hence for an `F_{p^4}`-rational `(5,5)` kernel)?
PR #7656 showed `Jac[5](F_{p^2})` cyclic of order 5 and `25 ∤ 14580`.
Reduced-Mumford enumeration over `F_{p^4}` is out of bound (`q=p^4`,
`O(q^3)`). This census uses Honda–Tate traces and the Frobenius-power
recurrence only.

## Formulae (fixed)

Honda–Tate split `(t,s)` with traces `t1 ≥ t2`. Elliptic traces
`a_0 = 2`, `a_1 = t`, `a_k = t a_{k-1} − p a_{k-2}`. Then
`#E(F_{p^k}) = p^k + 1 − a_k` and
`#Jac(F_{p^k}) = #E1(F_{p^k}) #E2(F_{p^k})`.

Cross-check: `k=1` against Weil `#Jac(F_p)` from the named model's
polynomial; `k=2` against `jac_order_fp2` from PR #7656.

`μ_5 ⊂ F_{p^4}` iff `5 | (p^4−1)`. If `25 ∤ #Jac(F_{p^4})` then
`F_5`-rank of `Jac[5](F_{p^4})` is at most 1 (group order). Rank ≤ 1
is vacuously isotropic and is not a `(5,5)` kernel. Odd `(ℓ,ℓ)`
formulae remain unimplemented (`isogeny_algos/docs/SURVEY.md`).

## Hypotheses

- **H-enum.** Recurrence `#Jac(F_p)` equals Weil `#Jac(F_p)`, and
  `#Jac(F_{p^2})` equals PR #7656 `jac_order_fp2`, on every named model.
- **H-pos.** Target has `5 | #Jac(F_{p^4})`.
- **H-neg.** Named controls with `5 ∤ #Jac(F_{p^4})` stay 5-free at
  `k=4` (group-order statement; no enumeration).
- **H-val25.** Target `25 | #Jac(F_{p^4})`.
- **H-rank2.** Target admits `F_5`-rank 2 over `F_{p^4}`. False if
  H-val25 is false (necessary condition). Not claimed true from
  `25 | #Jac` alone (enumeration is out of bound).
- **H-iso.** Target `Jac[5](F_{p^4})` is isotropic for `e_5`. Vacuous
  if rank ≤ 1.
- **H-kernel.** H-rank2 and H-iso (an `F_{p^4}`-rational `(5,5)` kernel).
- **H-mu5.** `5 | (p^4−1)` on the target.
- **H-img.** Vacuous / not attempted (no `(5,5)` formulae).

## Bounds (frozen)

- target: `p=11`, `(t,s)=(3,4)`, lex-first rank-2 isotropic odd quintic
- negative / named controls: `p=11` `(−3,4)`, `p=13` `(1,6)`,
  `p=13` `(−1,14)`, `p=13` `(5,26)` (the other PR #7656 named models)

No full class census, no genus 3, no invented `(5,5)` map, no
`F_{p^4}` Mumford enumeration.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive
on the named models; the PRNG is unused. Holdout: symplectic control
`p=13`, `(5,26)`.

## Stop / success

Stop if `H-enum` fails. Success is a recorded true/false for each
hypothesis. A negative is a valid outcome. `H-img` is not attempted.
`H-rank2` is recorded false when `25 ∤ #Jac(F_{p^4})`; it is left
unconfirmed (not true) if `25` divides, because rank is not enumerated.
