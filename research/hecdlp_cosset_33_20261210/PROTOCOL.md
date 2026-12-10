# Protocol v1 — Cosset–Robert `(3,3)` gate on isotropic `Jac[3]` models

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_33_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the Weil-isotropy census
(PR #7648). Not a discrete-log solver, not a Jac-versus-rho ranking, not
genus 3.

## Question

PR #7648 found a Galois-forced isotropic `Jac[3](F_p)` of order 9 on the
lex-first model `p=11`, `(t,s)=(−3,4)`, extra isotropic rank-2 models in
`p=11` `(3,4)` and `p=13` `(1,6)`, and symplectic (non-kernel) lex-first
rank-2 models at `p=13` `(−1,14)` and `(5,26)`.

An `F_p`-rational `(3,3)`-isogeny with that kernel exists as an abelian
variety map only if a compatible even-level theta structure can be
chosen over `F_p` (Cosset–Robert; Bruin–Flynn–Testa). The laboratory
survey records odd `(ℓ,ℓ)` in dimension 2 as unimplemented
(`isogeny_algos/docs/SURVEY.md`). This census asks the gate that
survey names:

- does `Jac[2](F_p)` have order 16 on each isotropic model (`H-theta2`)?
  That is the rational level-2 theta structure needed to start
  Cosset–Robert over `F_p`.
- if `H-theta2` holds, does evaluating a `(3,3)` with kernel
  `Jac[3](F_p)` produce a product polarisation `E1 × E2` (`H-img`)?
- if `H-theta2` fails, Cosset–Robert over `F_p` is blocked on that
  model; the Honda–Tate split still holds.

A miss of `H-theta2` is not a claim that no `(3,3)` exists over an
extension. It says the `F_p`-rational theta-null route is closed.
Symplectic `p=13` lex-first models are controls, not kernels.

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5. Reduced Mumford
divisors and Cantor as in `research/hecdlp_odd_degree_20261210/`
(PR #7645). `Jac[2](F_p) = { D reduced : [2]D = 0 }`, `[2]D = D+D`.
The count must be in `{1,2,4,8,16}`; any other value is a stop.
`Jac[3](F_p)` and isotropy as in
`research/hecdlp_33_rank2_20261210/` (PR #7648).

`H-img` is in bound only when `H-theta2` holds on that model. This
protocol does not invent `(3,3)` formulae: if `H-theta2` holds, the
run must either evaluate a named Cosset–Robert / Bruin–Flynn–Testa
map or stop with that implementation gap recorded. If `H-theta2`
fails, `H-img` is not attempted.

## Hypotheses

- **H-theta2.** Every isotropic target model has `#Jac[2](F_p) = 16`.
- **H-kernel.** Each isotropic target still has isotropic `Jac[3](F_p)`
  of rank 2 (replay of PR #7648).
- **H-img.** On every model where `H-theta2` holds, the `(3,3)` image
  is a product polarisation `E1 × E2` matching the Honda–Tate traces.
  Vacuous if no model passes `H-theta2`.
- **H-enum.** Enumerated `#Jac(F_p)` equals Weil `w.jac` on every model
  scanned. A mismatch is a stop.
- **H-neg.** Lex-first `p=13` `(−1,14)` and `(5,26)` remain symplectic
  (not kernels) and are not passed to a `(3,3)` evaluation.
- **H-pos.** Lex-first `p=11` `(−3,4)` has isotropic `Jac[3](F_p)` of
  order 9.

## Bounds (frozen)

Isotropic targets (lex-first rank-2 isotropic model in the class, else
lex-first squarefree odd quintic in the class that is rank-2
isotropic):

- `p=11`, `(−3,4)` (lex-first of the class)
- `p=11`, `(3,4)`
- `p=13`, `(1,6)`

Symplectic controls (not kernels): lex-first `p=13` `(−1,14)` and
`(5,26)`. No full class census, no `(5,5)`, no genus 3.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive
on the named models; the PRNG is unused. Holdout: symplectic control
`p=13`, `(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[2]` is not a power of 2 in
`{1,2,4,8,16}`, or if `#Jac[3]` is not a power of 3. Success is a
recorded true/false for each hypothesis. A negative is a valid
outcome. `H-img` attempted only after `H-theta2`.
