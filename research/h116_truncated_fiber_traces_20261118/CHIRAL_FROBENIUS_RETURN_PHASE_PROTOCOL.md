# H116 Frobenius return-phase and affine-torsor protocol

Protocol ID: `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001`

Filed after the parent-decorated lift-tree panel in PR #5797 and before any
`AGL(2,Z/4)` census is executed.  All statements in this protocol are
preregistered obligations or derived group-theoretic reductions, not a scalar
decoder or an ECDLP runtime result. [pcc:unverified]

## Question

Does point-level Frobenius return phase on the division tree contain a
canonical invariant that is not already determined by the frozen
parent-decorated point-cycle profile, and can such an invariant be computed on
the unchanged five-curve H116 panel before testing scalar parity?

The protocol separates two finite questions.

1. **Four-child return obstruction.**  After one circuit around a parent point
   orbit, Frobenius acts on its four `[2]`-preimages as an affine permutation
   of the `E[2]` torsor.  Determine whether its affine conjugacy class carries
   more information than its cycle type.
2. **Full sixteen-point successor.**  Frobenius acts on `[4]^-1(T)` as one
   affine transformation of the `E[4]` torsor.  Determine whether the complete
   quotient-decorated cycle signature modulo `2` determines conjugacy in
   `AGL(2,Z/4)`.

The first question is settled symbolically before the second census.  No
finite-field target or scalar label is read in either phase.

## Source-linked algebraic model

Jones--Rouse defines the arboreal representation by choosing
`beta_n` with `[ell^n] beta_n = alpha` and sending Galois `sigma` to

```text
(sigma(beta_n) - beta_n, sigma|E[ell^n])
```

in `T_ell(E) semidirect Aut(T_ell(E))`; see
<https://arxiv.org/abs/0706.2384>, Definition and Proposition 3.1.
Cerchia--Rouse gives the same finite-level representation in
`E[ell^n] semidirect Aut(E[ell^n])`; see
<https://arxiv.org/abs/1909.07468>, lines 15--20 of the arXiv text.
Liang--Rouse specializes the rational-two-torsion case to an affine 2-adic
representation; see <https://arxiv.org/abs/1810.10583>.

For an H116 marked curve over `F_p`, a marked point `T`, and a chosen
`beta in [4]^-1(T)`, fix a basis `E[4] ~= (Z/4)^2`.  The typed representation
map is

```text
theta_beta : [4]^-1(T) -> (Z/4)^2,
theta_beta(X) = X - beta.
```

If the Frobenius matrix on `E[4]` is `M` and
`c = Frob(beta)-beta`, its action is `u |-> M*u+c`.  Changing `beta` translates
coordinates and changing the torsion basis applies a linear coordinate
change; together these are conjugation in `AGL(2,Z/4)`.  The doubling map is
equivariant and becomes reduction modulo `2`, so the parent quotient is the
affine action on `(Z/2)^2`.  Every represented point remains in the same
`[4]`-division torsor, and doubling lands in `[2]^-1(T)`; there is no DLP
transport to another curve or subgroup.

## Phase A: four-child return obstruction

`AGL(2,2)` acts faithfully on the four points of `(F_2)^2` and has order
`4 * |GL(2,2)| = 4 * 6 = 24`.  Hence this action is the full symmetric group
`S_4`.  In a symmetric group two permutations are conjugate exactly when
their cycle types agree.  Therefore an individual four-child return map has
no affine-conjugacy invariant beyond the already retained cycle census.

Formal obligations:

- use Mathlib's `Equiv.Perm.isConj_iff_cycleType_eq` to prove the general
  permutation statement;
- state the affine specialization with an explicit surjectivity premise, so
  the theorem does not silently assume that an arbitrary affine action is the
  full symmetric group;
- audit the theorem with the existing H116 Lean gate, with no `sorry` and no
  `native_decide`.

This closes only the proposed *individual-fiber* kernel-return phase.  It does
not show that the simultaneous affine action on the full `E[4]` torsor is
redundant.

## Phase B: frozen `AGL(2,Z/4)` census

Enumerate all matrices `M in Mat_2(Z/4)` with odd determinant and every
translation `c in (Z/4)^2`.  The expected population is

```text
|GL(2,Z/4)| = 96,
|AGL(2,Z/4)| = 16 * 96 = 1536.
```

For each affine element `g=(M,c)` compute:

1. its full cycle type on the 16 points of `(Z/4)^2`;
2. its induced affine action on the four quotient points modulo `2`;
3. each quotient orbit's multiset of full-leaf cycle lengths, canonically
   sorted with the quotient cycle length;
4. its exact conjugacy class under all 1,536 affine coordinate changes.

The frozen observable is the resulting **quotient-decorated cycle signature**.
It is deliberately at least as informative as the prior x-folded H116 parent
profile.  The primary statistic is

```text
number of quotient-decorated signatures containing >1 affine conjugacy class.
```

Also report the total conjugacy-class count, total signature count, maximum
classes per signature, collision-pair count, class-size checksum, and a
canonical representative for every collided class.

### Prediction and decision rule

- **Successor survives:** at least one quotient-decorated signature contains
  two distinct `AGL(2,Z/4)` conjugacy classes.  Preserve the smallest
  canonical collision as the next finite-field invariant target.
- **Successor is redundant:** every signature contains exactly one conjugacy
  class.  Record the finite obstruction and repeat the same frozen census at
  modulus `8`, without inspecting scalar labels.

No threshold may be changed after the census.  Either outcome is retained.

## Controls

The native Rust producer must reject the run unless all controls pass:

1. exactly 96 invertible matrices and 1,536 affine elements are enumerated;
2. matrix and affine inverse identities hold on both sides for every element;
3. each action is a permutation of all 16 points;
4. reduction modulo `2` commutes with every affine action;
5. quotient profiles partition all 16 leaf points and every full cycle maps
   to one quotient orbit;
6. conjugacy classes partition all 1,536 elements;
7. every class-size sum is 1,536 and every conjugate has the same frozen
   signature;
8. the modulus-2 control has 24 affine elements, five conjugacy classes and
   five cycle types, with a one-to-one class/type correspondence;
9. a separate replay produces byte-identical JSON.

The implementation may compile and run algebra-free self-tests before the
source freeze, but the modulus-4 census entry point may not execute until its
source, protocol, launch manifest and hashes are committed and pushed.

## Cost and evidence boundary

This census is a fixed finite search: at most `1536^2` conjugations and 16
point evaluations per signature.  Its operation count and wall time are
reported, but it is not an ECDLP performance comparison.  If a distinct class
survives, computing the corresponding fixed-level division-torsor observable
uses fixed-degree finite-field arithmetic and therefore has expected cost
polynomial in `log p`; the later scalar-label panel must measure that claim's
actual construction cost.

An exact generic scalar-parity theorem would still give the public recursion

```text
d = k mod 2,
Q' = [2^(-1) mod r] (Q - [d]P) = [floor(k/2)]P,
```

and `O(log r)` fixed-level calls, hence polynomial and subexponential total
work.  This protocol does not establish that theorem. [pcc:unverified]

