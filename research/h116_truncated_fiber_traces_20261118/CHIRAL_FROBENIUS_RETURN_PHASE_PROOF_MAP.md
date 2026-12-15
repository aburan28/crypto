# H116 Frobenius return-phase proof map

Status: theorem design and assembly map for the frozen affine-torsor census.
Every mathematical conclusion in this file is `[pcc:unverified]`.

## Typed transfer map

For a point `T` on an elliptic curve and a chosen division point `β` with
`[4]β = T`, the full division fiber is

`X_T = {X | [4]X = T}`.

After choosing a basis of `E[4]`, use the torsor coordinate

`θ_β : X_T -> (Z/4Z)^2`, `θ_β(X) = X - β`.

The map is a bijection because `X - β` lies in `E[4]`, and translating any
`u in E[4]` back by `β` gives a point of `X_T`.  Arithmetic Frobenius becomes
the affine permutation `u |-> M u + c`.  Replacing `β` or the torsion basis
conjugates this permutation in `AGL(2,Z/4Z)`; it does not select a canonical
label.  Reduction modulo two is the quotient to the four-point `[2]` fiber.

This transfer preserves the full finite fiber.  It does **not** yet provide a
map from an ECDLP instance to an easier DLP, a decoder, or an asymptotic
speedup. [pcc:unverified] The frozen experiment asks only whether exact affine conjugacy at
level four contains information not already present in the quotient-decorated
cycle census.

## Lean instance gate

1. **Structure above.** `Equiv.Perm α`, its group structure, `cycleType`,
   `IsConj`, and a homomorphism `ρ : G ->* Equiv.Perm α` from the affine group.
2. **Theorem used as stated.**
   `Equiv.Perm.isConj_iff_cycleType_eq` from
   `Mathlib.GroupTheory.Perm.Cycle.Type`.
3. **Object as an instance.** A return map is used through its natural finite
   permutation `ρ g`; no new syntax or study-local permutation type is made.
4. **Assembly probe.** Given surjective `ρ` and equality of cycle types, apply
   the Mathlib theorem, unpack `isConj_iff`, and lift the conjugating
   permutation through the surjectivity hypothesis.
5. **Missing components only.** The concrete assertion that the natural
   `AGL(2,2)` action is surjective onto `Equiv.Perm (Fin 4)` remains a finite
   instance obligation.  The frozen Rust modulus-two census supplies a
   computational control, not a Lean proof of that assertion.
6. **Inheritance table.** See below.

The rational-two-torsion successor uses the existing finite module
`Fin 2 → ZMod 2`. Its selected linear part is the explicit endomorphism
`(x,y) ↦ (y,x+y)`. The checked endpoint enumerates the four vectors through
Lean's ordinary decidable proposition evaluator; it does not use
`native_decide`, a custom axiom, or a study-local field implementation.

The finite-field class successor uses `Fin 2 → ZMod 4`. Its two supplied
linear representatives are the identity and the shear `(x,y) ↦ (x,2x+y)`.
Lean's ordinary decidable proposition evaluator checks that their fixed
subtypes have cardinalities 16 and 8. A separate conditional theorem says
that these counts select one of two supplied, distinct classes once membership
in that two-class table is already assumed. It does not prove the finite
table, the Rust elliptic-curve implementation, or that an observed marked
fiber belongs to either class. [pcc:unverified]

## Statement table

| Statement | Kind | Owner | Structure | Hypotheses |
| --- | --- | --- | --- | --- |
| `cycleType_complete_for_returnPhase` | endpoint | H116 study | `Equiv.Perm α` | finite decidable domain |
| `returnPhase_conjugator_lifts` | endpoint | H116 study | surjective `G ->* Equiv.Perm α` | group, finite decidable domain, surjectivity, cycle-type equality |
| `orderThreeLinear_fixed_eq_zero` | finite endpoint | H116 study | `Fin 2 → ZMod 2` | fixed by `(x,y) ↦ (y,x+y)` |
| `orderThreeLinear_no_nonzero_fixed` | corollary | H116 study | `Fin 2 → ZMod 2` | nonzero vector |
| `class16Linear_fixed_card` | finite endpoint | H116 study | `Fin 2 → ZMod 4` | identity representative |
| `class25Linear_fixed_card` | finite endpoint | H116 study | `Fin 2 → ZMod 4` | shear representative `(x,y) ↦ (x,2x+y)` |
| `fixedCount_selects_twoClass` | conditional classifier | H116 study | arbitrary supplied class type | distinct two-class table, fixed counts 16/8, candidate membership |
| `certifiedDivisionPoint` | generic bridge | H116 study | additive commutative group | `[r]Q=0`, explicit certificate `m*u=1+k*r` |
| `rationalSubgroup_returnCocycle_isCoboundary` | generic obstruction | H116 study | additive commutative group and additive endomorphism | preceding certificate, fixed rational target, supplied division lift |
| `traceFiber_to_antiFixed` | generic bridge | H117 study | additive commutative group and additive endomorphism | fixed rational half, supplied trace-fiber equation |
| `antiFixed_to_traceFiber` | generic bridge | H117 study | additive commutative group and additive endomorphism | fixed rational half, supplied anti-fixed point |
| `relativeHolonomy_eq_neg_two` | generic identity | H117 study | additive commutative group and additive endomorphism | fixed rational half, supplied trace-fiber equation |
| `traceFiberEquivAntiFixed` | generic equivalence | H117 study | trace-fiber and anti-fixed subtypes | fixed rational half |
| `relativeHolonomy_negation` | generic identity | H117 study | additive commutative group and additive endomorphism | none beyond structure |
| `negEquivariantHolonomy_binaryDecoder_pair_failure` | conditional obstruction | H117 study | odd-order orbit, holonomy and character | holonomy negation equivariance and character negation invariance |

No new generic law is introduced.  There is currently no upstream candidate.

## Inheritance table

| Operation or law | Inherited by |
| --- | --- |
| permutation multiplication and inverse | existing `Group (Equiv.Perm α)` instance |
| cycle decomposition and `cycleType` | `Equiv.Perm.cycleType` |
| cycle type iff conjugacy | `Equiv.Perm.isConj_iff_cycleType_eq` |
| conjugating-element equation | existing group theorem `isConj_iff` |
| affine action composition | supplied `MonoidHom ρ` |
| affine conjugator in `G` | supplied `Function.Surjective ρ` |
| two-torsion field and addition | existing `ZMod 2` commutative-field instance |
| two-dimensional finite module | existing function-space instance `Fin 2 → ZMod 2` |
| explicit four-vector decision | kernel-reduced `decide`, not `native_decide` |
| modulus-four ring and addition | existing `ZMod 4` commutative-ring instance |
| sixteen-vector and eight-vector decisions | kernel-reduced `decide`, not `native_decide` |
| class selection | supplied two-class disjunction and distinctness hypotheses |
| scalar multiplication laws | existing natural scalar action on an additive commutative group |
| Frobenius additivity | supplied `AddMonoidHom sigma` |

## Proof chain

For `g h : G` with equal cycle types of `ρ g` and `ρ h`:

1. Replace the cycle-type equality by `IsConj (ρ g) (ρ h)` using
   `Equiv.Perm.isConj_iff_cycleType_eq`.
2. Replace `IsConj` by a conjugating permutation `π` using `isConj_iff`.
3. Replace `π` by `ρ k` using surjectivity of `ρ`.
4. Return the unchanged conjugacy equation with witness `k`.

For the rational-two-torsion obstruction, unfold the explicit common mod-two
matrix of classes 3, 6, and 9 and decide its fixed-vector equation on the four
elements of `(Z/2)^2`. The only fixed vector is zero. Therefore a nonzero
rational two-torsion vector, which Frobenius must fix, excludes all three
classes.

For the class-16/25 successor, unfold the identity and shear on the sixteen
elements of `(Z/4)^2` and decide their fixed-subtype cardinalities. In the
conditional classifier, split the supplied disjunction saying the candidate
is class 16 or class 25. The incompatible fixed-count equality reduces to
`16 = 8` or `8 = 16`; the compatible branch is immediate. Thus the formal
claim begins only after the finite-table membership premise has been supplied.

For the rational-subgroup return-cohomology obstruction, an explicit natural
number equality `m*u=1+k*r` replaces an imported modular-inverse interface.
Natural-scalar associativity changes `[m]([u]Q)` into `[m*u]Q`; the order
premise kills `[k*r]Q`. Since an additive Frobenius endomorphism fixes `Q`, it
also fixes `R=[u]Q`. Any supplied division point `beta` differs from `R` by
`m`-torsion, and direct subtraction gives
`sigma(beta)-beta=sigma(beta-R)-(beta-R)`. This is exactly the coboundary
representative required for the class in `coker(sigma-I)` to vanish. The Lean
statement does not assume elliptic coordinates and does not prove the Rust
implementation. [pcc:unverified]

For H117, if `P+sigma(P)=R+R` and `sigma(R)=R`, subtracting `R` gives an
anti-fixed point `T=P-R`. Conversely, every anti-fixed `T` gives trace-fiber
point `P=T+R`; these maps are inverse. Direct subtraction gives the relative
holonomy `sigma(P)-P=-T-T`. Holonomy commutes with negation, so any following
character invariant under negation yields the same observation on `Q` and
`-Q`. The existing odd-order pair theorem then forces at least one parity
error in every scalar pair `d,r-d`. The concrete coefficient-major selector's
negation equivariance is verified on all 1,394 Rust ledger rows rather than
assumed by the generic Lean statement. [pcc:unverified]

## Cost and open obligations

The theorem has no algorithmic cost claim.  In the frozen census, the reported
`point_evaluations` field counts only signature-action evaluations; it is not a
total operation count.  Conjugator applications and wall time are reported
separately. The modulus-four census and rational-two-torsion successor now have
byte-identical third producers and second independent recomputations.
[pcc:unverified] The rational-subgroup return-cohomology successor now has two
generic Lean endpoints and a separately replayed 11,152-cell OOS realization.
The focused build completes 1,290 jobs; the new declarations contain only
standard kernel axioms. Remaining obligations are: formalize the general restriction
from a linear `Z/8` action to its affine fiber; independently replay the
class-16/25 finite-field screen; prove the finite-table membership premise
rather than importing it from enumeration; construct a non-rational relative
holonomy that survives rational divisibility; and connect any surviving
invariant to relation generation and decoding before making a complexity claim.
The H117 extension adds a 3,165-job focused build and a six-theorem audit with
zero failing and zero trusted declarations. Its measured negation hypothesis
closes only the frozen x-character; signed y-data or a non-equivariant oriented
section remains outside the theorem and requires a separately frozen test.
