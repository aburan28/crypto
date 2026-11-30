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
speedup.  The frozen experiment asks only whether exact affine conjugacy at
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

## Statement table

| Statement | Kind | Owner | Structure | Hypotheses |
| --- | --- | --- | --- | --- |
| `cycleType_complete_for_returnPhase` | endpoint | H116 study | `Equiv.Perm α` | finite decidable domain |
| `returnPhase_conjugator_lifts` | endpoint | H116 study | surjective `G ->* Equiv.Perm α` | group, finite decidable domain, surjectivity, cycle-type equality |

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

## Proof chain

For `g h : G` with equal cycle types of `ρ g` and `ρ h`:

1. Replace the cycle-type equality by `IsConj (ρ g) (ρ h)` using
   `Equiv.Perm.isConj_iff_cycleType_eq`.
2. Replace `IsConj` by a conjugating permutation `π` using `isConj_iff`.
3. Replace `π` by `ρ k` using surjectivity of `ρ`.
4. Return the unchanged conjugacy equation with witness `k`.

## Cost and open obligations

The theorem has no algorithmic cost claim.  In the frozen census, the reported
`point_evaluations` field counts only signature-action evaluations; it is not a
total operation count.  Conjugator applications and wall time are reported
separately.  Remaining obligations are: instantiate the concrete affine action
in Lean, run and independently replay the modulus-four census, audit any
signature collision, and connect a surviving invariant to ECDLP relation
generation and decoding before making any complexity claim.
