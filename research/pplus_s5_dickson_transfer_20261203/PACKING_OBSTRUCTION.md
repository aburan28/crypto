# Four-child packing obstruction for a Dickson transfer circuit

Date: 2026-12-03. Draft PR: #6721. Standing: `[pcc:unverified]`.

## The circuit class

At a mixed Dickson-depth node, the two selector parameters split into two
children each. After the first mixed node, the four parameter pairs are
generically distinct and pair-swap symmetry identifies none of them. Consider
a **gatewise packing transfer** which:

1. represents the four child specializations of the same parameterized
   arithmetic circuit by one element of a four-dimensional unital algebra
   `A` over the base field;
2. evaluates every addition linearly in `A` and every multiplication using a
   bilinear multiplication formula for `A`; and
3. derives an exact norm/nonzero value for a miss, retaining enough information
   to select and replay a zero child for witness recovery.

This includes direct four-lane evaluation, evaluation/interpolation at the four
child parameter pairs, the split algebra `F^4`, and quadratic- or biquadratic-
extension packing followed by conjugation/norm. It excludes a new identity
that rewrites the complete S5 circuit before gatewise evaluation.

## Theorem

Let `A` be a four-dimensional unital algebra over a field `F`. Every bilinear
algorithm for multiplication in `A` uses at least four scalar products in `F`.
Every injective linear representation of an arbitrary element of `A` uses at
least four base-field scalars.

### Proof

Write a bilinear multiplication algorithm with `r` scalar products as

```text
x*y = sum_(j=1)^r lambda_j(x) mu_j(y) w_j,
```

where `lambda_j` and `mu_j` are linear forms and `w_j` is in `A`. Fix `x=1`.
Because `A` is unital, the left-multiplication map `y -> 1*y` is the identity
on the four-dimensional vector space `A`, so it has rank four. The displayed
formula expresses that map as a sum of `r` maps

```text
y -> lambda_j(1) mu_j(y) w_j,
```

each of rank at most one. Rank subadditivity gives `4 <= r`.

For state, an injective linear encoding `A -> F^s` has rank four, hence
`s >= 4`. This proves both claims over every field, independently of whether
`A` is split, a field extension, or another unital packing algebra.
`[pcc:unverified]`

## Consequence for the transfer

If the child circuit has `M_t` multiplication gates and retains `S_t`
arbitrary live field values, gatewise four-child packing satisfies

```text
M_(t+1) >= 4 M_t,
S_(t+1) >= 4 S_t
```

before norm formation, witness descent, certificate construction, or other
overhead. Therefore no fixed doubling factor below four exists for either
work or general retained state in this circuit class. `[pcc:unverified]`

An exact miss is within scope: a nonzero packed norm proves all four child
values are nonzero. A zero norm identifies only that at least one child is
zero; exact witness recovery must select a child and recurse or retain a
selector. Neither operation weakens the miss-side multiplication lower bound.
`[pcc:unverified]`

The theorem does not say that the S5 polynomial has no special global identity.
It closes only the proposed strategy of evaluating the existing child circuit
gatewise in a four-way packing algebra. A future candidate must rewrite or
contract S5 before this four-child interface, rather than accelerating the
interface itself.

## Executable certificate

`packing-obstruction` emits the multiplication table of the split control
algebra `F^4`, the four-by-four matrix for left multiplication by `1`, and the
closed-form state/work recurrence through depth 16. The independent verifier
reconstructs the matrix, computes its rank by a separate elimination routine,
checks all recurrences, and rejects a corrupted rank or recurrence field.

The executable is an auditable instance and transcript check. The all-field
statement rests on the proof above, not on testing finitely many primes. It is
not a zero-knowledge proof or signed PCC verification.
