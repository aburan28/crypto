# Adjoining one prime to a maximal Monsky seed

**Arithmetic statement for independent review.** Take any positive
squarefree n with k ≥ 1 prime factors, each 1 modulo 8 and each a square
modulo every other. Write Eₘ for y² = x³ − m²x over Q. Call a prime q
eligible if q is 1 modulo 8 and a nonzero square modulo every p dividing n.

Among the eligible primes, the following simultaneous conditions hold on
a set of relative natural density at least 2^(−k−1).

    dim Sel₂(Eₙq) − 2 = 2k + 2
    dim im(Sel₄(Eₙq) → Sel₂(Eₙq)) − 2 = 0
    rank Eₙq(Q) = 0

Thus one can append a single arbitrarily large prime to **any** such
seed, even if the seed has positive rank. Repeating with the new seed
gives rank zero at every subsequent stage and unbounded elementary
bounds. The choice may depend on the entire seed. This differs from
the [simultaneous construction](../square-frobenius/README.md) which
preserves the old 4-descent bound. There is no inference about the
rank of the original seed. Uniform boundedness over Q remains open.
[pcc:unverified]

[Completion.lean](Completion.lean) proves the block argument, the
cochain identity, the conditional prime conclusion and the finite
group count. The arithmetic identifications, normalization and
Chebotarev application below are external to Lean. No priority claim
is intended. [pcc:unverified]

## 1. Use all of the old Selmer group

Write V = Eₙ[2] in binary coordinates. The Weil pairing in additive
notation is ω(u,v) = u₁v₂ − u₂v₁ in any basis. Since the action on V
is trivial, every class of S = Sel₂(Eₙ) is a homomorphism G_Q → V.
Use the first two Kummer square classes of the triple in
[Wang, §2.1 and (2.2)](https://arxiv.org/pdf/1511.03810#page=3).
The [Monsky matrix](../README.md) vanishes. Modulo the old torsion
image the two positive divisors of n range freely and independently.
In particular S contains the characters (p,1) and (1,p) for each p
dividing n, writing 1 for the trivial multiplicative square class.
The old torsion contributes (2,2n) and (−2n,2). [pcc:unverified]

Choose one Galois element gₚ which flips √p and fixes the other prime
roots, √2 and i. Choose g₀ which fixes every prime root and flips both
√2 and i. These choices exist by independence of the square classes
of −1, 2 and the odd primes, using signs and valuations. Evaluation
at g₀ kills the divisor characters and gives (1,1) and (0,1) on the
torsion pair. Evaluation at the gₚ reads the two exponent vectors
once torsion is removed. Therefore

    x ↦ (x(g₀), (x(gₚ))_{p|n})

identifies S with k+1 copies of V. The gₚ need not kill the torsion.
Dropping g₀ would lose one block. [pcc:unverified]

## 2. Compare the forms at all eligible primes

Let B be the Cassels–Tate pairing on S. It is alternating, hence
symmetric over F₂. The principal polarization of an elliptic curve
comes from the rational origin divisor. Use the Selmer pairing for
multiplication by two twice, as in
[Morgan–Smith, Theorem 1.3, Example 1.4 and Definition 3.2](https://arxiv.org/pdf/2103.08530#page=5).
The left radical is the image from level four. Rational Kummer classes
lift to level four and both radicals contain the torsion image.
These facts require no finiteness conjecture for Sha. [pcc:unverified]

For each ordered pair of classes take a continuous binary cochain with

    γₓᵧ(ab) = γₓᵧ(a) + γₓᵧ(b) + ω(x(a),y(b)).

Local Kummer self-orthogonality and Brauer local-global injectivity
give existence as in the [single-square comparison](../square-frobenius/README.md)
and [Smith, Lemma 3.1](https://arxiv.org/pdf/1607.07860#page=13).
We need ramification control to count primes in the stated pool.

At an odd prime ℓ outside 2n the two characters are unramified.
On inertia γ is then an additive character. The wild inertia is
pro-ℓ and tame inertia has a unique nontrivial binary character.
The character of √ℓ restricts to that character. Add it to γ if
necessary. It is unramified at every other odd prime. There are
only finitely many changes since each continuous cochain factors
through a finite quotient. The adjusted γ vanishes on inertia at
every such ℓ and on its conjugates by the displayed law. This works
for every pair without changing any differential. [pcc:unverified]

Take the finite Galois quotient Γ given by the characters x, the
normalized cochains and the characters of −1, 2 and each p dividing n.
For example take the image in the product of the binary groups of
triples (x,y,γ) with multiplication given by the cochain law and
the elementary character groups. This quotient is unramified outside
2n and infinity. Let H be the subgroup fixing i, √2 and all √p.
It kills every x by §1. The cochains on H are homomorphisms invariant
under Γ-conjugacy, again by their law. By quadratic reciprocity the
eligible primes correspond exactly to Frobenius in H away from 2n.
Every h in H occurs up to conjugacy by
[Chebotarev, Milne Theorem 3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173).
[pcc:unverified]

For Frobenius h in H the new pairing restricted to the old S is

    D(h)(x,y) = B(x,y) + γₓᵧ(h).

Here is the local check behind the formula. At infinity and primes
dividing 2n the twist character χ of q is trivial locally. Away from
these places and q both curves have good reduction and unramified
local conditions. At q all old classes vanish locally since they are
unramified with zero evaluation. Thus S embeds in the new Selmer
space. In the cochain calculation of the pairing, reuse the same
set-theoretic lift of x to 4-torsion. Its differential changes by
χ cup x, so the global correction changes by χ cup γₓᵧ. Identical
lifts work where χ vanishes. Elsewhere away from q, the differences
of local lifts and the correction are unramified, giving invariant
zero. At q the local lift term pairs with zero. The correction pairs
the ramified uniformizer character with the unramified character γₓᵧ
and has invariant γₓᵧ(h) in binary notation. See the
[comparison details](../square-frobenius/README.md) and
[local reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf).
The square assumption on Frobenius in the earlier proof was used to
kill characters and evaluate γ. Here membership in H suffices for
the first task and the value of γ is retained. [pcc:unverified]

The new Monsky matrix also vanishes by reciprocity. The full dimension
has increased by two. New torsion classes project onto V under inertia
at q since twisting adds χ times the corresponding 2-torsion point.
They complement S and pair trivially. Hence the pure 4-descent bound
is exactly dim ker D(h), as in
[Twist.inertia_split](../square-frobenius/Twist.lean). In particular
D(h) is symmetric and bilinear for every h by realization at a prime.
This gives the arithmetic inputs of the conditional Lean result with
rank and sel evaluated at nq. [pcc:unverified]

## 3. Why enough primes work

For any subset t of the k+1 coordinates let zₜ be a product of gᵢ²
for i in t, in any fixed order. Each square kills every binary
character. The cochain law gives

    D(zₜ h)(x,y) = D(h)(x,y) + ∑_{i∈t} ω(xᵢ,yᵢ).

For a symmetric binary form there is always a choice of t making
this nonsingular. Induct on the coordinates. Once the old restriction
is nonsingular, extend it by one block i. Suppose both choices of
the new bit fail and pick nonzero radical vectors x and y for the
two forms. Both i-coordinates are nonzero by the old restriction.
Testing the two radicals against each other gives ω(xᵢ,yᵢ) = 0.
In a binary plane this forces xᵢ = yᵢ. Then x+y lies in the old
space and annihilates it, so x=y. Subtracting the two radical
identities now forces xᵢ = 0, a contradiction. [pcc:unverified]

Let U be the good elements of H. Send h to (t,zₜh) for one successful
choice. This map into the subsets times U is injective by cancellation.
Thus |H| ≤ 2^(k+1)|U|. Both sets are conjugacy invariant, so the
relative natural density is |U|/|H| by Chebotarev. This counts elements
with conjugacy class sizes included. No independence assumption on
the entries of the pairing is needed. [pcc:unverified]

## Verification record

All names below are in `EllipticRank.Completion` in
[Completion.lean](Completion.lean). See the [audit](verification.log).

| Names | Scope |
| --- | --- |
| Space, Pair, inside, regular, shift | Binary blocks, support, restricted radical and diagonal changes |
| flip, parallel | Symmetry and nonzero orthogonal vectors in a binary plane |
| extend, choose | Additive symmetric form, nonsingular old restriction for extend, arbitrary finite support for choose |
| word | Coordinate evaluations and cochain law imply the simultaneous product formula |
| complete | Given these inputs and prime supply with the comparison and rank inequality, find a prime above any threshold |
| density | For a finite group realizing all block shifts by translation, count the good elements |

[Binary elimination](controls.py) checks all alternating matrices
through dimension six. Removing a block option or violating symmetry
can defeat the conclusion. [PARI](rank.gp) tests five seeds with two
eligible primes each. The pairs printed are pure 2-Selmer dimension
and the upper rank bound from
[ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).
For example the seed 17·137·257·433 gives (8,2). Adjoining 1249 gives
(10,0) and adjoining 4297 gives (10,2). A positive upper bound does
not establish positive rank. These examples test the outcomes only.
They do not reconstruct the governing extension or check its density.
[pcc:unverified]

Run using a built checkout of the pinned Mathlib revision.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
