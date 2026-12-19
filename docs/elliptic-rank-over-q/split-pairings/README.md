# Simultaneous 4-descent on finite products of split primes

Write E_d for y²=x³+d²x+9d³. Write s₂,s₄ for the dimension of
Sel₂ and the dimension of the image from Sel₄, respectively. There
is no rational two-torsion. The rank is at most s₄.

**Arithmetic argument for independent review.** For every finite
k take k of the split primes p_i of the [preceding construction](../split-switch/README.md)
with the additional splitting conditions below. Choose b in
{1,17} giving the large side. There are distinct auxiliary inert
primes r₁,…,r_k and q such that for **every** subset T, writing

    d_T = 257 b ∏_{i in T} (p_i r_i),     n = 2 |T|,

the bounds are as follows. [pcc:unverified]

| Parameter | s₂ | s₄ | Consequence |
| --- | ---: | ---: | --- |
| d_T | n | 0 | Rank zero, Sha[2^∞] ≅ (ℤ/2)^n |
| q d_T | n | n | All n dimensions lift through 4-descent |
| 17 d_T or 17 q d_T | 0 | 0 | Rank zero |

Parameters are read modulo squares. The same q works on the whole
finite list, including both singletons and larger products. The
auxiliary primes may depend on k and the entire chosen list.
There is no conclusion about a single infinite list of corrected
products, or a positive lower bound on rank from full survival.
Uniform rank over ℚ remains open.

## The common spaces

In the earlier induction also require the p_i to be squares at
7 and 313 by adjoining the corresponding square roots to Ω.
These fields are unramified at 17 and the previous Chebotarev
argument still applies. On the large side the space for T is

    W_T = ⊕_{i in T} W_i

inside common Galois cohomology. Each W_i is a binary plane,
unramified outside 2,7,257,313 and p_i, with zero localization at
every other p_j. All twists have the same two-torsion module V.
Choose representatives of the basis classes vanishing on the
decomposition group at 17. This is possible by a global coboundary
adjustment for each class since the local H¹ at 17 vanishes.
At p_j for j≠i the action is trivial, so vanishing of a local
class already forces the cocycle itself to vanish there.

For every unordered pair e of distinct basis elements, fix an
ordering a,b' of the two cocycles. Write B for the binary Weil
pairing. Fix a continuous cochain γ_e satisfying

    γ_e(gh) = γ_e(g) + γ_e(h) + B(a(g),g b'(h)).

The cup product is locally trivial by Kummer isotropy on the full
product, hence globally trivial by Brauer reciprocity. One may
kill extraneous odd inertia of γ_e by adding quadratic characters
as in the [cochain construction](../mean-radical/README.md).
In particular take it unramified outside the fixed bad places,
17 and the p_i supporting e. At every other odd good prime the
cocycles vanish on inertia, where the cochain is a character.
Twisting it by the character of the product of the extraneous
primes removes precisely those odd inertia restrictions.

## Why an entry varies affinely

For T containing the one or two indices supporting e, let P_T(e)
be the Cassels–Tate entry before introducing the inert corrections.
We claim there are binary constants b_e and δ_ie with

    P_T(e) = b_e + ∑_{i in T} δ_ie.

It suffices to compare T and T ∪ {j} for j outside T. The precise
input is the common-class comparison in the proof of
[Morgan, Proposition 3.3, equations (3.5)–(3.6)](https://api.repository.cam.ac.uk/server/api/core/bitstreams/cd15c83e-4515-41c7-b6bc-daf3c3b6f2c3/content#page=13).
The proposition as stated requires no local fixed vectors at new
ramified primes. Here p_j splits. We give the additional argument
needed for this use of the comparison. [pcc:unverified]

Both classes belong to both Selmer groups. In (3.5) the quotient
condition is the intersection and the subobject condition is the
sum. The two common classes therefore qualify for the pairing and
its dual via local self-duality. Use the same lift 1⊗a and cochain
χ_j cup γ_e in (3.6), with χ_j the character of p_j. The local
terms can be evaluated without an inverse of Frobenius minus one.

* At infinity, 2, 7, 257, 313 and the other selected split primes
  the character χ_j is trivial. Use the split lift.
* At p_j and at 17 the cocycle a is zero on the local group.
  Choose the zero local lift. The remaining term is the invariant
  of χ_j cup γ_e locally, independent of T. At 17 even this term
  vanishes if γ_e is unramified there. No vanishing there is needed.
* Elsewhere the curve has good odd reduction and all data are
  unramified. The unramified local H² vanishes.

Thus the change depends only on j and e. Start with the smallest
support of e, taking zero slopes on its supporting indices. This
proves the displayed formula subject to the external common-class
comparison. This step is separate from the inert-prime application. [pcc:unverified]

## One auxiliary prime realizes any simultaneous change

Require an auxiliary prime to be inert in the cubic field and square
locally at all fixed bad places, at 17, at every p_i, and at any
previously chosen auxiliary primes. Then all W_T stay unchanged.
For an eligible Frobenius σ the change on e is

    γ_e(σ) + B((σ−1)⁻¹ a(σ), b'(σ)).

This time [Morgan's proposition](https://doi.org/10.1112/plms.70066)
applies directly. This change is the same on every T where e
occurs, even after the earlier auxiliary twists.

Take a finite Galois quotient carrying the action, cocycles,
cochains and multiquadratic congruences. Eligible elements exist
because a three-cycle is trivial on every abelian quotient of S₃.
On the kernel H of the action on V the basis cocycles evaluate
jointly onto V^n for n=2k. Indeed H¹(S₃,V)=0 by the normal subgroup
of order three, so restriction leaves the basis independent.
The joint image is an S₃-submodule. A proper submodule would be
annihilated by a nonzero equivariant map V^n → V by semisimplicity
of this direct sum of simple modules. Such maps are binary linear
combinations of projections since End_S₃(V) is the binary field.

For any entry choose h in H with only its two cocycles nonzero,
taking independent values there. Left multiplication by h² preserves
eligibility, kills the increment of every cocycle and flips precisely
that entry of the cochain values by the displayed cup identity.
Repeat to reach any alternating table. The changes are class functions
as in Morgan's formula, so Chebotarev supplies infinitely many choices
for the next prime. This step alone gives arbitrary pairings at a
**single** full product without the split comparison above.

## Choosing the corrections

For each e designate one of its supporting indices i(e). To obtain
any desired alternating matrix G restricted to each W_T, prescribe
the change from r_i on entry e to be

    −δ_ie + [i=i(e)] (G_e − b_e).

When e occurs its designated index occurs exactly once. Summing
therefore leaves G_e on every T. One can also prescribe new slopes
by adding them to the corresponding changes. Take G to be the
orthogonal sum of determinant forms on the W_i. Every restriction
to whole blocks is nonsingular. Finally choose q giving the change
G itself. All restricted pairings become zero.

By [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530#page=5)
the radical is the image from 4-descent. When it vanishes, Kummer
forces rank zero and 2 Sha[4] = 0. Hence there are no elements of
order four or higher 2-power order. This gives the first row.
All auxiliary primes preserve the small side too.

## Verification boundary and finite controls

[Cube.lean](Cube.lean) has ten names under `EllipticRank.Cube4`.

| Names | Lean scope |
| --- | --- |
| F, V, det, twice, shift | Binary plane and square identity on the action kernel |
| tune, simultaneous, constantTable | Correction and simultaneous summation assuming affine entries |
| form, perfect | Trivial radical on the selected determinant blocks |

The arithmetic inputs and the construction of primes are external.
[controls.py](controls.py) checks 363,792 affine instances, detects
181,896 failures after dropping the designated contribution and
tests independent toggles through dimension ten.

[check.gp](check.gp) uses the earlier split pair 2137,99529 and the
inert corrections 6673,18617 with q=23801. These are finite dimension
checks, independent of the strengthened prime selection above.
[PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
gives s₄ as the upper bound and s₂ as that bound plus the obstruction
dimension. Each [log](verification.log) row lists the mask and
(s₂,s₄) for the original, corrected, q-corrected and both 17 twists.
For the full pair these are (4,2), (4,0), (4,4), (0,0), (0,0).

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
