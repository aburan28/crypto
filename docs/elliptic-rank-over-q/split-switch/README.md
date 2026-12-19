# One fixed inert twist changes every finite split product

Write E_d for y²=x³+d²x+9d³ over ℚ and s(d) for its 2-Selmer
dimension. The two-torsion cubic is irreducible, so the rational
rank is at most s(d).

**Arithmetic argument for review.** There exist infinitely many
distinct primes p_i splitting completely in the cubic field of
θ³+θ+9=0, pairwise quadratic residues and all 1 modulo eight,
and a fixed c in {1,17} such that for every finite set I,

    s(257 c ∏_{i∈I} p_i) = 0,
    s(257 (17/c) ∏_{i∈I} p_i) = 2 |I|.

The same c works for every set, including sets with gaps. Thus a
single twist by 17 exchanges an entire rank-zero family with one
having arbitrarily large Selmer bounds. The proof does not choose
which orientation occurs infinitely often. The large side gives no
positive lower bound for rational rank. Uniform boundedness over ℚ
remains open. [pcc:unverified]

There are also distinct inert primes q_i, disjoint from this list
and from 17 and 257, for which additionally multiplying the two
parameters by ∏_{j∈J} q_j changes the two dimensions respectively
to 2|I ∩ J| and 2|I ∖ J| for every finite J. In particular, the
first family remains rank zero if J is disjoint from I. For each
fixed individual parameter in this construction the normalized
norm kernel of the [sextic comparison](../sextic-twists/README.md)
has dimension 2+2|I|, independent of the switches. Indeed the
prime 257 forces localization rank two and contributes two to m.
[pcc:unverified]

## Local planes

Take A=E_257. The [prime criterion at 257](../sextic-twists/README.md)
gives Sel₂(A)=0. The prime 17 is inert and is a square modulo 257.
Identify two-torsion on all twists. All new primes will be 1 modulo
eight and square modulo 257. Hence the new twists are locally
trivial at two, infinity and 257. At seven and 313 the original
minimal discriminant valuations are one and unramified twisting
preserves the local condition. Other good primes away from the
twisting factors retain the unramified condition. At a good inert
prime the full local H¹ is zero by local duality and the Euler
characteristic formula. See [Mazur–Rubin, §§2–3](https://arxiv.org/pdf/0904.3709#page=8).

At a good odd split prime p, the local H¹ has dimension four and
unramified plane U. Use the global quadratic forms of
[Klagsbrun–Mazur–Rubin, §5 and Proposition 5.8](https://arxiv.org/pdf/1111.2321#page=14).
The Kummer planes are totally singular. The two ramified squareclasses
give the two distinct totally singular complements of U. In particular
multiplying a ramified parameter by a nonsquare unit exchanges them.

Let W_p relax the conditions for A at p alone. Its dimension is two
by [Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8)
since the strict group is zero. Its localization at p is injective
and misses U except at zero by the base vanishing. Global reciprocity
for the quadratic forms makes this image totally singular, since at
all other places it is in the local Kummer space.

To see the two choices concretely, use coordinates (x,y) with
U given by x=0 and one singular complement by y=0. Choose dual
bases so that the quadratic form is det(x,y) on two binary planes.
A complement is a graph y=f(x). Testing det(x,f(x)) on the three
nonzero vectors forces f=0 or the identity. The two graphs have
trivial intersection. Thus exactly one of the two ramified conditions
keeps all of W_p and the other kills it.

## Choosing the primes and eliminating interactions

Inductively form a finite Galois extension Ω from the splitting
field, the eighth roots of unity, the square roots of 257 and all
earlier p_j and q_j, and fields trivializing every cocycle in a
basis of every earlier W_{p_j}. For a cocycle z use the kernel of
the homomorphism g ↦ (z(g),ρ(g)) into the semidirect product with
the two-torsion action ρ. These extensions are all unramified at
17. Indeed at 17 the representation is unramified, and the local
restriction of each class is zero. A coboundary restricts to zero
on inertia. This is why the fixed inert prime can be prescribed
independently of all earlier classes.

By Chebotarev choose a fresh good prime p_i splitting in Ω but
inert in ℚ(√17), possible since the latter ramifies at 17.
Then every earlier W_{p_j} localizes to zero at p_i and the
required quadratic residues hold in both directions. The reverse
localizations vanish as well. Pair a class from W_{p_i} with all
classes in W_{p_j}. All local pairings away from p_j vanish,
including at p_i by construction. At p_j the new class is in U
and annihilates the entire old complement by reciprocity, forcing
zero by perfect duality between the two planes.

Choose q_i with three-cycle Frobenius in the cubic splitting field,
1 modulo eight, square at 257 and the earlier p_j, and nonsquare
at p_i. The quadratic subfield of the splitting field is
ℚ(√−2191). It is disjoint from the multiquadratic field generated
by the eighth roots of unity and the indicated square roots, by
ramification at 313. The indicated squareclass conditions are
independent by valuations at the odd primes. Chebotarev supplies
q_i, and future p_j are forced square at q_i. All choices exclude
the finite set of previously used and bad primes.

## Simultaneous conclusion

Relax at the p_i for i in I. Again by strict versus relaxed duality
the dimension is 2|I|. The W_{p_i} inside are independent by their
localizations, so their direct sum is the entire relaxed space.
Twisting by the product of the p_i selects at each p_i exactly
the ramified condition selected by p_i alone, by mutual squareness.
Multiplication by 17 exchanges every choice. Multiplication by q_j
exchanges only the choice at p_j if present. Each factor therefore
contributes either zero or two independently. Pass to an infinite
subsequence with the same singleton choice and retain the associated
q_i. This gives both formulas. No distribution of the singleton
choice is assumed. [pcc:unverified]

## Evidence and formal boundary

[Switch.lean](Switch.lean) covers twelve declarations in
`EllipticRank.Switch`. The selection and arithmetic identifications
above remain external.

| Names | Lean scope |
| --- | --- |
| F, V, det, graph | Binary local model |
| reverse, choices, plane, meet | Perfect test, classification and intersection |
| space, restrict, size, extremes | Product of graph intersections, equivalence with functions on matching indices, cardinality and both extremes |

[PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
gives s from the upper rank plus obstruction dimension. The
[GP checks](check.gp) and [independent residue and plane checks](controls.py)
cover the following cases in the [audit](verification.log).

* At 2137 and 99529 the dimension is two per selected prime before
  twisting by 17. The inert primes 401 and 89 change the first and
  second coordinates respectively. All 32 parameter choices pass.
* A separate triple 47417, 55697, 73009 uses 433 in place of 17.
  All eight subproducts have dimension zero with the anchor 257
  and twice the number of selected primes after twisting by 433.
* Replacing 99529 by 2713 keeps the singleton behavior and the
  mutual residue condition. Yet s(257·2137·2713)=2 instead of four.
  Thus those simpler tests cannot replace the cocycle conditions.

These are finite checks of dimension patterns. They do not certify
that the sample primes were selected by the inductive construction.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
