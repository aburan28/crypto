# A limitation of the 2-descent rank bound over the rationals

The uniform question asks whether a single integer bounds the Mordell–Weil rank
of every elliptic curve over \(\mathbb Q\). It remains open. Mordell's theorem
gives finite rank for each curve. Bounds on the average over curves ordered by
height concern a different quantifier. The bounded-rank prediction of Park,
Poonen, Voight and Wood is a heuristic for elliptic curves, supported by
theorems about a random-matrix model.
[Bounded average rank](https://arxiv.org/abs/1203.0809) ·
[Bounded-rank heuristic](https://arxiv.org/abs/1602.01431)

## Arithmetic theorem

For every \(k\), choose \(k\) distinct primes congruent to \(1\) modulo eight
with Legendre symbol \(+1\) in both directions for every distinct pair.
Given the primes already chosen, take the next prime larger than their sum
and congruent to \(1\) modulo eight times their product. The theorem on
primes in the residue class \(1\) supplies such a prime. Quadratic reciprocity
gives the reverse residue condition. Its product \(n\) is positive, odd
and squarefree.

The off-diagonal entries of Monsky's \(A\) vanish, so its diagonal row sums
vanish. The supplementary laws at \(2\) and \(-2\) make the diagonal blocks
\(D_2,D_{-2}\) zero. Thus the Monsky matrix for
\(E_n:y^2=x^3-n^2x\) has nullity \(2k\). Monsky's theorem identifies
this with the dimension of the pure 2-Selmer group.
[Monsky's appendix to Heath-Brown](https://ora.ox.ac.uk/objects/uuid%3Ae494535c-67cd-4022-9042-f3e3f5363f78) ·
[Matrix conventions, §2.1](https://arxiv.org/pdf/1511.03810#page=3)

## What the bound measures

The arithmetic input is the Kummer exact sequence and the Mordell–Weil
structure theorem. For the congruent-number twists in this construction,
the pure Selmer quotient removes the rational 2-torsion. The pure Kummer
image then has dimension equal to the Mordell–Weil rank, and the cokernel
is \(\Sha(E_n/\mathbb Q)[2]\). Consequently
\[
  \operatorname{rank}E_n(\mathbb Q)
    + \dim_{\mathbb F_2}\Sha(E_n/\mathbb Q)[2] = 2k .
\]
The theorem concerns an unbounded *upper bound*. The decomposition shows
why the example gives no unboundedness result for Mordell–Weil rank.
The exact sequence concerns the finite subgroup killed by two and requires
no finiteness hypothesis on all of the Tate–Shafarevich group.
[Heath-Brown, §1 and appendix](https://ora.ox.ac.uk/objects/uuid%3Ae494535c-67cd-4022-9042-f3e3f5363f78)

For this family a uniform rank bound \(B\) would require enough
Tate–Shafarevich classes to account for at least \(2k-B\) dimensions.
The radical of the Cassels pairing is the image from 4-descent. Bounding
the dimension of that radical after removing the torsion contribution would
give a sharper bound. A theorem that controls only this family would still
leave the question over all rational elliptic curves open.
[Fisher, On binary quartics and the Cassels–Tate pairing](https://doi.org/10.1007/s40993-022-00376-z)

## Native controls

The C checker independently enumerates nonzero squares modulo each small
prime and exhaustively enumerates binary kernel vectors. It checks every
prefix of \((17,137,257,433)\). Reversing one reciprocal pair of entries
and recomputing row sums reduces the last nullity by two. Replacing the
prime pair by \((17,41)\) gives an arithmetic negative control with the
same two-dimensional drop. A separate alternating matrix model verifies
that a rank-six pairing on an eight-dimensional space leaves a
two-dimensional radical. Adding its last alternating block removes the
radical. This is a linear-algebra check of the refinement.

## Formalization record

The declarations are in [SelmerBounds.lean](SelmerBounds.lean), under
the namespace `EllipticRank`. The Mathlib input uses the elementary
theorem `Nat.exists_prime_gt_modEq_one`, which is sufficient for the
progression used here, and `jacobiSym.quadratic_reciprocity_one_mod_four`
together with its supplementary laws.

| Declaration | Hypotheses and conclusion |
| --- | --- |
| `rank_le_pureSelmer` | An injective map into a finite-dimensional vector space over \(\mathbb F_2\) gives the bound on the source dimension. The rank identification is an explicit input. |
| `rank_add_cokernel_eq` | An injective first map and surjective second map with image equal to kernel give the dimension equality. |
| `eight_one_odd` | A positive modulus prime in the class \(1\bmod 8\) is odd. The formal statement only needs the congruence. |
| `append_prime`, `primeFamily_exists` | An admissible list can be extended and such lists exist at every length. |
| `primeFamily_prod` | The product of an admissible list is positive, odd and squarefree. The proof uses uniqueness of prime factors and the list's distinctness. |
| `monsky_eq_zero`, `maximal_nullity` | Every entry of the published matrix vanishes on an admissible list, giving nullity twice its length. |
| `unbounded_monsky_nullity` | For every natural \(k\) there is a valid positive, odd squarefree parameter with matrix nullity \(2k\). |
| `transfer_pure_dimension` | Given the published linear identification of the pure 2-Selmer group with the kernel, the abstract group's dimension is \(2k\). |
| `rank_add_pairing_rank_le` | If the injected rank space lies in the radical of a pairing on the pure Selmer space, its rank plus the pairing rank is at most the pure Selmer dimension. The arithmetic identification for the Cassels pairing is an input. |
| `sha_dimension_threshold` | Given \(r+s=2k\), the rank bound \(r\le B\) holds exactly when \(s\ge 2k-B\). |

The arithmetic geometry behind the Kummer sequence, Mordell–Weil structure
theorem and Monsky identification is imported from the literature.
The corresponding linear maps, equivalence and dimension hypothesis are
explicit inputs. The Lean file verifies the consequences of those inputs
and the unbounded matrix construction. A general bound for ranks of
elliptic curves over \(\mathbb Q\) remains open.

## Reproduce

With Mathlib v4.35.0 at `56a005855ea17e0b0958f73ec801ae140b0a1679`,
fetch precompiled files for the three imports at the top of
[SelmerBounds.lean](SelmerBounds.lean) using `lake exe cache get`
in the Mathlib checkout. Run `bash verify.sh /path/to/mathlib4` with a
C11 compiler. The verifier prints each theorem's axiom dependencies and
runs the native controls.
