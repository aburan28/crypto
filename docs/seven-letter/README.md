# Seven letters give 469 triple patterns and at most eight gaps

Fix seven distinct letters in an abelian group. For each target take all
unordered triples of letters with repetition summing to it. Each triple
gives one count row in common letter order and represents one orbit of
words under position permutations. The profile counts triples with three,
two and one distinct letters. A gap is an unordered pair of targets with
equal profiles and unequal rational row ranks.

**Classification.** Up to simultaneous letter permutation and target
exchange there are **469** realizable pairs of complete fibers over finite
abelian groups. The ranks always differ by one. Exactly **43** patterns
occur in torsion-free groups. The maximum number of gaps on one alphabet
is **eight** over finite abelian groups and **three** over torsion-free
groups. Both equality cases are characterized below.

| Ranks, lower first | Patterns |
| --- | ---: |
| 3 and 4 | 1 |
| 4 and 5 | 111 |
| 5 and 6 | 251 |
| 6 and 7 | 106 |

This computer-assisted proof extends [#8182](https://github.com/isogeny-labs/crypto/pull/8182)
and [#8184](https://github.com/isogeny-labs/crypto/pull/8184) without
using their classifications as inputs.

## Catalog and realization in a specified group

[patterns.tsv](patterns.tsv) is the complete classification, one line per
pair. The first field contains six space-separated values in this order.

1. Pattern number.
2. Rank of the joint relation lattice.
3. Number of labeled partitions of all 84 triples extending this fixed
   pair, keeping both fibers complete and the letters distinct.
4. Largest gap count among those partitions.
5. Universal group in invariant factors, with x for direct product,
   Cn for a cyclic group of order n and Z for an infinite cyclic factor.
6. Torsion-free realizability flag.

After the tab come the two ranks and the lower and higher fibers separated
by a vertical bar. A string such as 036 denotes letter indices. There
are 70 universal group types, with 321 finite cases, 143 cases of free
rank one and five of free rank two. For example the unique rank-three
lower case is number 252, with group C₃³ × Z.

Translate letter 6 to zero. Let the other six letters freely generate
Z⁶. Drop the last count coordinate from triple rows. In each fiber
choose one anchor and take all differences from that anchor. Let L be
their joint integer span. Form the forbidden list F from all 21 letter
differences and each omitted triple minus the corresponding anchor for
each of the two fibers.

The universal group is U = Z⁶/L. **The pattern occurs in G precisely
when a homomorphism U → G sends every member of F to a nonzero element.**
Apply the map to the formal letters, then translate by an arbitrary c
and shift the two sums by 3c. Necessity follows by cancellation and
completeness. Conversely the imposed equalities hold by construction
and F excludes every unwanted coincidence. The targets are distinct
since the lists are nonempty and disjoint.

In particular F avoiding L suffices for some finite realization.
In a cyclic decomposition retain torsion and reduce all free coordinates
modulo an integer larger than the absolute values of all free coordinates
of F. To preserve an entire triple partition use all nonzero triple
differences as well. For torsion-free realizability F must avoid the
rational span of L, since every map into a torsion-free group kills
torsion. This suffices by projecting to the free quotient and choosing
an integer linear form nonzero on the finitely many required differences.

## All eight-gap alphabets

Up to translation the complete answer is

    H = ⟨a⟩ of order 4,
    A = H ∪ {b, b+2a, 3b},
    order of b modulo H equal to 8 or at least 10.

For example in C₃₂ use a = 8, b = 1, giving {0,1,3,8,16,17,24}.
The eight pairs join every target in H to each of 3b and 3b+2a.

**Sufficiency.** The coefficient of b in a triple can be 0 through 7
or 9. Under the order condition only coefficient 0 contributes to H
and only 3 contributes to the other two targets. Each fiber in H is
a translate of the zero fiber in C₄, since multiplication by three is
invertible there. Its rows in cyclic indices are 000, 013, 022, 112,
233. The four repeated-letter rows are independent by strict diagonal
dominance on their centers, so the rank is four.

For either higher target there are three triples consisting of 3b and
a pair in H with prescribed sum 0 or 2a. The three pairs have disjoint
supports and two are doubled. Two more triples use only b and b+2a,
one constant and one doubled. The five rows are independent by restricting
first to H and then to the two remaining letters. Each side has one
all-distinct, three doubled and one constant triple.

**Necessity.** The exhaustive partition checks below give only patterns
56 and 60 at the maximum. [maxima.txt](maxima.txt) lists the ten labeled
maximum partitions, five per pattern. Each line gives the pattern, the
group of the **whole partition**, the seven coordinates in index order,
then eight target pairs with lower rank first. In each line take a to be
letter 3 and b to be letter 6. The first four letters are 0,2a,−a,a,
letter 4 is b+2a and letter 5 is either 3b or 3b+2a. In the latter case
replace b by b+2a. These equalities persist in every realization because
it factors through the group of the partition. Distinctness forces a
to retain order four. Every H target in these partitions has only
triples internal to H. If the relative order of b were 1 through 7 or
9, a triple with that positive coefficient would give an extra row in
H. This proves the necessity and excludes order nine in particular.

## The torsion-free maximum

[integers.txt](integers.txt) gives the pattern number, maximum multiplicity
in a torsion-free group for that pattern and seven integer letters attaining
it. Of the 43 patterns, 25 have torsion-free maximum one, 15 have maximum
two and three have maximum three. The only ones attaining three are
445, 451 and 454. Each has universal group Z. Their integer examples
are translates or reflections of the same set. Thus in any torsion-free
abelian group the maximizers are exactly

    c + {0, 3a, 4a, 6a, 7a, 8a, 13a},   a ≠ 0.

Indeed each generator of the universal infinite cyclic group must map
to a nonzero element, hence injectively. Conversely such maps preserve
all sum comparisons.

## Two exhaustive pair searches

Two different triples in one fiber cannot contain the same unordered
pair, including a double. Cancellation would identify their remaining
letters. At most three pure triples can occur per fiber in a gap because
the two profiles agree and pure triples cannot be shared. A family's
rank is one plus the rational rank of its anchor differences. Differences
have mass zero, dropping a coordinate is injective there, and the anchor
has mass three. Thus the lower family must be dependent and have rank
below seven.

* [search.cpp](search.cpp) uses conflict masks and Euclidean triangular
  lattice bases. It grows the lower list in lexicographic order, requiring
  a minimal image under all 5040 permutations at every prefix. If a
  prefix had a smaller image then the same permutation would reduce the
  full sorted family, since its first entries can only get smaller when
  the remaining words are inserted. A forced missing row prunes only
  when it is no longer available. A full-rank quotient of order below
  seven cannot hold the alphabet. The higher list is built with fixed
  shape quotas in pure, doubled, distinct order. Minimize its first word
  and finally the entire list in that order under the lower stabilizer.
  Each insertion tests distinctness and preservation of the lower fiber.
  The final test also requires the higher fiber to be complete.
* [audit.cpp](audit.cpp) translates letter 0 to zero. It grows unordered
  families by all compatible one-word extensions, deduplicating each
  level by sorting letters by their incidence counts and trying all
  permutations within ties. The score packs three counts in base 32,
  enough since a family uses disjoint subsets of the 28 unordered
  letter pairs. It tries higher lists in descending order within each
  shape, without stabilizer pruning. Smith reduction tracks letter
  images and checks actual triple sums for completeness. Surviving
  pairs are converted to the first search's convention.

Both retain 518 possible lower families and agree on every final pair.
The lower rank fixes the orientation. The different orders used for
the two lists affect only the representative.

## Why the partition search terminates and is complete

Start from the joint lattice of a surviving pair. Compute the partition
of all triples by equality in its quotient. Recursively equate any two
different classes by adjoining the difference of representatives,
retaining distinct letters and both original fibers. Each step strictly
reduces the number of classes. The partition determines the lattice
because every generator was a triple difference now internal to a class,
and conversely every internal difference lies in the lattice. This
justifies memoization. Every realizable coarsening is reached by adjoining
its equalities successively. The original forbidden conditions remain
valid throughout because each intermediate lattice lies in the final
kernel. Every visited partition is finitely realizable by the reduction
argument above.

[partitions.cpp](partitions.cpp) uses triangular remainders and checks
the invariant factors by gcds of minors of the lattice basis. It tests
torsion-free feasibility by rational rank increases. [refine.cpp](refine.cpp)
uses Smith coordinates and skips duplicate differences up to sign.
It computes row ranks modulo the prime 2³¹−1, exact since each minor
has magnitude at most 3⁷ by Hadamard. For the integer examples it projects
each partition to its free part and requires no classes to merge. It
evaluates the remaining coordinate vectors as polynomials at successive
positive integers until all sums are separated. Only finitely many roots
are excluded.

Across the 469 fixed pairs both implementations count 7236 partitions,
with repeats across different distinguished pairs. They agree per pair
on counts, maxima, lattice ranks, group types and torsion-free flags.
The distribution of the maximum over finite groups is

| Maximum | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Patterns | 184 | 168 | 73 | 32 | 5 | 5 | 0 | 2 |

## Reproduction and scope

Run `sh replay.sh` here with GCC supporting C++17, 128-bit integers and
undefined-behavior sanitization. It builds all four programs, compares
the two searches and checks the three certificate files. The counts
are for patterns and their labeled extensions. They do not count
distinct alphabets in a specified ambient group.
