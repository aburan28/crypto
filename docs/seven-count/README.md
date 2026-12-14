# Seven-letter alphabets by number of triple gaps

Let G be finite abelian of order n. For a seven-element subset A and a
target x, take every unordered triple from A summing to x, allowing
repetition. Its count row in common letter order represents one orbit
under permutations of positions. The profile counts triples with three,
two and one distinct letters. A gap is an unordered pair of targets
with identical profiles and different rational row ranks.

Write Aⱼ for the number of distinct alphabets with exactly j gaps and W
for the number of alphabets with a distinguished gap. We give an exact
118-term formula for all Aⱼ from the cyclic factors of G.

**Exactly 0, 1, 2, 3, 4, 5, 6 and 8 occur.** Seven never occurs.
The five-gap alphabets form one family in order-13 subgroups. The
eight-gap count also has an independent formula below.

## Using the calculator

Run from this directory with GCC and the GMP C++ development library.

    g++ -std=c++17 -O3 count.cpp -lgmpxx -lgmp -o /tmp/seven-count
    /tmp/seven-count 4 8

This evaluates C₄ × C₈. Supply any positive cyclic factor orders, or
omit the arguments and give one space-separated group per input line.
Keep [coeff.txt](coeff.txt) in the working directory. Output gives the
group, A₀ through A₈ in order, then W. For example,

    C4C8 3293664 45824 20480 3072 2304 0 0 0 512 109312

There are 72,192 alphabets with a gap in this example. Counting each
once per qualifying target pair gives 109,312 instead.

## Formula

For cyclic factors dᵢ set H(k) = ∏ᵢ gcd(dᵢ,k), the number of elements
killed by k. The first column of [coeff.txt](coeff.txt) describes a group
U. Here 1 denotes the trivial group, Ck a cyclic factor, Z an infinite
cyclic factor and x a direct product. For each U multiply n for each
free factor and H(k) for each Ck. Call this product M(U), with empty
product one. It equals the number of homomorphisms U → G.

The eight signed integers after U are c(U,1) through c(U,8). Then

    Aⱼ = n ∑_U c(U,j) M(U) / (5040 j)       for 1 ≤ j ≤ 8
    A₀ = binomial(n,7) − ∑_{j=1}^8 Aⱼ
    W  = ∑_{j=1}^8 j Aⱼ.

The calculator uses arbitrary-precision integers and checks exact
division and nonnegativity. The entire seventh coefficient column is
zero. For positive examples see [results.txt](results.txt). C₇ supplies
zero, C₁₂ supplies one through three, C₁₃ supplies four and five, C₁₈
supplies six and C₃₂ supplies eight.

## Derivation by inversion on triple partitions

We use the exhaustive 469 pattern representatives from
[#8185](https://github.com/isogeny-labs/crypto/pull/8185), reproduced in
[patterns.tsv](patterns.tsv). Orient the distinguished pair by increasing
rank. After the tab come the ranks and the two complete triple lists,
with words written in letter indices. The prefix fields give the ID,
relation rank, valid partition count, maximum, universal group and
torsion-free flag. The generator checks the valid count and maximum
against each row.

For a fixed representative translate letter 6 to zero. Regard the other
six letters as generators of Z⁶. Drop coordinate 6 from every triple
row. Start with the lattice of differences within each distinguished
list. For a current lattice L, partition the 84 rows by equality modulo
L. Recursively merge each pair of different classes by adjoining the
difference of their representatives. Equal or opposite differences in
the quotient give identical children. Each step reduces the class count,
and the partition determines L because its internal differences contain
all the generators and belong to L.

Every assignment satisfying the starting equalities induces a visited
partition. Adjoin the triple equalities of that assignment one at a
time. All intermediate relations still hold for that assignment and
the final partition matches it exactly. Moreover containment between
visited lattices is exactly reachability by these merges, by the same
argument with the larger lattice as target.

**Keep invalid partitions in the inversion.** Some merges collapse
letters or add a row to a distinguished fiber. Such maps are counted
by the unrestricted homomorphism count, so their contributions must
cancel. For a visited lattice K set fⱼ(K) to one if letters remain
distinct, the two lists are still complete and the resulting partition
has exactly j gaps. Set it to zero otherwise. To count gaps compare
all pairs of classes of equal profile. Each rank is one plus the rank
of its within-class differences, since the rows have mass three and
deleting one coordinate is injective on mass-zero differences.

In increasing inclusion order compute

    wⱼ(K) = fⱼ(K) − ∑_{L strictly contained in K} wⱼ(L).

The sum is over visited lattices, once per lattice regardless of how
many merge paths lead to K. A map inducing K contributes once to
M(Z⁶/L) for each visited L contained in K and to no others. Thus
weighting those homomorphism counts by wⱼ(L) counts the map exactly
fⱼ(K) times. This holds even if the map's actual kernel contains
relations that are not triple differences.

[generate.cpp](generate.cpp) stores canonical triangular lattice bases
with positive pivots and reduced entries above pivots. It computes the
cyclic factors of Z⁶/L from successive gcds of minors and the free rank
from the number of missing pivots. Reverse DFS finishing order places
each lattice before its strict descendants. A per-source mark prevents
duplicate subtractions. The 469 searches visit 24,633 lattices in total,
7,236 valid, counting repeats across representatives.

For each representative with simultaneous letter stabilizer of size s,
add (5040/s) wⱼ(L) to the coefficient for its quotient type. The orbit
has 7!/s labeled patterns. Restoring the translated letter gives n
choices and shifts the targets by three times the translation. Every
alphabet with j gaps now occurs 7! j times, once per labeling and
distinguished pair. This proves the formula without any freeness
assumption on translations of the alphabet.

## Exactly five gaps

Column five has only two nonzero entries, −25200 at 1 and 25200 at
C₁₃. Thus A₅ = n(H(13)−1). Every such alphabet is uniquely

    c + {0, a, 2a, 3a, 4a, 6a, 10a},    ord(a) = 13.

Indeed [direct.cpp](direct.cpp) checks five gaps for the displayed
indices modulo 13 and a trivial stabilizer under affine maps of C₁₃.
Embedding preserves and reflects all sum equalities. The differences
recover the order-13 subgroup, so any duplicate representation would
give an affine stabilizer there. These distinct choices exhaust A₅.

## Independent count for eight gaps

By #8185 the eight-gap sets are exactly

    c + (K ∪ {b, b+2a, 3b}),    K = ⟨a⟩,    ord(a) = 4,

where the order m of b modulo K is eight or at least ten. Their lower
targets form a coset of K, so target differences determine K. The full
letter coset determines c modulo K. For each of its four choices of
origin and either generator a, exactly one of the two letters of the
doubleton coset can serve as the translated b. Their triples differ by
2a. Existence persists under changing the origin by h in K because
the required correction to the triple is 2h, either zero or 2a, achieved
by toggling the candidate by 2a. Hence each alphabet has exactly eight
parameter triples (c,a,b).

Let E = H(4)−H(2). Count ordered (a,b) with a of order four and
kb in K by S(k). Compute

    S(k) = 4 E H(k)                                       for odd k
    S(k) = E H(k) + H(2)(H(2k)−H(k)) + 2(H(4k)−H(2k))    for even k
    R(k) = S(k) − ∑_{d|k, d<k} R(d)
    A₈   = n (n E − ∑_{k in {1,2,3,4,5,6,7,9}} R(k)) / 8.

For each a every member of K lying in kG has H(k) preimages. Odd k
permutes K. For even k the zero member contributes E H(k), while
the two generators contribute twice the number of b with kb of order
four. For the remaining member 2a, count b with kb of order two.
Every such kb lies in 2G and has H(2) halves, all of order four.
These are exactly the even terms. Divisor subtraction recovers the
exact relative order counts R(k). The calculator cross-checks this
formula against the coefficient sum on every input.

## Verification and scope

Run `sh replay.sh` with GCC supporting C++17, 128-bit integers, undefined
behavior sanitization and GMP. It regenerates the coefficient table,
compares the calculator output with the stored results and independently
recomputes every bin and W on [42 groups](groups.txt), including all
groups through order 24.

The direct check has no pattern or coefficient input. It enumerates
seven-element subsets containing zero, groups triples by actual sum,
packs profiles in base 128 and uses fraction-free integer elimination
with gcd reduction. Distinct equal-mass nonzero rows are pairwise
independent, so profiles of size below three cannot yield gaps. Marking
one of seven letters and translating it to zero gives the multiplier
n/7 separately in each bin. The finite census tests the formulas on
those groups. The all-group proof depends on the catalog from #8185.
