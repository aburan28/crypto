# Large classes after #8223

For each A the outside points in a projected class C lie in
a rank-three P containing A, with C precisely the pool points
in P outside A. Let α be their mass. For fixed P the possible
A are pairwise intersecting projective lines. For fixed A,
different P have disjoint classes. Start from an upper bound
on independent-label mass so the pair-selected subtractions
of #8220 and #8221 only decrease the bound. A factorization
requires keeping their exact masks.

If the maximum line mass in C is <α/100, each y in C has
≥0.99 α of C outside any specified line through y. Repeated
pairs of distinct points y,z determine L and every P through L
has its remaining points disjoint from all other such P.
For fixed L, therefore, at most O(1/α) diffuse planes of this
scale occur. In the concentrated case assign a rich line L
and separate pairs on L from those with an endpoint outside L.
The latter determine P given L and the outside point.

Try weighting the diffuse multiplicity bound by the mass of
planes A in P. A pair of distinct such A determines P, and
the two labels already lose a rank. This gives an expected
sum of squared plane masses O(log b/b) after subtracting
diagonals. Explore localized versions restricted to P through
one L, and the analogous bound for point mass via triples
on rich lines. Compare against RW §3's heavy completion test.
