# A three-site spectral threshold

Keep only heavy masses and costs satisfying the heavy identities
and all local and circle bounds at M<2 in #8269. Define L as in
that note, independently of the light masses. Necessity of
ρ(L)≥S follows from the positive light eigenvector.

For sufficiency choose a connected component attaining ρ(L).
Discard the other light vertices and their incident costs.
Every entry on the chosen principal block is unchanged. Replace
the square roots of all remaining light-light costs by S/ρ(L)
times themselves and the cross costs by S/ρ(L) times themselves.
Then the block is scaled by S/ρ(L), all inequalities persist and
the heavy identities remain valid. A positive Perron vector now
gives the light equations exactly. The reconstruction in #8269
handles missing labels by dropping the corresponding unused costs.

A proper component would recover a reduced law with four heavy
sites and one or two light sites. Lift by the common small scale.
The support spans dimension three and passes at a budget strictly
between M and two, contrary to the small-site obstruction of
#8256 and its predecessors. Hence the selected block is full.

Next study certificates of strict positivity of S I−L over the
remaining cost region. For a fixed heavy table split L into the
part linear in light root costs and a Gram matrix from cross
labels. Principal minors, or a positive vector giving a componentwise
upper bound, may avoid a two-dimensional light simplex subdivision.
