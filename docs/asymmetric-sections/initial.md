# Asymmetric refinements after #8225

At a common budget R=b^θ just below b^(3/7), #8225 has
residual support p with E√p ≪ b^(−3/4−θ/4) times logs.
A role with n_i=n can now be trimmed at threshold b^(−1+σ)
on arbitrary rank-four flats using CS §2. The removed mass M
has E M ≪ b^(−σ). For the residual on these types the
singleton category cost is E√(2n M p). Use the normalized
rank estimate with E[M q] in place of E q. Beware dependence
of M and q. A stronger tail for q may be needed, or split on
large M and bound E[q 1_large] using a higher moment.

For a surviving heaviest point, point completions in its role
are bounded by b^(−1+σ) outside pair defects. With the other
point partition at budget b^(3/5−ε), try the CS §3 repeated
witness transfer. Separate meetings force endpoints into the
sum of two planes, giving a product of the two point fiber
bounds. Concurrent meetings suggest using point-selected
incidences. The residual is a signed type table, so one must
justify any change of mask inside an incidence factorization.

If the plane role is heaviest, its trimmed portion can also
be counted directly by its types. The unremoved portion has
small completion at every distinct point pair. Address pair
defects in the residual before using these geometric bounds.

Tail fix. For any event of probability π the rank sampling
bound gives E[1_event M_R] ≤ 3Rπ/s + Cs/b for the greedy
union in #8225. Choose s≈√(Rbπ) when ≥1. In particular
E[1_event q] ≪ √(π/(Rb))+1/(Rb) using s≥1. Apply with
event M>b^(−σ/3), π≪b^(−2σ/3), and use the trivial small-M
bound otherwise. This saves σ/3 in the squared estimate.
