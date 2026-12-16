# Diffuse triple variance after #8214

For a fixed base and targets take the affine orbit average of
H(x,y) f((1−r)x+ry) over independent uniform x,y. After subtracting
the product of means this equals a sum over nonzero k of
Hhat((r−1)k,−rk) fhat(k). Cauchy in k then Parseval summed over r
gives RMS ≤ N^(−1/2) ||H||₂ ||f||₂, because the frequency pairs
are all different. Removing x=y costs O(1/N) for bounded inputs.
This b^(−2) saving applies even with arbitrary pair function H.

For a smooth proxy in #8213, use discrete differences of the
defect in the three new letters. Terms of order at most two in
labels cancel exactly by affine transitivity. Products of one
pair and a singleton get the Fourier gain. Need to handle products
of overlapping pairs, repeat marks, conditioning on disjoint
planting, and rows using multiple new letters. For disjointness
one can instead average over all letters with mask 1{x outside B}
on each vertex. The centered linear defect contribution depends
on the third difference. When no mixed rows occur, it is the
dimension of primitive triple relations modulo pair relations
minus the common intersection dimension. Track precisely what
survives at RMS b^(−3), including nonlinear corrections.
