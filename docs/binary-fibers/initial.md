# Arbitrary binary fiber weights

For a plane projection there are four per-site masses. Order them
A ≥ B ≥ C ≥ D, with ties allowed. The affine group of the binary
plane acts as all 24 permutations. Normalize A to one and label
B,C,D by 10,01,11. Write b=B/A, c=C/A, d=D/A.

If d≤bc then the weights 1,b,c,bc w² with 0<w≤1 are covered by
two markers and one scalar. Multiply the stationarity equations on
the last fiber by w. The interpolation correction for the left
side uses the size of that fiber times bc times the variance bound,
with the extra cubic allowance when multiplying by w.

If d≥bc then the weights come from three markers on the forms
x,y,x+y with odds sqrt(bd/c), sqrt(cd/b), sqrt(bc/d), all ≤1.
Their product weights at 10,01,11 are b,c,d. Parity makes the
mixed coefficients separately affine. The constant term one avoids
a singular corner. This gives two charts per ordering, with symmetry
reduction available via permutations preserving the closure.
