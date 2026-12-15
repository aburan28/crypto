# One polynomial detector and one Fermat power

Use [the supplied ordinary prime-field family](../g34/FAMILY.md). Write E as y²=x³+Ax+B in characteristic p>3. Its full rational group G has odd prime order r comparable to p and r≠p. This includes the unbounded consecutive prime family in [G32](../g32/COSTS.md). Only the curve, order, public points and affine seeds are used. There is no condition here on the order of p modulo r.

## A complete formula

Represent a finite point by (x:y:1), and infinity O by (0:1:0), in ordinary plane projective coordinates. For input triples (X,Y,Z) and (U,V,W) write

    a=XU, b=YV, c=ZW, d=XV+YU, e=XW+ZU, f=YW+ZV,
    t=Ae+3Bc, j=3a+Ac, k=3Be+A(a−Ac).

Return the triple

    (d(b−t)−fk, (b−t)(b+t)+jk, f(b+t)+dj).

This is the factored bidegree-(2,2) formula of [Renes, Costello and Batina, §3](https://joostrenes.nl/publications/complete.pdf#page=7), from the line Y=0 in the [Bosma–Lenstra addition laws](https://www.math.ru.nl/~bosma/pubs/JNT1995.pdf). Substitution into the plane cubic gives the chord sum where both are defined. The cited exceptional-pair criterion for this law is that the difference lies on Y=0, equivalently it is a nonzero two-torsion point. The difference of rational inputs is rational, so odd order excludes all these exceptions. Scaling either triple scales the output by the square of that scale. Doubling, opposite points, equal abscissas and O require no branch. On a curve with rational two-torsion the formula can return the zero triple. [The tests](projective37.py) include such a failure.

Take a binary addition tree on the ℓ slots and the fixed leaf −u. Negation changes the sign of the ordinate. Let Z be the last coordinate of its output. All intermediates represent rational points with nonzero triples at every grid point, so

    Z(I)=0   iff   s(I)=u,             1−Z(I)^(p−1)=1{s(I)=u}.

This is a division-free computation over F_p ending in a single Fermat power. The preceding polynomial uses O(ℓ) arithmetic operations and is homogeneous of degree 2^d in a leaf at depth d. A balanced tree has per-leaf degree O(ℓ) before powering. Even a chain has degree ≤2^ℓ. The projective scale does not have to be canonical. The final indicator is unchanged.

## From the occupied images to a trace

For each masked slot form the monic product of (T−j) over its actual occupied affine images j. These images lie below w=O(N)=o(p) eventually, so they are distinct in F_p. If a tiny fixture has larger images one can first use consecutive indices and retain the image map. Interpolate the three coordinates and the local address contribution on each slot. The polynomial remainder algebra is split and reduced by distinctness. Their tensor product over F_p is the algebra of functions on the ordered grid. Empty slots give zero answers immediately. Use K=F_{p²} for the address and extend coefficients to K[ε]/(ε²).

The trace used here is the sum of diagonal entries of multiplication on the **free module over this last coefficient ring**, in the basis of grid idempotents. It is not the trace after forgetting the dual-number structure. With w(I)=1+ε c(I)=∏(1+ε c_i(I_i)),

    Tr(w (1−Z^(p−1))) = S₀(u)+ε S₁(u).

Thus multiplicities, true zero addresses and all modular cancellations have the [G35 meaning](../g35/ISOLATION.md). The scalar indicator agrees with [G36's reciprocal projector](../g36/HASSE.md) everywhere. Their intermediate powers need not agree.

Equivalently sum the **unmasked** indicator over all but the first axis, accumulating counts and digits for each first entry, then weight by each mask. The [panel program](panel37.py) uses this version and caches repeated residuals. It never needs the lexicographic winner in the trace. The original affine point checks and the later verification are charged in [the ledger](COSTS.md).

## Transposing the final pairing

Given a separable product of slot weights, the trace against any polynomial representative of the indicator is contraction against the slot moment vectors (Σ_j w_i(j) j^k)_k. Each vector can be prepared up to slot size by transposed evaluation or directly in O(N²) field work per slot. On reducing modulo the slot products at each multiplication, the last trace can be pulled back through multiplication by a **known** factor. On value coordinates that is diagonal scaling, and on monomials it is the transpose of reduction after multiplication. For a squaring, the factor is the previous power. Supplying the entire multiplier or functional at every step still requires the corresponding grid representation. The [intermediate tensor result](POWERS.md) examines compressed versions of that step. [Scalar sequences](WINDOWS.md) are a separate option allowing all cancellations before forming a state.
