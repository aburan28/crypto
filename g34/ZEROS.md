# When only the correct zeros have to survive

Let A be a nonempty proper support of partial sums, B the opposite shifts, and let Z(u,y)=1{u−y in A}. The [translation theorem](RANK.md) applied to this binary indicator gives a lower bound R on its base-field rank. The rank stays the same over any extension by the minor criterion. Consider a separate matrix T over F_{p^e} of separated rank D, with **completely arbitrary** entries subject to

    T(u,y)=0   exactly when   Z(u,y)=1.

No restriction to translates is imposed on the nonzero values in T. They may even be chosen after inspecting the entire zero matrix. What follows gives two tradeoffs for their variation.

## Bounded number of values per row

If every row has at most s distinct nonzero values then

    binom(D+s,s) ≥ rank Z ≥ R.

Indeed, for the set V_u of nonzero values in row u the polynomial ∏_{a in V_u}(1−z/a) evaluates to the required bit at every entry of that row. This works for all-zero rows as well. Write T as an inner product of D row and column features. Each polynomial of degree at most s in that inner product expands into row-dependent coefficients times the same collection of column monomials of degree ≤s. There are binom(D+s,s) monomials. Zero multinomial coefficients in small characteristic can only decrease the rank. By transposition the bound also holds for a per-column limit. For constant s it still forces a positive power of r on the specified families. It does not require executing the interpolation to prove the bound.

For example, on the general large-order family, the necessary inequality s log₂(e₀(D+s)/s)≥b/8−O(log b), with e₀ the base of natural logarithms, precludes D=N^O(1) and s=o(ℓ) in the optimizing range. The elementary proof alone gives b/18 in place of b/8 when d is odd. This is a statement about the number of values, independent of the degree producing each one.

## Varying row and column normalizations

Suppose instead there are s everywhere nonzero rank-one arrays g_i(u)h_i(y) such that each nonzero entry of T agrees with some one of them. The choice can vary independently at every cell. Use

    Z = ∏_{i=1}^s (1 − T / (g_i h_i))

entry by entry. For each j, the j-th entrywise power of T has rank at most binom(D+j−1,j) by the homogeneous expansion. Each product of inverses is rank one. Therefore for D≥1

    R ≤ Σ_{j=0}^s binom(s,j) binom(D+j−1,j).

This handles large sets of point-dependent values with a bounded number of separable normalizations. It is not a bound for arbitrary nonseparable denominators.

## Escape

Take a singleton support at the identity and any injective field labels on the points in a sufficiently large extension. The score label(u)−label(y) has rank at most two, but its zero indicator on n shifts has rank n. The labels may be the two-coordinate quadratic keys in [the product construction](PRODUCT.md). Interpolation can cost too much to transfer a rank bound when many values occur. This example changes the support size and demonstrates the logical limit of the inference. It supplies no small score for a typical multilist support. [The small tests](rank34.py) enumerate arbitrary nonzero fillings over F₃ and check an explicit rank-two escape.
