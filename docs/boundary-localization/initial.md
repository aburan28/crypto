# Scaling the mass equations

[The preceding cover](https://github.com/isogeny-labs/crypto/pull/8315)
used two separate searches for two budget levels. We can ask for
a stronger exclusion outside a box and a weaker one inside while
keeping all cost inequalities unchanged.

Suppose a law passes at L. Multiply its costs by H/L for H>L.
Every nonconstant slot in the mass equations scales by this factor,
including the loop products and square roots of cost products. The
row and label inequalities now have budget H. In the circle bound
each row sum of squared costs divided by the squared budget is
unchanged. The numerator scales by H/L, so the circle passes at H.

The scaled costs need not come from a law. We only need them in
the necessary inequalities. With the constant slot equal to H/L
instead of one the mass equations still hold, since both sides
scale together. Thus a corner certificate at H can also test L by
rescaling its constant, without changing any other coefficients.

A single common list of inequalities can now be passed down the
tree, even across the change of budget. Its usefulness is decided
by the search prices. Validity follows from the inequalities
themselves, including when an ancestor supplied the direction.
