# A missing direction in the loop tests

In the notation of [#8308](https://github.com/isogeny-labs/crypto/pull/8308),
the matrix U of loop products must equal ddᵀ. In particular it must be
positive semidefinite. The previous adaptive test selected a positive
circle vector a and probed U along

    e_i − a (e_iᵀUa)/(aᵀUa).

There is a limitation even if every two-coordinate minor is tested.
Let 1 be the seven-vector of ones and put

    v = (1,1,−1,−1,0,0,0),    U = 11ᵀ + I − vvᵀ/3.

This entrywise nonnegative matrix has all two-coordinate principal
minors nonnegative. The restrictions to vectors constant on the
heavy and light blocks are positive definite since v is orthogonal
to those vectors. For a=1 the projected coordinates are e_i−1/7
(where the second term denotes the constant vector). Their energies
are 6/7−v_i²/3, all positive. Yet vᵀUv=−4/3. The exact GMP check in
audit.cpp reconstructs the projections and checks every pair.
A positive scaling preserves these signs.

This is an obstruction to those particular tests of positivity.
It is not a feasible law or a claim that every earlier choice of a
misses the violation. It suggests looking at general signed directions
in the evolving matrix instead of adding more rounds of coordinate tests.
