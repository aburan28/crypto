# Scope of the generic-group lower bound

In the random-encoding generic group model, a prime-order discrete logarithm
algorithm with at most `T` group-oracle queries has success probability at
most `(((3T+2)²)/2+1)/q`, where the probability also averages over the
random input and random encoding. This stated version appears in
[Boneh and Shoup, Theorem 16.3](https://crypto.stanford.edu/~dabo/cryptobook/BonehShoup_0_6.pdf#page=709);
the original generic lower-bound result is due to
[Shoup](https://www.shoup.net/papers/dlbounds1.pdf).

Consequently, a uniformly bounded `T=O(q^(1/3))` query budget has success
probability `O(q^(-1/3))` in that model, rather than a constant success
probability as q grows. For the previously certified public toy order
`q=274876981831`, `ceil(q^(1/3))=6502`; substituting `T=6502` in the stated
bound gives `190281033/274876981831 ≈ 0.00069224`. The
[integer check](check_generic_bound.py) verifies this arithmetic. This is an
illustration of a probabilistic generic-model bound, not a statement about
success on either fixed benchmark target.

The theorem does not prohibit a coordinate-specific algorithm: real curve
coordinates and any non-generic information are outside the random-label
model unless an appropriate reduction accounts for them. It also does not
provide a blanket lower bound on isogeny computations or on precomputation
in a different model. For a generic-model comparison, charge preprocessing
and all relevant oracle queries in the specified experiment. The toy result,
the preprint's oracle and any representation-specific lead require their own
analysis; this bound neither validates nor refutes them.
