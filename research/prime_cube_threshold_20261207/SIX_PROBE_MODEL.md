# A charged ideal-probe model for the 3+3 locator

This is an explanatory model, not a theorem about elliptic-curve point sums.
Suppose the group order n is Θ(p), the signed triple table has
`D = Θ(B^3)` distinct entries and Θ(B^3) construction/storage cost, and each
probe independently hits it with probability `s = D/n = Θ(B^3/p)`. Cap each
target query after N=Θ(B³) probes and return at most one relation, then draw
another independent query; assume each hit supplies one new independent row.
All queries, including full misses, are counted.

For a query, `q = 1-(1-s)^N` is the probability of a hit and the expected
number of probes is `q/s`. The expected number of queries for B hits is B/q,
and hence their total expected probes are **B/s = Θ(p/B²)**. This remains true
whether most queries fail or nearly all succeed. Together with the table and
optimistically priced sparse linear algebra, the model cost is

    Θ(B³ + p/B² + B²).

Writing `B=p^β`, the cost exponent is
`max(3β, 1-2β, 2β)`, minimized at β=1/5 with exponent **3/5**. In this model,
therefore, tuning the base near p^(1/5) improves on the p^(1/6) choice, but
does not reach either square-root or cube-root complexity. A practical method
would additionally charge exact rank, arithmetic, memory, batching, hash
collisions and output.

The mechanism has strong caveats. Real probes for a fixed target are not
independent: multiple 3+3 partitions of a single six-term witness are
correlated. The independently verified permutation experiment in this
directory shows such effects matter for constants. Coverage, repeated rows,
nonuniform field-coordinate distributions, and the actual number of unique
triples can all change the model. In particular this is **not** a lower bound
on a coordinate-specific algorithm or a proof of any real cost exponent.
`check_probe_model.py` checks the truncated-geometric identity by exact
rational arithmetic, and prints the fifth-root scales for the three public toy
fields; it does not fit an exponent to their timing data.
