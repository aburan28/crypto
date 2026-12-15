# Postselection, deletions and raw volume

## Common constraints on the observed graph

Condition on the good shared pools and the good bridge coverage of [the pair proof](PAIRS.md). The remaining validation vertices are independent draws. There are D≤D₀ common variables, namely the shared occurrence labels, both bridge arrays, and the tags. Each selected test row between covered validation vertices can be turned into a homogeneous linear equation on these common variables by substituting the two selected bridge expressions. These row choices depend only on the common data and the physical values of the two vertices. In particular **every** test equation internal to an indicated subset of validation vertices can be reconstructed from those vertices alone. Rows involving uncovered validation vertices can be ignored for this sufficient test.

Suppose deleting a set Z of at most d validation vertices and their incident rows leaves a feasible assignment with wrong tags. Among the reduced equations between covered vertices outside Z take a row basis of size ≤D. Their endpoints form a set W of at most 2D₀ vertices disjoint from Z. All internal reduced equations on W have the same span as all those on the remaining graph, by containment in both directions. Thus their kernel admits a wrong-tag assignment.

## Exposure argument

Union over **index sets** Z,W. For a particular disjoint pair of sets, expose only W after the common data. Form the internal equations. If there is no wrong assignment the event in question is impossible. Otherwise choose one deterministically in their kernel. This is an analysis choice. On the event that W contains a spanning basis outside Z, this assignment passes all remaining reduced equations, including all those involving only vertices outside W∪Z.

Conditional on the exposed values the vertices outside W∪Z have their original law. For the estimate draw fresh independent values to fill the holes W∪Z, leaving the other vertices unchanged. The matching bound now applies to the whole schedule for the chosen fixed assignment. If every test outside the holes passes, a matching of failures can have size at most |W|+|Z|≤3n/2^60<2^−21 n, because each of its edges must touch a hole. This is an event of probability ≤exp(−2^−42 n). The estimate does not require the exposed rows still to span the graph after refilling.

For u=3n/2^60, the number of disjoint choices is bounded by

    Σ_{i≤u} binom(2n,i)2^i ≤ exp(u log(4en/u)) ≤ exp(2^−50 n),

by the usual binomial tail bound, with natural logarithms. Union proves the claimed simultaneous result. The endpoint selection and deletion may be chosen after observing everything. This proof adapts the endpoint exposure principle in [G22](../g22/VALIDATION.md), with the holes now refilled to respect the fixed groups of pairs.

Deleting any d individual rows also preserves g=1. Every such row has at least one validation vertex. Delete one of its validation endpoints per removed row and use the stronger result on the remaining subgraph. If the smaller system already has g=1 then adding back equations preserves this dimension because Y₀ is always feasible. In particular a wrong assignment after any incomplete history of accepted rows must violate more than d original selected rows. This is a simultaneous distributional guarantee. It requires no prior assumption of rank independence.

## Counting the full population

For an endpoint pair with point values x,y count all raw tuples C(T_s−x−y) for the specified slice, including multiplicities. Conditional only on good shared data and the endpoint occupancy pattern, the mean is ≤1.1δ and the second moment ≤2δ by [the shared counts](SPREAD.md). On a test pair add over at most a slices. The square of that sum has expectation ≤2a²δ by Cauchy–Schwarz. Bridge pairs use one slice. The schedule has 2nB+nR distinct unordered endpoint-address pairs, each contributing only once in this calculation.

Two different pairs have zero covariance even if they share an endpoint. Condition on the shared endpoint. The other endpoints are independent uniform and each conditional mean is constant. Hence the total mean is ≤1.1δ(2nB+a nR)≤291n eventually, and its variance is O(nRδ)=O(n). Chebyshev gives total volume ≤400n with failure O(1/n). This bound is established **before** conditioning on bridge coverage. Intersect good events afterwards. It also bounds every physically valid subpopulation, including the full schedule on all bridges that the selected search may skip.

Since d=floor(n/2^60), every wrong labeling disagrees on more than n/2^60 indexed rows out of at most 400n. This gives a constant deletion margin independent of arity. The proof tolerates coincident physical points across different rows via occurrence labels. It does not count a repeated physical equation as just one row when quoting a fraction.
