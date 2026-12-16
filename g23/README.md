# G23 · Two or three target tags on a prescribed code

**A sublinear list suffices without a random permutation of point codes.** For fixed m≥3, prime group order r and b=ceil(log₂ r), the sufficient expected size proved here is

    L ≥ r^(2/m) b⁶

with the first power of two K≥b⁶ buckets and one independent affine test per bucket. The result holds with high probability for any balanced prescribed assignment as specified in [the theorem](THEOREM.md), including ordinary compressed prime-field coordinates with r comparable to p. It gives exactly one independent projected relation over F_r from two distinct nonzero tags with variable totals, or three with one fixed nonzero total. A logarithmic number of layers, with mixed-layer rows and a prehash in the general cubic case, gives full column rank. These are local mathematical arguments pending independent review.

**The sharp size and a faster acquisition algorithm remain open.** The [G22 result](../g22/README.md) for uniform assignments used order S=(r/F)^(1/(m−1)) at fixed m. Our exponent 2/m exceeds 1/(m−1) by (m−2)/(m(m−1)). The expected volume of a complete enumeration at the sufficient one-layer size is Θ_m(r b^(6m)) for uniform targets. Reducing the number of tags does little by itself to control this expense. The [original APS question](../G1.md) asks for one relation with known labels. In the model here an individual decomposition leaves unknown column labels. A single useful projection can combine many rows, and finding one still has a cost.

[Parent and falsifiers](TESTS.md) · [Exact statement and projection](THEOREM.md) · [Signed graph](GRAPH.md) · [Cut proof](CUTS.md) · [Sampling proof](SAMPLING.md) · [Costs and sources](COSTS.md) · [Replay](replay.sh)

## Why the proof changes

A representation by m−1 retained points assigns a candidate label to an arbitrary group input. For a weighted sum of m inputs, place their representations around a graph of observed equations. Signed cancellation makes a successful filling enforce the proposed sum on labels. Enough fillings force an approximate additive equation on the ambient group, which forces exact evaluations on the tags. The number of independent evaluations determines how many dependencies survive projection, even if some columns never occur.

The key probabilistic requirement is now a second moment for graph completions. Inside a single completion all buckets are different. Between two completions, each bucket sees at most two distinct points. This uses precisely the two-input law of an affine permutation. The graph has O_m(b²) edges and a polynomial seed suffices. The graph is used only in the proof. For consecutive weights or increasing chains, the actual predicate has O_m(mb) Boolean edges at fixed m under the [arithmetic and contraction assumptions](COSTS.md).

The earlier [endpoint-validation proof](../g22/VALIDATION.md) needed an exponential avoidance estimate after choosing sampled certificate points. This argument bypasses that requirement. It uses neither independent incidence rows nor a free permutation of the list. [Conlon and Gowers](https://arxiv.org/abs/1603.01734) study extension of Freiman homomorphisms from sparse random sets. Here the equations are selected weighted sum slices under a prescribed coding law. The extension and sampling estimates are derived in this notebook.

## Audit of the main inference

1. **Signs and consistency.** The two ends of every edge get opposite nonzero scaled coefficients. Deleting a star with the wrong sign or interchanging the two demands changes the compatibility equation. The signed proof works even when the two tags coincide. If vertex rows coincide as formal equations they can be used again in a linear identity.
2. **Cuts.** The random matchings are on the star indices. After deleting one star the leaves with open ports have degree m−1. Small cuts must pay for these degree deficits. The local tree estimate controls the case in which the largest component has small boundary. Applying an m-edge-connectivity bound directly would fail for cubic boundary leaves.
3. **Raw versus chosen representations.** A two-edge cut can correlate the edge values conditional on the boundary. The uniform raw boundary removes this dependence for each such pair before any exclusions. Choosing representations from the retained pool biases their distribution. The bounded selection weights and entire unused buckets in [the transfer argument](SAMPLING.md) handle this bias. Neither the retained counts nor the chosen representations are conditioned away as if they revealed no information.
4. **Extending all labels at once.** The successful tests depend on the input points, list and auxiliary choices. They are valid linear identities for every compatible labeling, which avoids a union bound over field-valued functions. The approximation is in the fraction of inputs. The surviving evaluations and ranks are exact.
5. **Masking and quantifiers.** For m=3 a balanced partition can block a particular masked input. Averaging over the input suffices for the o(L) invisible dimension bound. The full-rank proof needs a uniform bound for every fixed input and uses fresh prehashes in this case. Its last step uses rows crossing layers. The merged theorem does not give full rank for a single prescribed layer.
6. **Limits of the construction.** Each internal variable of one graph appears twice. With B=m(m−1) open ports and E internal variables, the first-moment cost per fixed graph is controlled by L^E/r^(V−1), at most r^(2−m) at L=r^(2/m). This identifies a limitation of that family of tests with fresh distinct buckets. It does not rule out a global argument near S. The proof is asymptotic for fixed m and gives no explicit finite onset or guaranteed improvement to the published bit cost.

## Checks and replay

Run `exp compute -- bash g23/replay.sh` in the repository root with Python and NumPy. It compares six fresh outputs byte for byte against the saved ones. The calculations concern public incidence, membership and rank. No private instance is used.

* [Graphs](graph23.py) · [results](graph23.txt). Filter all 64 two-star covers. Eight pass the finite connectivity screens. For one of these, all 32,768 edge deletions give a worst exponent 11/15. Check every deletion of up to three edges in a separate 52-vertex simple example. The finite covers illustrate the counting method. The growing-graph existence argument is separate.
* [Flow equations](flow23.py) · [results](flow23.txt). Check all 288 nonzero test-weight schedules over orders 3, 5 and 7 with the specified base weights, then every deletion of up to four edges on the small graph over order seven. Direct elimination over order five gives 625 assignments for compatible demands and zero after a one-unit change. This tests the graph algebra, including weights outside the residual sampling conditions.
* [Second moments](moments23.py) · [results](moments23.txt). Exact aggregation of affine seed populations on a separate four-vertex graph gives 88 and 33 admissible assignments in two layouts. One layout contains a three-point bucket. The first two moments from all 2,048 possible retention masks agree with direct pair counts, including matches across different edge positions. The full fiber formula is checked on all nonempty edge restrictions.
* [Linear images and scale audit](audit23.py) · [results](audit23.txt). Direct elimination on the simultaneous homogeneous port and edge equations at m=3,4,5 finds 6,0,0 correlated internal pairs when the boundary is fixed. Upon freeing the representations with inputs fixed, all 3,225, 32,574 and 194,810 tested internal-internal or internal-boundary pairs respectively have independent images. These are small deterministic graphs. The size proxies use no curve data. In particular at m=8 and b=256 even the first large-j term of the geometric upper estimate exceeds one, so that estimate gives no useful finite probability there.
* [Layer audit](mask23.py) · [results](mask23.txt). On order seven enumerate all 16,384 pairs of subsets per weight family. A direct row-span test checks a sufficient masked condition using outside-bucket rows plus an anchor at the queried point. All 5,130 mixed-total and 5,562 fixed-total cases covering the group this way have full merged rank. In 550 and 613 of those cases, respectively, including mixed-layer rows strictly improves rank. A balanced inverse-pair assignment at order 101 blocks every masked representation for one equal-weight input. Four out of the 10,100 affine prehashes leave this count zero. This example concerns one input, not the entire projection.

## Matched public toy measurements

[Program](panel23.py) · [All builds](panel23.txt). The ecdb metadata request returned HTTP 503, including on retry. The [local public fixture](../cycle2/network.py) enumerates all curve points and verifies nonsingularity, prime field and group orders, and the generator cycle. Two prior curves receive fresh seeds. Two new fixtures use the deterministic [held-out rule](TESTS.md), yielding (p,a,b_curve,r)=(2617,5,11,2579) and (2833,5,12,2777). In all four cases the trace is nonzero modulo p. The panel uses K=256, P=8209, seed 2300000+p and twelve builds per curve. The rate numbers 1,4,9 in the saved file mean nominal x/L of 1/4, 1 and 9/4.

In each build matched layouts use identical accepted code words, colors and tags. The interval assignment puts consecutive group indices in a bucket. The paired assignment packs additive inverses together. The shuffle is one permutation kept fixed across builds. These artificial layouts are diagnostics only. Every admitted sum is checked with actual curve additions and the ranks are reduced modulo the group order. A separate scalar computation checks the first low-rate build for every layout and family. The program uses an enumerated public cycle for a quadratic pair scan per tag and type and stores dense incidence rows. Its measured counts do not price a general algorithm.

Each entry below gives **projections / full column ranks** in twelve builds at nominal x/L=1. Two tags use (1,2,3) and (1,2,4). Three tags use (1,2,3) only.

| p | tags | compressed | interval | paired | shuffle |
|---|---:|---:|---:|---:|---:|
| 3329 | 2 | 11 / 9 | 12 / 9 | 11 / 10 | 11 / 11 |
| 3329 | 3 | 12 / 12 | 12 / 12 | 12 / 12 | 12 / 12 |
| 2017 | 2 | 11 / 10 | 11 / 11 | 11 / 8 | 11 / 6 |
| 2017 | 3 | 12 / 11 | 12 / 11 | 12 / 12 | 12 / 11 |
| 2617 | 2 | 11 / 8 | 12 / 10 | 11 / 9 | 11 / 10 |
| 2617 | 3 | 12 / 12 | 12 / 11 | 12 / 12 | 12 / 12 |
| 2833 | 2 | 10 / 6 | 11 / 8 | 10 / 6 | 10 / 7 |
| 2833 | 3 | 12 / 12 | 12 / 11 | 12 / 11 | 12 / 12 |

At that rate the two-tag compressed samples represent only 35–39% of ambient inputs through the base pair on average. Some of these samples already have a projection. This is a reason to investigate other arguments at lower density. The finite rates lie far below the proved sufficient size and cannot establish its sharpness.

## Ranked successors

1. **G24 will study the size of a smallest useful dependency and the effect of pooling many possible supports.** For a minimal dependency on d rows, every occupied column occurs at least twice and the rank is d−1. Test how far the graph exponent survives after summing over arbitrary patterns, shared buckets and tag choices. Seek a global proof or an explicit counterexample below r^(2/m), ideally near S. The central issue is that a seed may be queried at many points of one bucket across different rows. This route directly tests whether the proof's restriction to a single filling creates the gap.
2. **Choose and certify a small set of informative rows without enumerating a dense slice.** At the existing sufficient size, study exact projection under algebraic or randomized row selection. Price the access needed to find a new independent row and certify stopping. Even a proof of short certificate existence leaves this access cost open. This direction addresses output volume independently of how large the list must be.

The first direction takes priority because the interval between S and r^(2/m) already changes the witness volume by a power of r. Both directions must distinguish the known-label APS question from the unknown-column projection model.
