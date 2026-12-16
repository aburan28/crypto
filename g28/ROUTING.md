# How far must the bit edges go?

Use [the cut lemma](CUTS.md) under condition (3), with truncation length polynomial in b. A pin means a visible bit of an affine image, even if the circuit subsequently forgets that bit. The number E counts actual Boolean edges. Distances below quantify which endpoints can interact. No cost per unit length is assumed by the contraction theorem. These are tradeoffs, so the distinction matters.

## Hierarchical grouping

Place the vertices anywhere in a rooted tree with branching at most f≥2, visible pins in leaves at the same depth, and at most B visible bits per leaf, 1≤B≤D/2. Multiple processors may occupy a position. Leaf contents, order, fanout, internal predicates and hidden bits are unrestricted, subject to the stated placement of pins. In particular a leaf can mix bits from every input position of the curve sum. Wires may go directly between arbitrary processors. Write d_e for the tree distance of the endpoints, and let

    h = 1 + floor(log_f(D/(2B))).

For each j=0,…,h−1 use the partition into subtrees of height j above the leaf level and a single pinless exterior cell. Each subtree contains at most B f^j≤D/2 pins. These levels exist since the whole tree carries l>D/2 pins. Each partition needs at least b/3 crossing edges by (2) of [the cut lemma](CUTS.md). If a wire crosses, its tree path includes a link at the corresponding depth. Distinct levels require distinct links. Consequently

    Σ_e min(h,d_e) ≥ h b/3.                                        (4)

This remains true after arbitrary relabeling of bits and adaptive grouping based on the entire target and truth table. Even if u wires are granted arbitrary reach, the others must contribute at least h(b/3−u). A fixed small set of long links is insufficient.

For instance with B≤b^0.95, fixed f and average capped distance λ, one must have E λ=Ω(b log b). With the contraction degree bound, a leaf holding at most a constant number of input processors of degree ≤ceil(s^0.9) fits this B whenever s=O(b polylog b). For m of order (log b)^(1/4), E=o(mb) would require λ=ω((log b)^(3/4)). Even allowing λ=O(log b/m) and o(b) unrestricted bypass wires on top of that budget for the other edges forces E=Ω(mb). A constant-distance hierarchy requires Ω(b log b) bit edges. This applies to networks with cycles, messages in both directions and arbitrary nonlinear processing within and between mixed groups. It is stronger than counting the points at intermediate additions.

## Ordered stages and grids

Place processors at integer sites in d dimensions, fixed d≥1, with ≤B visible bits at each site. Allow any number of hidden vertices at each site. Write L_e for Manhattan endpoint distance and put

    w = floor((D/(2B))^(1/d)) ≥ 1.

Partition into cubes of side w with a uniform random origin modulo w in each coordinate. Each has ≤D/2 pins, so every shift has at least b/3 crossing wires. A wire crosses with probability at most min(1,L_e/w), by taking a union over coordinates. Hence

    Σ_e min(w,L_e) ≥ w b/3.                                        (5)

For one-dimensional stages with O(s^0.9) incoming visible bits per stage, E=O(s) and bounded mean jump, (5) gives s=Ω(b^(20/19)). In d dimensions the corresponding lower bound is Ω(b^((d+1)/(d+0.9))). If B>D/2 or w is bounded due to the processor degree ceiling, the resulting s=Ω(b^(10/9)) already suffices for these lower bounds. This implication uses the **upper** bound B≤C s^0.9. When B itself is very small, (5) can require more routing. A grid may have arbitrary crossings and nonplanar internal computation.

## Constructive comparison and escape

Use [the exact G27 verifier](COSTS.md) with O(mb) edges. Place at most B=ceil(√b) visible pins per leaf in a balanced binary tree of depth ceil(log₂ ceil(l/B)), and put the internal graph at the root. No processor sees the whole address. Each charged input edge can simply jump directly to its recipient, using O(l) long edges. This is an explicit exact unrestricted construction with total capped stretch O(b log b), attaining (4) in order for this quantity. Nothing requires hidden processing to occur at the leaves. The cost for the nonlocal placement is still O(mb) actual edges. Even when internal wiring must be distributed locally with bounded processor count per site a separate layout analysis would be needed.

If direct jumps are forbidden, subdivide every such input route by binary equality carriers along its path. There is no congestion restriction at a site. Subdivide all remaining edges once if needed for bipartiteness. The degree stays within the same asymptotic bound. There are O(mb+l log b)=O(b log b) edges for m=O(log b) and l=O(b). Thus **Θ(b log b) is tight for this local hierarchy**. For the grid place the pins into a near-cube of side ceil((l/B)^(1/d)), processors at one corner and route by unit steps. This uses O(mb+l(d ceil((l/B)^(1/d)))) edges. For fixed d, B=ceil(√b) and m polylogarithmic this matches (5) in order. These constructions use the ordinary point verifier, no advice table of accepted tuples, and only polynomially many new equality vertices.

The unrestricted construction escapes the routing obstruction while retaining the old exponent. Arbitrary nonlocal Boolean tensor networks can have equally good or better routing. No lower bound of Ω(mb) for those networks follows. Similarly, an algorithm may merge a fresh isolation query into the computation from the beginning. Such a network may accept only one word, outside (3). The [sampling analysis](SEARCH.md) specifies the remaining implications.
