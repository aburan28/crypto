# Joint APS verification with one shared point

The verifier has two predicate vertices and one shared point word. No individual block point appears on a wire. Its direct version uses B+b+1 wires. A symmetry reduces this to **B+b−1** for power-of-two blocks. At B=b=256 that is 511 wires, with maximum degree 384. The [cost analysis](COST.md) explains why this does not establish an asymptotic speedup over square-root search.

See the [implementation](verifier.py), [test criteria](TESTS.md) and [previous design](../cycle2/G7.md). Let b=ceil(log₂ p) and B be the number of index and sign bits. Consider short Weierstrass curves in characteristic greater than three, with odd prime subgroup order r comparable to p.

## 1. Eliminate the individual block interfaces

Use independent uniform labelled seeds U_i,V_i as in the [short seed calculation](../G6-seeds.md). Choose one j_i in [0,n_i) per block with sign ε_i, first sign positive. Put σ_i=1 for a negative sign, zero otherwise. Set x_i=j_i for positive signs and x_i=n_i−1−j_i for negative signs. Then

    ε_i (U_i + [j_i]V_i) = U_i + [x_i]V_i + [σ_i](−2U_i − [n_i−1]V_i).

For negative signs the two multiples of n_i−1 cancel. This is a bijection of signed index words. No predicate has to multiply a sign by all the index bits of that block.

Precompute C=Σ U_i, a weight [2^t]V_i per index bit and a weight −2U_i−[n_i−1]V_i per sign except the first. Write the B normalized bits as z_j and the weights as W_j. We need only check the ranges and

    C + Σ z_j W_j = O.

This takes O(B+m) preprocessing additions and doublings for m blocks after seed generation. Independence of weights is unnecessary. For power-of-two n_i every word is legal. For padded shapes the implementation adds a range check on each reconstructed integer. A binary circuit can stream a comparison with a public constant in O(B) total extra wires including bit copies. Exact wire counts below assume rectangular layouts.

## 2. One connected witness

Split the individual bit positions into L and R. Alternating positions balance the two sides and split every block with at least two normalized bits between them. A one-bit choice cannot itself be split. Decode the original signed addresses only after extraction.

    A = C + Σ_{j in L} z_j W_j
    D =   − Σ_{j in R} z_j W_j

The two predicates accept a common word when it equals enc(A) and enc(D), respectively. Put enc(P)=2x(P)+(y(P) mod 2), enc(O)=2p. This needs b+1 bits. Opposite nonzero y values have opposite parity, and the infinity code cannot occur at a finite point. Each side computes its point locally. Invalid point words are automatically rejected.

For each legal address exactly one shared word survives if A=D and none otherwise. Join corresponding ports directly, and connect each free address bit to a unary accepting vertex. Pinning successive bits to zero whenever the remaining count is positive extracts a row in at most B+1 counts. This is a single sum check without inter-block addition gates.

## 3. Remove an orientation bit safely

Simply testing x(A)=x(D) admits A=−D. The [negative control](test_joint.txt) detects 400 extra rows in the 625-seed (2,2) panel. There is an exact alternative for rectangular binary layouts.

Require a nonempty right side. Let T be the sum of all right weights with the minus sign included. Compute M=[2⁻¹ mod r]T and subtract M from both sides. Call the results A′ and D′. Complementing every right bit sends D to T−D, hence D′ to −D′. Exactly one right word in each complementary pair has top bit zero. Fix it to zero and remove that bit.

Compare x(A′) and x(D′), using p as the infinity tag, in b bits. A tag match implies A′=D′ or A′=−D′. In the second case complement all right bits to obtain the original true row. If both points are infinity both addresses are valid. No finite nonidentity point of the odd-order subgroup equals its own negative. Conversely every true row has a matching representative. **The contraction counts representatives.** It preserves existence. The implementation returns both rows in the exceptional case and rejects padded shapes in this mode.

At B=b=256 there are 128 left input bits, 127 right input bits and 256 shared edges after this transformation. The extra preprocessing is O(B+b) group operations.

## 4. Success and cold cost

For B=ceil(log₂ r), divide B into at least two widths w_i, each ≥2 when B permits. Use n_1=2^w_1 and n_i=2^(w_i−1) thereafter. The signed-row moments of G6.1 apply by bijection. Writing N for the number of legal rows, point success is at least (N/r)/(1+N/r−1/r). The centered network has the same nonemptiness event. Select a representative and decode a true row using points alone. Conditional on the points the denominator labels remain independent uniforms. A seed coefficient of the row is one, so denominator failure has probability 1/r. Check the group equation, combine labels as in [G1](../G1.md), and restart if necessary. Expected attempts are bounded at N≍r.

Generate seeds in O(mb) group operations. Store O(B+m) group records. Each local predicate costs O(B) group operations on a supplied assignment. Description size is O((B+m)b) bits without dense tables. Counts never exceed 2^B, so B+1 bits suffice, or use E+1 bits for E edges. The graph is already bipartite with its unary leaves. See [COST.md](COST.md) for degree, memory and time limitations.

## 5. Validation

Run `exp compute -- bash replay.sh` in this directory. All four Python programs use the standard library and the prior toy curve arithmetic. The ecdb API returned HTTP 503. Fixtures are synthetic or from the previous public panel. The code checks nonsingularity, field primality, curve cardinality and generator cycles directly.

- [test_joint.py](test_joint.py) compares with independent signed enumeration across all seeds on five shapes. It checks all 240,000 address and shared-word combinations on two panels, invalid words, every ternary pin pattern there and all 64 cuts of a separate six-bit layout. [Output](test_joint.txt)
- [audit.py](audit.py) checks 20,000 centered Boolean port assignments, 21,875 small seed/split cases and 54 held-out cases at p=3329. On the small cases it recovers all 114,000 original rows, including 45,600 sign reversals and 11,400 two-answer infinity cases. The held-out panel deliberately includes zero and repeated seeds. [Output](audit.txt)
- [fingerprint.py](fingerprint.py) exhausts all maps to one, two and four tags on the order-five group, testing the conditional variance formula. [Output](fingerprint.txt)
- [costs.py](costs.py) checks the integer optimizer against independent enumeration at 36 small size pairs. [Output](costs.txt)

These tests verify the topology, tiny contractions and algebra. No large-scale recursive contraction was run.
