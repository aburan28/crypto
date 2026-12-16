# What if the two partial tables really are independent random sets?

This comparison allows arbitrary computation and interaction at each side. Its random inputs are different from the G32 partial sums. It illustrates why sending the actual seeds is a powerful escape.

Use a public bipartite graph on two copies of a group of order r. Let the left occupancy bits X_i be independent Bernoulli(p₀), the right bits Y_j independent Bernoulli(q₀), all independent, with 0<p₀,q₀≤1/2. To avoid confusion with field sizes put p=p₀ and q=q₀ in this note only. For K distinct public residuals u allow every edge (i,j) with i+j=u. More generally use any graph of maximum degree K. Fix the public data and coins independently of the tables.

Two parties with arbitrary local processing may communicate adaptively, including building and reusing indices and choosing which residuals to try. Charge all messages from the start, including making final reported edges common. A public coordinator can be simulated from the public transcript. A lookup of another party's data is a request and its answer. Assume sound reports. Any tentative reports can instead be verified with communication charged for that step. Count each edge once. Let H be the number of distinct edges reported, C the expected number of bits for a prefix-free transcript, including termination. Then

    E H ≤ 2 K ln(2) [q I_X + p I_Y] / ((1−p)(1−q))
        ≤ 8 K ln(2) max(p,q) C.

Here I_X and I_Y are sums of individual-cell mutual informations with the transcript in bits, conditional on public coins. Repeated queries and adaptively selected outputs are included.

## Proof

Use the cut-and-paste technique of [Bar-Yossef, Jayram, Kumar and Sivakumar](https://cs.au.dk/~gerth/madalgo/old-madalgo.au.dk/img/SumSchoo2007_Lecture%20slides/Bibliography/p11_Bar_Yossef_JCSS_04.pdf#page=1). Fix an edge. For transcript t let P_ab(t) be its probability given just X_i=a and Y_j=b. Conditional on the public coins it factors as A_a(t)B_b(t). Indeed, for a fixed transcript all restrictions on local inputs and private coins are separate. This remains true after summing over the other independent inputs. A star denotes averaging that index with its prior.

Write h²(P,Q)=Σ_t(√P(t)−√Q(t))². The event of reporting this edge has probability zero under P_00. Under P_11 its probability is at most

    h²(P_11,P_00) = h²(P_10,P_01)
        ≤ 2 h²(P_10,P_00) + 2 h²(P_01,P_00).

The equality follows from the factorization in the cross term. Factoring inside each square gives

    (1−q) h²(P_10,P_00) ≤ h²(P_1*,P_0*).

For the right input the same inequality uses 1−p. The weighted squared distances from √P_1* and √P_0* to √P_** sum with weights p,1−p to at least p(1−p) h²(P_1*,P_0*) by the variance identity. They sum to at most ln(2) times the mutual information of X_i with the transcript because h²≤relative entropy in nats, by −log x≥1−x applied to the square root of the likelihood ratio. Multiply by pq. The resulting edge contribution is at most

    2 ln(2) (q I(X_i;t) + p I(Y_j;t)) / ((1−p)(1−q)).

Sum over edges and average the public coins. The mutual informations for independent inputs sum to at most total transcript entropy by conditional subadditivity. Prefix coding bounds this entropy in bits by expected communication. This proves the display. The proof permits arbitrary nonlinear summaries. One cannot use it when the work begins with an unpriced shared index depending on both tables.

## Scale and comparison

For balanced tables take p=q=√(μ/r) with μ=b⁶, r large. The mean number of matches per shift is μ. Finding even one edge with constant probability among K shifts costs Ω(√(r/μ)/K) bits. Answering a constant fraction of K distinct shifts costs Ω(√(r/μ)) bits, even with all previous messages reusable. This compares the **number of distinct residuals**, so repeated requests for the same shift must be collapsed. For K=r^o(1) even the first bound is r^(1/2−o(1)).

For one shift, scanning the occupied left positions in random order and sending them until the first success costs O(b/q) expected bits including acknowledgement and termination. The chance of no match is (1−pq)^r≤exp(−μ). For all K shifts, send the entire occupied left list, at most O(b(1+rp)) expected bits, and reply with one edge per solvable shift in O(Kb) bits. All are solvable except with probability ≤K exp(−μ). These upper comparisons approach the all-shift bound within polynomial factors for the present parameters. They allow free local access, as does the lower bound. Scanning r cells from scratch adds r local operations if presented as bit vectors. With sorted occupied lists one can build dictionaries and scan all K shifts in O((1+K)(1+r(p+q)) poly(b)) expected bit work and O((1+r(p+q)+K)b) expected bits. These estimates provide no cheap way to construct the lists from affine seeds.

The lower bounds transfer up to constants to independent **uniform fixed-size** sparse sets with sizes s,t growing and ≤r/4. Sample independent Bernoulli tables with parameters 2s/r,2t/r and subsample exactly s,t locally and uniformly when possible. Each shortage probability is at most 2/s or 2/t by variance. Exchange success flags and run the fixed-size protocol only on success. The output edges are still valid for the larger sets. This reduction preserves independence and uniformity conditional on both sides having enough entries.

## Why this cannot settle the actual search

In G32 each half can send all its affine seeds in O(ℓ b) bits. A recipient with unlimited local computation can reconstruct the tables. Even ignoring seeds, a half-sum set is formed from a product of small pools with many additive dependencies. Conditioning just one sum cell can change the posterior law of many others. For the actual construction the individual-cell information sum need not be bounded by transcript entropy. Generating the complete tables explicitly costs about √r up to polynomial factors for an even balanced split, and a full Cartesian join can cost much more. The [adaptive algebraic argument](ADAPTIVE.md) instead uses randomness in the fresh validation inputs and imposes a specific restriction on computation.
