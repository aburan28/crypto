# When is an early row dependence usable?

This is a local counting argument, without external review. It bounds independent target **draws** in a specific relation model. It places no lower bound on the cost of a single decomposition or on algorithms outside that model.

## Model and the correct rank

Work in a cyclic group of odd prime order r. In the prime-field application r is comparable to p. Each of m≥2 slots has n formal columns, each standing for a point of this group. A candidate row v chooses one column per slot with coefficient +1 for unsigned bases, or either sign for signed bases. Write σ=1 or 2 respectively, d=mn, N=(σn)^m and D=N/r. A smaller slot can be padded to n for upper bounds on existence. Distinct slots have distinct formal columns even if their points coincide. Actual equalities or known coefficients used to *merge* columns require separate treatment.

For t attempts take fresh independent uniform label pairs (a_i,b_i) over F_r and targets T_i=a_i P+b_i Q for Q=[ξ]P. The targets are independent uniform points. Condition on all targets. The b_i remain independent uniforms by the invertible change (a,b)↦(a+ξb,b). A target index denotes a fresh pair, even if its point repeats. Write X for the vector of base points. Each available tagged row (v,i) satisfies vX=T_i. We never need the scalar indices of X for the mathematical selection rule.

For chosen rows let A be the signed incidence matrix, and H have a single 1 in the target column of each row. Then AX=HT. With all ranks taken over **F_r**, put

    U = { Hᵀλ : Aᵀλ=0 },        g = dim U = rank[A | H] − rank A.       (1)

This follows by subtracting the dimensions of ker Aᵀ and ker [A | H]ᵀ. For u∈U, Σ u_i T_i=0. Only u≠0 can leave a nonzero denominator u·b. If the row pool and its selection depend only on points and independent coins, the probability of at least one usable combination is exactly 1−r^−g, since the bad denominator vector lies in U perpendicular. One fixed nonzero u succeeds with probability 1−1/r. This applies to a stopping time determined by the points. Selecting on labels changes that conditioning, but cannot give usability when g=0. A fresh zero target can already give a relation. Its probability is 1/r per draw.

For a fixed base define the fiber V_x={v : vX=x}, C={x : V_x nonempty} and h=|C|/r. A success-conditioned target is uniform on C. If the current state is S and the tie rule has probabilities π(v|x,S), then

    Pr[v selected | success,S] = π(v|vX,S)/|C|.

In particular uniform choice inside each fiber weights a row inversely to its fiber size. A first-witness rule can give zero weight to most rows. The following proof never assumes that collected rows are iid uniform.

## Acquisition theorem

Set α=1/4096. Take n≥16 and τ=tD≤αd/2. Consider either of two experiments.

1. **One row per draw.** The dictionary is arbitrary, fixed independently of the target sequence. Selection can see the entire batch and every decomposition, reject targets, reorder them and choose its preferred row for each. The final dependence may use at most one row per index.
2. **All rows per draw.** Every column point is initially independent uniform in the group, independently of the targets. The pool can include every decomposition of every target, using an index many times. This is a stronger randomness assumption on the dictionary.

In both experiments, with R=8eτ/d, the probability of even one net dependence (g>0) is at most

    R²/(1−R) + d exp(−d/256) + τ/(αd−τ)².                          (2)

Here e is Euler's number. The constants are conservative. For D bounded above and d growing, o(d) attempts give o(1) success, uniformly in the arity m. For a bounded target budget of order d/D with a sufficiently small constant, the success probability stays bounded away from one. This gives Ω(d/D) expected draws for eventual success within one such pool, by truncating an alleged faster procedure. It also applies to the success quantile at any fixed positive level by choosing a small enough constant. It does not require a full list of the d columns to be materialized.

### From usable dependencies to circuit counts

Call a minimally dependent set of rows of A a circuit. If g>0, take a dependence with nonzero Hᵀλ of minimum support q. Any dependence on a proper subset would have zero projection by minimality, so subtracting a multiple of it to kill one coordinate would give a shorter net dependence. Thus the rows form a circuit. The nullspace on them has dimension one, every coefficient is nonzero, and [A | −H] has rank q. There are no zero formal rows, so q≥2.

For counting only, let p_q be the fraction of ordered q-tuples of iid uniform formal rows that form a circuit. Repeated rows are allowed in this count, and the actual algorithm need not sample this way. The expected number of available net circuits of size q is at most

    (tD)^q p_q / q! ≤ (eτ/q)^q p_q.                              (3)

In the first experiment use q distinct draw indices. Given any prescribed rows, the targets take the prescribed point values with probability r^−q. In the second, there are at most t^q ordered tag choices even with repetitions. For any net circuit the q equations [A | −H] · (X,T)ᵀ=0 are independent over F_r, so hold with probability r^−q over the joint random points. This is precisely where the random dictionary is needed. Divide by q! because a minimal net dependence has distinct tagged rows. Two identical tagged rows would give a shorter neutral dependence. These arguments count all choices at once, including adversarial tie breaking.

### Small circuits

For each slot no selected column can occur just once in a circuit. Of the q index choices in that slot, at least ceil(q/2) must repeat an earlier index. For any specified repeat positions, conditional probabilities are at most q/n. Union over positions and multiply across slots. For q<n/16 this gives

    p_q ≤ (4q/n)^(mq/2),
    (eτ/q) (4q/n)^(m/2) ≤ (4eτ/n) 2^(2−m) ≤ R.

The last inequality uses m·2^(2−m)≤2 for integers m≥2. Summing (3) from q=2 gives the first term of (2).

### Larger circuits, including growing m

For n/16≤q≤αd, choose q−1 independent columns of a prospective circuit matrix. There are at most binom(d,q−1) choices. Expose those columns only. If their rank is wrong or the resulting left null vector λ has a zero coordinate, this choice cannot witness a circuit. Otherwise λ is fixed up to scale. The remaining columns must all be annihilated by λ.

At least m/2 slots have at most n/4 chosen columns since the total is at most αmn. In each such slot, pair the remaining columns arbitrarily, leaving at most one unpaired. Reveal for every row whether it hits a chosen column, an unpaired one or a particular pair, together with all signs. Keep the fair choice of member of each pair hidden. For each occupied pair designate one occurrence and expose all other choices. The designated coin can satisfy the equation on its first column for at most one outcome, since the designated coefficient times its sign is nonzero. The coins across pairs and slots are independent, and λ was already determined by the chosen columns. For K occupied pairs in these slots the survival probability is at most 2^−K.

When averaging that bound **do not condition on the exposed pivot entries giving the right rank**. Drop this requirement as an upper bound. In the original independent sampling, each of the first L=ceil(n/16) rows in a good slot hits a new pair with conditional probability at least

    (n−n/4−1−2(L−1))/n ≥ 1/2.

Thus the expectation of 2^−K is at most (3/4)^(Lm/2)≤exp(−d/128), by sequential conditioning. The exposed locations alone determine which slots are good. Union over choices of columns gives

    p_q ≤ binom(d,q−1) exp(−d/128).

Since q≤αd, binom(d,q−1)≤(ed/q)^q. In (3) the logarithm of all positive factors is at most q log(e²αd²/q²)≤αd(2+log(1/α))<d/256, with natural logs here. The middle inequality follows by monotonicity up to q=αd. There are at most d terms. This yields the second part of (2). Merely prohibiting singleton columns would lose control of this range as m grows.

### Circuits longer than the cutoff

In the first experiment the number of nonempty targets is binomial with mean th≤τ and variance ≤τ. In the second, count all tagged rows. Each has probability 1/r and any two distinct tagged equations are nonproportional because of their target coefficients. The row count has mean τ and variance τ(1−1/r), even though high-order dependencies are possible. A circuit longer than αd requires more than αd available rows. Chebyshev gives the last term of (2).

[Independent small joint counts](augmented.txt) check (1), circuit coverage, the different event probabilities for neutral and net circuits and the variance formula. [The arithmetic audit](audit.txt) checks the occupancy and pivot estimates and an interior q=6144 term using integers. The examples in that arithmetic table are budgets for τ, independent of any particular curve.

## Can a restart or a choice of bases evade this?

In the one-row experiment the same bound works with sequential restarts on new dictionaries chosen before their first draw, provided a circuit uses only a single trial and the same n,m,σ bounds apply. For each set of q time indices, condition on the history just before its earliest draw. The current dictionary is fixed. Ignoring the requirement that the trial run through all q positions only increases the count. The success count for long circuits is dominated by a binomial with parameter min(1,D), via the bound on each conditional hit probability. This does not cover choosing the dictionary *after* seeing the target pool.

There is also a screening result in the all-rows model for m≥3, D≤C constant and n tending to infinity. Allow up to t independent random dictionaries, each tested against **the same** t independent targets. The selector can see everything, including label data, but a final circuit must use a single dictionary. Even t=o(d) such opportunities give o(1) probability of any usable dependence.

* For q=2 two rows are equal or opposite. This requires equal or opposite targets at distinct indices or a zero target. The event is common to the library, with probability ≤t²/r=o(1) since d²/r≤C m² n^(2−m).
* A three-row circuit is impossible. In a two-dimensional row space project injectively onto two pivot coordinates. For a putative circuit of three rows, each slot must use the same index on all three rows to avoid a singleton. The two pivot coordinates therefore take values in {±1}², which has only two projective directions. Two rows are already proportional.
* For 4≤q<n/16 write δ=t/d. The base of the small-circuit bound in (3) is at most b_m√(q/n), with b_m=8eδ C m·2^(3−m). Eventually b_m≤1/2. Summing gives O(b_m^4/n²) by bounding (q/n)^(q/2)≤q²/n² and summing a geometric series with polynomial weights. Even multiplying by t gives o(1), since m^5·2^(−4m) is bounded.
* Multiplying the large-circuit term by t still gives o(1). The long-circuit term times t is O(t² C/d²)=o(1).

This handles screening and reusing a pool without silently conditioning a random dictionary on good performance. It does not cover mixing rows from different dictionaries. Sampling n distinct unsigned points per slot or n distinct nonzero sign orbits in the signed version works by conditioning each dictionary on no collisions within slots. For signed slots the failure probability is at most mn²/r, including zero. For m≥3 it tends to zero. Orientations can be canonicalized by column sign changes. Apply the conditioning factor to each per-dictionary bound before the library union, with the q=2 event unchanged. An affine coordinate hash does **not** generate these independent uniform subsets in general.
