# A sparse sum slice forces exact tag evaluations

Use a set S in the prime additive group satisfying [the normalized character bound](SPREAD.md). Consider **arbitrary** functions f,g on F_r and h on S, all with values in F_r. For each signed slice define

    ε_s = Pr[f(x)+g(T_s−u−x)+h(u) ≠ z_s],

where x is uniform on the group and u uniform on S independently. If every ε_s≤1/32 then z is in the [unavoidable tag space](DESIGN.md) Y₀. The proof needs only a single step of the random walk on differences. All arithmetic on function values is in the prime field. The real-valued walk below is used only for disagreement probabilities.

## Spectral inequality

Draw independent u,v uniformly on S. Put W=u−v. The averaging operator P on functions of a uniform x given by Pj(x)=E j(x+W) has the additive characters as an orthonormal eigenbasis. Its eigenvalues are |E χ(u)|² by independence, hence at most 1/4 off the constants. For a function F into any finite set, apply the character expansion to the indicators j_c of its fibers. If p_c=Pr[F(x)=c], then

    Pr[F(x)=F(x+W)] = Σ_c ⟨j_c,Pj_c⟩
                     ≤ Σ_c p_c² + (1/4)(1−Σ_c p_c²).

In particular the largest atom has mass ≥Σ p_c²≥1−(4/3)Pr[F(x)≠F(x+W)]. This argument allows arbitrary complex phases in the character basis and uses real zero-one indicators of field values.

## Increment test

Take the base slice with target T₁. Compare its equation at (x,u) to the one at (x+W,v). The input to g is identical, and each sampled pair has the correct marginal. Except with probability ≤2ε₀ we have

    f(x+W)−f(x) = h(u)−h(v),

where ε₀ is the error on that slice. For **any fixed step** d apply this also with x+d in place of x. Subtraction shows that F_d(x)=f(x+d)−f(x) changes under W with probability ≤4ε₀. Thus every F_d has an atom A(d) of mass at least 1−16ε₀/3≥5/6. No selection of many simultaneous good input points has been made.

For any two steps the increments of the first, second and their sum take their respective modal values along one compatible path starting at some x by union bound. Hence A is additive and A(d)=λd since the group is prime cyclic. Compare the base slice at (x,u) with slice s at (x+T_s−T₁,u). Again the input to g is identical, so

    f(x+T_s−T₁)−f(x) = z_s−z₁

with probability ≥1−ε₀−ε_s. This forces z_s−z₁=λ(T_s−T₁). With both signs the common constant vanishes since r is odd. For positive tags it is permitted. This proves the implication even if no regularity is assumed of h. The contrapositive gives a slice with error greater than 1/32 for any wrong assignment.

## Why size alone would not prove this

For integer representatives in [0,r), take S=[0,L), T₁=1, T₂=2 and T₃=1+D, with 1≪L≪D≪r. Use h=0, f(x)=floor(x/D), g(y)=−f(1−y), and labels (0,0,1). These labels are outside Y₀. In the absence of wraparound, f(x)−f(x+u−(T_s−1)) equals the required increment except near a block boundary. The exceptions occupy O(L/D+D/r) of each slice by counting boundaries and the two ends of the interval. Here the first nontrivial character average approaches one. This example concerns arbitrary functions on a concentrated sum set. It shows why the actual distributional proof matters.
