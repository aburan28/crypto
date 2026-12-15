# Why arbitrary address parities still miss the sign

This is a local mathematical derivation. The tests below check finite calculations and small cases. They do not replace the proof.

## Distributions and statement

Let G have odd prime order r, B=ceil(log₂ r) and H=B+O(1). Use the [independent binary blocks](../connected/FRONTIERS.md). The weights W₁,…,W_B are independent uniform elements of G. Fix an injective H-bit code e **before** sampling W. Set S(z)=Σ z_i W_i. Write μ for the distribution of (z,e(S(z))) with uniform binary z and ν for the independent product (z,e(U)) with U uniform in G. Both are conditional on W. They live on the same bit interface, with ν restricted to legal targets. Define

    χ_a(z) = (−1)^(a·z),   m_c = E_U χ_c(e(U)),
    D(a,c) = E_z χ_a(z) [χ_c(e(S(z))) − m_c].

Thus D is the Walsh character expectation under μ minus that under ν. All bit dot products are over F₂. With probability 1−2^−Ω(B) over W,

    δ = max_{a,c} |D(a,c)| ≤ 2^(−B/64).                            (1)

No union over graph topologies, input masks or local predicates is needed after this event. All of them can depend on W. This strengthens [G8](../cycle2/G8.md) in one direction. The parity masks themselves can be selected from an exponentially large set, and may jointly mix address and target bits. The independence assumption on W differs from G8.

## Centered even moments

Take any even t with r>t. For a fixed c set h(P)=χ_c(e(P))−m_c. Then E_U h(U)=0, |h|≤2 and E_U |h(U)|=1−m_c²≤1. By orthogonality,

    E_W Σ_a D(a,c)^t = E_Z E_W ∏_{i=1}^t h(S(z_i)),                (2)

where Z has rows z_i, and its B columns are independent uniform **even-weight** t-bit words. Indeed summing over a contributes 2^B exactly when the XOR of the rows vanishes. The probability of that condition for independent rows is 2^−B.

Regard Z over F_r, identifying G abstractly with its additive scalar group for this proof only. A row outside the span of the other rows gives a uniform sum independent of all the others. Its centered factor kills the expectation. For every remaining Z, for each coordinate i there is a vector in ker(Zᵀ) nonzero at i. At most t/r of this kernel has any zero coordinate by a union bound. Thus the columns share a normal with all entries nonzero. Call such spans admissible. Every prefix of an admissible sequence is admissible. If rank is k, the k independent rows give independent uniform sums. Bounding other factors pointwise gives an absolute expectation ≤ 2^(t−k).

For any fixed full-support normal v, at most M=binom(t,t/2) binary columns are orthogonal to it. To see this, take a uniform binary column x and use roots of unity for its zero-sum test. The absolute bound for Pr[v·x=0] is

    (1/r) Σ_u ∏_j |cos(πu v_j/r)| ≤ (1/r) Σ_u cos^t(πu/r) = M/2^t.

Hölder gives the inequality since multiplying by a nonzero v_j permutes residues inside the absolute cosine. In the last average expand the even power using exponentials. Only the middle coefficient remains since r>t. Restricting to even columns cannot increase the count M.

## Prefix counting and the finite bound

Let C_{n,k} overcount the number of admissible sequences of n even columns ending at rank k. Start at C_{0,0}=1, other entries zero. For 0≤k≤t−1, with out-of-range entries zero, use

    C_{n+1,k} = min(2^k,M) C_{n,k} + 2^(t−1) C_{n,k−1}.

A new column preserving rank lies in the existing span. Pivot coordinates bound its binary choices by 2^k. A full-support normal of that span also bounds them by M. An increasing step has at most 2^(t−1) choices. Ignoring loss of admissibility on increasing steps only enlarges the count. In particular the normal need not be guessed before observing W.

For a predetermined family of F output masks, (2), Markov and a union bound give

    Pr[max_{a,c in scope}|D(a,c)| > λ]
       ≤ F λ^(−t) 2^(−B(t−1)) Σ_{k<t} C_{B,k} 2^(t−k).           (3)

Here a ranges over **all** address masks. For fixed t each path has ≤t−1 increases, so the normalized sum is O_t((1+B)^(t−1) (M/2^(t−1))^B). With t=24, F=2^H and λ=2^(−B/64), the exponential base is 2^(1+24/64) binom(24,12)/2^23 < 1. This proves (1).

At B=256 the [integer audit](audit.txt) checks three choices independently by summing rank paths as power series. Each path ending at k has k increases and one run of stays at each j≤k. Its bound is the coefficient of x^(B−k) in

    2^(k(t−1)) ∏_{j=0}^k (1−min(2^j,M)x)^(−1).

| Output scope | t | λ | Failure bound |
|---|---:|---:|---:|
| One predetermined mask | 8 | 2^−18 | 2^−66 |
| All masks with H=257 | 32 | 1/8 | 2^−46 |
| All masks with H=257 | 24 | 1/16 | 2^−15 |

An earlier, looser bound counted possible spans by t−1 padded even columns, then allowed M possibilities for every column. This gives F λ^(−t) 2^(t+(t−1)²) (M/2^(t−1))^B. The first calculation in [spectral.txt](spectral.txt) using this bound at t=16, λ=2^(−B/80) and H=B+1 is vacuous at B=256. The prefix count fixes this. [ranks.py](ranks.py) also checks the recurrence by enumerating all column tuples and normals for t=4, r=5 and B≤4.

## Prediction corollary

Let a predictor g(z) in {−1,1} depend on d arbitrary affine bits of z. Its normalized Walsh expansion has at most 2^d nonzero coefficients, with squared sum one by Parseval. Thus the sum of their absolute values is ≤2^(d/2). For the good event of (3), even with masks and truth table chosen after observing W,

    |E_z g(z) χ_c(e(S(z)))| ≤ |m_c| + 2^(d/2) λ.                 (4)

For an odd prime field, use e(O)=2p and e(P)=2x(P)+(y(P) mod 2). In an odd-order subgroup every nonidentity point pairs with its negative, and they have opposite y parity. Therefore m_c=1/r for the least significant bit. At B=256 the RHS of (4) is strictly below one for d≤35, except on a set of weights of probability ≤2^−66. **Exact prediction of this bit requires at least 36 address parities on the good event.** At d=5 even average agreement is at most 1/2+(1/r+2^(5/2−18))/2. This is an analytic statement. No 256-bit curve was sampled. It applies to the first target test in [the cyclic construction](README.md) when g=H. A test receiving other target bits or nonlinear witness bits need not predict the sign from address parities alone.

## Independent checks and scope

[Exhaustive checks](spectral.py) verify the centered moment by XOR convolution, the atom bound on all coefficient classes up to signs and permutation at t=16, r=17, and the Fourier identities for every rank-one and rank-two parity projection on 125 tiny weight vectors. Flipping one coefficient sign translates its subset-sum distribution, preserving the largest atom. These tests deliberately include a small case where all rank-two predicates together suffice. [audit.py](audit.py) uses a different transform on two held-out 12-bit instances, testing all 2^25 joint masks per instance. It agrees with direct sums on a smaller control.

Long progressions have correlated digit weights. The argument does not grant arbitrary encodings learned from W, or information about a particular target built into the predicates. A fixed collection of F masks can be replaced by F predetermined sign-valued functions on G in (3). Doing so does not make an arbitrary adaptive target encoding free.
