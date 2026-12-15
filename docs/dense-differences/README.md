# Dense contrasts must escape short character lists

We continue [AR #8230](https://github.com/isogeny-labs/crypto/pull/8230)
and [ES #8229](https://github.com/isogeny-labs/crypto/pull/8229).
All Fourier analysis is over a prime field.

**Results.** In the balanced dense case of AR we rule out a
common contrast approximable by a small linear combination of
Jacobi character products. This includes the dense quadratic
residue example. We also give a spectral inverse theorem.
One singular pair of the centered difference kernel must
correlate simultaneously with the two type projections over
many frequency differences. Both singular vectors must stay
away from every short list of multiplicative characters in
the ratio coordinate.

The main estimate is a power saving for the projection of
translated characters onto disjoint label blocks. We apply
the Weil bound to products of two translates and use the
Hilbert–Schmidt norm of their Gram matrix. A single character
can have a difference kernel of operator norm near one, so
an operator norm estimate alone would miss this saving.

## 1. Setup and precise claims

Use AR §§1–2. N is prime, b=N^(1/4), H=√N, 0<δ<10^(−7)
fixed and L=b^(100δ)≤N^0.0000025. The environment includes a
uniform base of k−3 letters in Z/N in the critical window
k ≍ √N and the targets. At one target take multiplicity rows
of unordered triples with repetition. For each new letter
eliminate its column by a pivot from its new rows and take
the residual span modulo old rows, zero for old letters or
absent pivots. Equal real residual spaces form a type with
mass equal to label count over N. Take bins of type masses
(1/(2n_i),1/n_i], and choose a role attaining n=min n_i
as singleton. Test uniform distinct u,v and singleton
u+(v−u)r with independent uniform r off 0,1.

The full linear primitive test G requires a rank-two plane
and two distinct rank-one points outside it with secant
meeting the plane in rank one, restricted to the bins.
As in AR include a product of real one-label weights and
an environment factor bounded by one in absolute value.
Assume for large N

    H b^(−δ) ≤ n ≤ H b^δ,    √N ‖E[G | r]−E G‖₂ ≥ b^(−δ).

Use a witnessing cell and level sets from AR (4). Assume the
cell's strip mass parameter w≥1/L and n_u≤HL, exchanging the
pair roles and reflecting the ratio set if necessary. There
is no size assumption on n_v. These are conditional results
for this regime. AR gives a common C avoiding 0,1, of size

    N/L^100 < m ≤ N−N/L.

The cell has probability π. It selects a strip of singleton
types from the greedy rank-four extraction of ES §3. Its
terminal residual J is the alternating sum of determinant
vanishing tests over assigned spans as in AR §2. In each
cell environment use AR's disjoint label subsets S_i of
singleton types, and disjoint label subsets U_j of u types.
The sets for v occur only in the score. Use

    h(t)=(1_{1−C}(t)−m/N)/√m,
    h₀(t)=h(t) for t outside {0,1}, zero otherwise.

Norms of contrast vectors and matrices use counting measure.
In particular ‖h₀‖₂≤1 and ‖h₀‖∞≤L^50/√N. Extend every
multiplicative character by zero at zero, including the trivial
character. Write

    J_{χ,ψ}(t)=χ(t)ψ(1−t)/√N.

**Character exclusion.** For any complex coefficients with
Σ|c_{χ,ψ}|≤N^(1/100),

    ‖h₀ − Σ c_{χ,ψ} J_{χ,ψ}‖₂ > L^(−6).                       (1)

**Spectral inverse.** Put I=F_N minus {0,−1}. On I by I form

    K(a,s)=h₀(a/s) conjugate(h₀((a+1)/(s+1))).

For a character χ write φ_χ(a)=χ(a/(a+1))/√N on I.
Some unit left and right singular vectors u₀,v₀ from the
same singular pair, of singular value ≥L^(−6), each have
distance ≥L^(−24) from the span of **any** ≤N^(1/20)
of the φ_χ, allowing different lists. The pair is common
across environments. More precisely on conditional probability
≥L^(−21) within the cell, there are ≥H/L^240 distinct nonzero
d with

    |⟨x_d,u₀⟩ ⟨v₀,y_d⟩| ≥ 1/(H L^22),                         (2)
    x_d(a)=P(da,d(a+1)),    y_d(s)=Q(ds,d(s+1)).

Here P,Q are the Fourier matrices of orthogonal projections
onto indicators of the U_j and S_i respectively, omitting
sets of size <N^(1/4) as justified below. The inner product
is conjugate-linear in the first input. Thus large norm of
the kernel is only one of several necessary conditions.

## 2. Centering before taking the trace

Write E_* for conditional expectation **within** the cell.
For singleton i let

    X_i(u,v)=Σ_t h(t) 1_{S_i}(tu+(1−t)v).

It is zero for u=v and equals AR's normalized discrepancy
for distinct u,v. AR (4) gives signed score ≥b^(−4δ)
with the cell probability included, summing the rectangle
means times their ordered distinct pair probabilities over
selected type rectangles and i. Per environment the total
selected pair probability summed over i is O(np), where
p bounds the independent support mass of J and

    π√(npw) ≤ b^(2δ).

These are the only score inputs. By double transitivity the
sum over i of the second moments is ≤w on distinct pairs.
Singleton sets smaller than N^(1/4) have total mass at most
2nw N^(−3/4) since there are at most 2nw types. Cauchy
bounds their cost by O(b^(2δ) √(2n N^(−3/4))). Similarly,
small U_j occupy at most 2n_u N^(−3/4) of their full types.
Summing over full type rectangles on the support of J,
then restricting u and changing independent pairs to distinct
pairs, the selected pair mass for these j is
O(np n_u N^(−3/4)). Hence deleting both kinds loses
o(b^(−4δ)). No trimming of v is needed.

In uniform label L² use P,Q as in §1. Apply Cauchy to the
remaining score with independent pairs. The diagonal vanishes,
so the normalization changes by N/(N−1) only. Each selected
rectangle can now include the diagonal, and its indicator
is in the range of P on the first coordinate. Thus

    b^(−4δ) ≪ π√(np) (E_* Σ_i ‖(P ⊗ I_d) X_i‖₂²)^(1/2),

where I_d denotes the identity on the second coordinate.
Hereafter sums over i omit deleted sets. In the orthonormal
additive character basis e_s define

    Y_f e_s = Σ_t f(t) e_{ts} ⊗ e_{(1−t)s}   for s≠0,    Y_f e_0=0.

The nonzero columns are orthogonal with norm ‖f‖₂.
As h has sum zero, X_i=Y_h 1_{S_i}. The sum of outer
products of these input indicators is bounded by Q/n.
For

    A(f)² = E_* Tr[(P ⊗ I_d) Y_f Q Y_f*]

we obtain A(h)² ≫ nw b^(−12δ). This is a seminorm in f,
by the Hilbert–Schmidt representation, and
A(f)≤√(2nw) ‖f‖₂. Removing the two entries of h costs
O(√(nw/N)), since C excludes both endpoints. Consequently

    A(h₀)² ≥ H/L³                                                (3)

for sufficiently large N. The trace expansion for any f
vanishing at 0,1 is

    Tr[(P ⊗ I_d) Y_f Q Y_f*]
      = E₀(f) + Σ_{d≠0} ⟨x_d,K_f y_d⟩,                          (4)

where K_f uses f in place of h₀. Indeed the second output
frequencies must coincide, so the first outputs differ
by the same d as the inputs. Scale both indices by d for
nonzero d. The equal-frequency term satisfies
0≤E₀(f)≤‖f‖∞² rank(P) rank(Q). Both ranks are ≤2HL.
For h₀ this gives O(L^102)=o(H/L³), and ‖K‖op≤‖K‖HS≤1
since the two ratios determine a,s uniquely off a=s,
where the entries vanish. The sums of ‖x_d‖² and ‖y_d‖²
are bounded by the corresponding ranks.

## 3. Translated characters see little block concentration

Let R be either type projection, of rank ≤2HL on disjoint
blocks U of size ≥N^(1/4). Write R in additive Fourier
coordinates and put z_d(a)=R(da,d(a+1)). We prove

    Σ_{d≠0} |⟨z_d,φ_χ⟩|² ≪ H^(3/4) L^(5/4)                       (5)

for every multiplicative character.

In frequency coordinates take the diagonal multiplier
M(s)=conjugate(χ(s)). Let F(x) be the physical diagonal
of M R M*, in the orthonormal point basis. Then 0≤F≤1
and Σ_x F(x)≤2HL. Summing frequency diagonals and using
Parseval gives

    Σ_{d≠0} |⟨z_d,φ_χ⟩|² = Σ_x |F(x)−mean(F)|².

In fact the sum on frequency difference d is
Σ_a conjugate(χ(d(a+1))) R(d(a+1),da) χ(da),
which equals √N ⟨z_d,φ_χ⟩. Omitted indices contribute
zero. For the trivial character M deletes the constant
mode. Then F(x)=Σ_U |1_U(x)−|U|/N|²/|U| ≤ 1/min|U|+1/N
for nonempty families, sufficient for (5).

For nontrivial χ the Gauss sum identity gives exactly

    F(x)=Σ_U |Σ_{t in U} χ(x−t)|²/(N |U|).

Indeed the inverse Fourier transform of the multiplier at
nonzero argument is χ times a constant of modulus 1/√N
in the convolution matrix, with zero diagonal. Thus F(x)
is the squared projection norm of f_x(t)=χ(x−t) on the block
indicators with uniform probability on t.

For any set V of k=ceil(H) translates consider the k²
functions g_{xy}=f_x conjugate(f_y), x,y in V. Blockwise
Cauchy gives

    (Σ_{x in V} F(x))² ≤ Σ_{x,y in V} ‖R g_{xy}‖₂².             (6)

To verify this, on each block the matrix of block averages
of g dominates the outer product of the vector of block
averages of f. Its squared Frobenius norm therefore dominates
the fourth power of that vector's norm. Sum with block
probabilities and use Jensen, adding a zero value for any
uncovered mass.

The Gram matrix of the g functions has squared Frobenius
norm O(k²+k⁴/N). Indeed inner products are normalized character
sums with two numerator and two denominator factors. Unless
each distinct index occurs at least twice in the multiset (that
is, there is no singleton), some zero or pole has exponent
±1. The rational function cannot be a power of the character
order. The classical Weil bound for multiplicative character
sums then gives O(1/√N), uniformly in the order. At most four
omitted points change the normalized sum by O(1/N). Here we
use the usual rational-function form with a bounded number
of distinct zeros and poles (see Weil, *On some exponential
sums*, 1948). There are only O(k²) tuples with no singleton,
including all three pairings for quadratic characters
and the all-equal case.

The sum of outer products of g has the same Hilbert–Schmidt
norm as this Gram matrix. Pairing it with R bounds the right
side of (6) by O(√(HL) H). Thus the largest k entries of F
sum to O(H^(3/4)L^(1/4)). On those entries use F²≤F. On
the others multiply the full trace bound by the k-th largest
entry, O(H^(−1/4)L^(1/4)). This proves (5).

## 4. Exceptional kernels and mixtures

For f=J_{χ,ψ}, on a≠s the difference kernel equals

    φ_χ(a) conjugate(φ_{χψ}(s)).

This follows by cancelling the factor s−a in the two evaluations
of ψ. On a=s the kernel is zero. The missing diagonal has
operator norm 1/N. Thus even a single nontrivial χ with
trivial ψ gives a kernel with norm tending to one. Both
the high-norm case and the trivial character are covered
by (5). In (4), Cauchy over differences gives

    A(J_{χ,ψ})² ≪ H^(3/4) L^(5/4) + L² + HL/N.

In particular the squared norm divided by H saves a power
of N. For an approximation in (1), apply triangle inequality
to A, before squaring. The atom contribution is at most
O(N^(1/100) H^(3/8) L^(5/8)) and the error at most
√(2HL) L^(−6), together o(√(H/L³)). This contradicts (3).
The estimate allows both characters to vary freely.

For example, if 1−C consists of quadratic residues with 0,1
removed, then on t outside 0,1 its indicator is (1+χ(t))/2.
After centering and division by √m, h₀ is a combination of
two such atoms with bounded coefficient sum. It cannot witness
AR (4) in this regime. This is an exclusion for the common
contrast. It does not require that the original weights be
characters.

## 5. One singular pair for many differences

Take a counting-norm singular value decomposition of K fixed
independently of the environment. Values below L^(−6) cost
at most 2HL L^(−6) in (4). There are at most L^12 remaining
pairs by the Hilbert–Schmidt bound. From (3)–(4) one pair
u₀,v₀ with singular value ≥L^(−6) therefore has

    E_* Σ_{d≠0} |⟨x_d,u₀⟩ ⟨v₀,y_d⟩| ≥ H/L^16.                  (7)

The inner sum is ≤2HL by Cauchy. Thus on conditional
probability ≥L^(−21) it is ≥H/L^17. Each singular vector
has maximum entry ≤L^106/√N by the row and column norms
of K. Each frequency diagonal of a projection has absolute
sum ≤its rank by positivity and Cauchy. Hence each product
is ≤4 L^214 since H²=N. The terms below the threshold (2)
sum to at most H/L^22. This proves the difference count.

Finally, any list of l≤N^(1/20) distinct φ_χ has Gram matrix
equal to (N−1)/N times identity minus the all-ones matrix
divided by N. Indeed a/(a+1) runs through the nonzero field
elements except 1. The smallest eigenvalue exceeds 1/2
for large N. Thus a unit vector within L^(−24) of the span
decomposes into a combination with coefficient norm ≤2 and
an error of norm ≤L^(−24). By (5) its summed squared
correlation against x_d (or y_d) is at most

    O(l H^(3/4) L^(5/4) + HL L^(−48)) = o(H/L^36).

Cauchy with the opposite projection contradicts (7).
This proves both distance assertions.

The result leaves general dense contrasts with diffuse
singular vectors unresolved. The proof uses a power saving
specific to disjoint block projections. An arbitrary subspace
of the same rank could contain many translated characters
by construction.

## Checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). Finite examples check normalizations
and identities, independently of the asymptotic Weil estimate.

For five primes the replay sweeps all multiplicative characters
and their ordered pairs. It compares physical projection
diagonals with the Gauss sum formula, checks Parseval on
frequency differences and the block inequality on the largest
entries, and compares the Jacobi kernels entrywise with their
rank-one formulas including the missing diagonal. Numerical
identity checks use absolute tolerance 10^(−10).
