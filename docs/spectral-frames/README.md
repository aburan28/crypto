# A joint spectral bound in three Jacobi frames

For unit field vectors whose largest squared Jacobi coefficient
tends to zero, the second singular value stays uniformly below
one. If the largest field entry also tends to zero we obtain

    second singular value ≤ 1/√3 + o(1),
    sum of fourth powers after centering ≤ 1/9 + o(1)

in each of the three character frames. In fact all large singular
values across the frames share a single squared-norm bound.
The proof uses both the physical incidence estimate of
[#8238](https://github.com/isogeny-labs/crypto/pull/8238) and,
for a stronger error in the endpoint regime, the character
rectangle estimate of [#8240](https://github.com/isogeny-labs/crypto/pull/8240).

These are constant bounds. We do not prove decay to zero.
A two-point example below rules out decay under the Jacobi
entry assumption alone.

## 1. Statement

Let p be an odd prime, q=p−1, Γ the character group of the
nonzero field elements. Let f vanish at 0,1 with h=‖f‖₂²≤1
in counting norm. Set

    T(χ,ψ)=|Σ_z f(z)χ(z)ψ(1−z)|²/q,
    E=T−(h/q) AllOnes,      γ=(χψ)⁻¹.

Use any two of χ,ψ,γ as indices, giving three frames up to
transpose. Each frame has row and column sums h for T by
Parseval and the changes of variable below. The constant mode
has singular value h, which is maximal by the row and column
sums. The centered operator norm is the next singular value.

Write σ_{ij} for the singular values of E in frame i, and put

    w=‖f‖∞,   m=max T,   ν=max(w²,m,1/√q),
    e=min(ν^(1/80), (1+log p)²(√m+p^(−1/320))+p^0.3 w).

For 0<τ≤1 the following hold with absolute constants:

    Σ_{i,j : σ_{ij}≥τ} σ_{ij}² ≤ h²−Σ_z |f(z)|⁴ + O(e τ^(−4)),     (1)
    max_i Σ_j σ_{ij}⁴ ≤ 1/9 + O(e+w²),
    max_i ‖E_i‖op ≤ 1/√3 + O(e+w²).                               (2)

No choice of bases in repeated singular spaces is required.
The bound in (1) applies to every subset of the indicated
singular values as well.

## 2. Fourier representation and fourth traces

Place f(z) conjugate(f(y)) at

    r=y/z,    t=(1−z)/(1−y),     z≠y off 0,1

in a q by q matrix D and zero elsewhere. These ratios determine
the pair. With unitary Fourier entries conjugate(χ(r))/√q,
conjugating D by the Fourier matrix gives E. The omitted
diagonal would add mass h at (1,1), giving the constant term.
Thus ‖E‖HS²=h²−Σ |f|⁴. Swapping the coordinates pushes f along
z↦1−z. Replacing ψ by γ pushes f along z↦z/(z−1), with an
irrelevant factor χ(−1) inside the squared modulus. In
particular w and h are unchanged.

Let L_i=Σ_j σ_{ij}⁴. We use the off-diagonal Gram identity of
[#8233 §2](https://github.com/isogeny-labs/crypto/pull/8233):

    |L_i−L_k| ≤ w².                                              (3)

Indeed orient the frames with their common index first.
After the second change the physical matrix, up to permutations
and zero padding, is K(a,s)=f(a/s) conjugate(f((a+1)/(s+1)))
for a,s off 0,−1. The inner product of distinct rows a,c
equals that of rows c/a,(c+1)/(a+1) of D by t=(s−a)/(s−c).
This bijects distinct nonzero-index rows excluding the unit
in D, since a=(1−u)/(u−r) for the resulting rows r,u.
The omitted terms have zero weight or missing differences.
The squared off-diagonal Gram sums therefore agree. Each
squared row norm is ≤w²h and the total is ≤1, so each
diagonal contribution is in [0,w²]. Transposition preserves
the full fourth trace.

## 3. Two bounds on singular vectors

Use a real unit singular pair a,b of positive singular value σ.
Orient the frame with the desired shared coordinate first.
Both vectors have zero mean. From the row and column norms
in character and physical coordinates,

    σ max(‖a‖∞,‖b‖∞) ≤ √m,
    σ max(‖â‖∞,‖b̂‖∞) ≤ w,

where hats denote a unitary Fourier transform (either sign
gives the same maximum). For the first bound use the
uncentered T on zero-mean vectors.

### Sparse physical sets

Let K=1/ν. For either transformed vector, on every set S of
size ≤q/√K,

    σ ‖1_S b̂‖₂ ≪ K^(−1/80).                                    (4)

In physical coordinates the singular equation pairs D with
a unit vector supported on S and an unrestricted unit vector.
The absolute sum is bounded by the four-function estimate
#8238 (2), with f appearing twice, ‖f‖∞≤1/√K and K≤√q.
The second ratio can be inverted by relabeling its test.
This proves (4) by duality.

### Sparse character sets

For every set X of size ≤p^0.4,

    σ ‖1_X a‖₂ ≪ (1+log p)²(√m+p^(−1/320)).                      (5)

To see this, test E on indicators of A⊂X and arbitrary B⊂Γ,
normalizing by M=√(|A||B|). If |B|>p^0.6 the row and column
sums give absolute normalized discrepancy ≤p^(−0.1).
Otherwise M≤p^0.5. The bound #8240 (1) and I≤M give
≤1/M+O(p^(−1/320)) for the T term. Also that term is ≤mM,
so the smaller bound is ≤√m+O(p^(−1/320)). The centering
term costs at most M/q. Pass to arbitrary unit tests by
splitting signs and integrating indicator levels. The integral
of the square root of a level size is ≤1+log p since the size
at height t is at most min(q,t^(−2)) and vanishes above one.
Apply the singular equation to finish.

## 4. Comparing different frames

Pull each unit rank-one singular matrix back to the same
q² entries indexed by χψγ=1. For any two such matrices A,B
from distinct frames, of singular values σ,σ' respectively,

    σσ' |⟨A,B⟩| ≪ e.                                            (6)

Indeed take the shared index first. In the coordinates of B
the first test is a(χ)b((χγ)⁻¹). Its operator norm bounds
the pairing with B. For arbitrary factors the operator norm
is at most √q ‖a‖∞ ‖b̂‖∞ by diagonal multiplication followed
by convolution and inversion. Its Hilbert–Schmidt norm is
‖a‖₂ ‖b‖₂.

First remove the entries of b̂ larger in modulus than
K^(1/4)/√q. By (4) their Hilbert–Schmidt cost multiplied
by σ is O(K^(−1/80)). The remaining operator norm times σ
is at most √m K^(1/4)≤K^(−1/4). This proves the first
alternative in e since σ'≤1.

Alternatively remove the entries of a exceeding p^(−0.2)
in modulus. Use (5) for their cost and σ‖b̂‖∞≤w for the
remaining operator norm, giving the other alternative.
In fact (6) holds with just σ on the left.

## 5. The joint bound

Sum σA over the selected tests in (1), obtaining Y, and
write P for the sum of their squared singular values.
There are at most 3/τ² tests. Within each frame the tests
are orthonormal. Thus ⟨E,Y⟩=P and ‖Y‖HS²=P+O(e τ^(−4))
by (6). Expand ‖E−Y‖HS²≥0 to obtain (1).

To avoid a threshold loss in (2), instead sum σ³A over
all positive singular values in all frames to obtain Z.
In each frame this is E_i E_i* E_i pulled back to the
common entries. Then

    ⟨E,Z⟩ = Σ_i L_i,
    ‖Z‖HS² ≤ Σ_{i,j} σ_{ij}⁶ + O(e) ≤ 3L^(3/2)+O(e),

where L=max L_i. Indeed each cross term costs O(e σ²σ'²)
and the squared sums per frame are ≤1. Cauchy, (3) and
‖E‖HS≤1 give 9L²≤3L^(3/2)+O(e+w²). If L≥1/9 divide by
3L^(3/2) to obtain (2). Smaller L already suffices.

There is also a uniform absolute gap for sufficiently small
m without a hypothesis on w. Choose a sufficiently small
absolute c>0. For w≤c, m≤c² and q≥c^(−4), (2) gives
operator norm ≤0.8. For w>c the Hilbert–Schmidt identity
gives ≤√(1−c⁴). This proves a gap for sufficiently large p
without specifying an effective numerical value.

For comparison, take f equal to 1/√2 at two distinct points
and zero elsewhere. Then m≤2/q, yet D has an entry of
magnitude 1/2, giving operator norm at least 1/2. Thus
decay with m alone is impossible.

## 6. Endpoint application and limits

For the residual inputs in [#8233 §1](https://github.com/isogeny-labs/crypto/pull/8233)
write L₀=p^ε with fixed 0<ε≤0.0000025. They have
w≤L₀^203/√p and m≤2L₀^(−200). The second alternative gives
e≪L₀^(−90) for sufficiently large p. At τ=L₀^(−13),
the joint budget (1) has error O(L₀^(−38)). In particular
the large modes forced by the endpoint obstruction in each
frame are charged together. The upper bound in (2) is
1/√3+O(L₀^(−90)) for the operator norm.

This does not contradict the lower bound of order L₀^(−12)
in that application. A proof of decay for simultaneously
diffuse field and character data is still missing.

## Replay

Run `sh replay.sh` with C++17 and UBSan. The [check](check.cpp)
constructs the three frames, compares the physical Gram
sums, tests the two supremum bounds on numerical singular
pairs with residual allowances, and evaluates the action
of the translated rows on every Fourier mode. It independently
forms the three cubic matrices, sums them in common coordinates
and checks the norm expansion and Cauchy inequality. The
[output](check.txt) covers 15 frames and 306 Fourier modes.
Small fields test the algebraic steps, not the asymptotic
incidence or rectangle estimates.
