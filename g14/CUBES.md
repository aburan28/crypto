# Quadratic and higher-degree summaries of a random point sum

## The estimate

Take an odd prime order group G with r elements, B=ceil(log₂ r) and independent uniform weights W₁,…,W_B in G. Let S(z)=Σ z_i W_i on the binary address cube. Fix an injective H-bit code e, H=B+O(1). Let μ be the law of (z,e(S(z))) for uniform z and ν the independent law of (z,e(U)) for uniform z and uniform U in G. Both comparisons condition on the weights.

For a predetermined family of at most F functions ψ(z,y) valued in [−1,1], put

    D(P,ψ) = (E_μ − E_ν) (−1)^P(z) ψ(z,y).

The Boolean polynomial P has arbitrary coefficients in F₂. For F≤2^(B+O(1)), except with probability 2^−Ω(B) over W,

    max_{deg P≤2, ψ in family} |D(P,ψ)| ≤ 2^(−B/256).              (1)

This allows all 2^H target parities as ψ. It also allows all characters of any fixed H-bit map v(z,y), including ones that jointly depend on z and y. P and the choice inside the family can depend on W. Predetermining the family is essential to this proof. [Consequences for local tests](TESTS-AND-COSTS.md) include other cases of weight-dependent target mixing.

This is a local derivation. The cube average is the usual Gowers uniformity expression, as in [Green and Tao](https://arxiv.org/pdf/math/0503014). We give the direct inequality over the binary cube below. No inverse theorem is used.

## Why one cube removes all address polynomials

For m≥1 let L=2^m. Set f(z)=ψ(z,e(S(z)))−E_U ψ(z,e(U)). Define

    C_m(f) = E_{x,h₁,…,h_m} ∏_{ω∈F₂^m} f(x + Σ ω_j h_j),

with all directions and x independent uniform binary words, and binary addition. For a real function g the one-dimensional expression is (E g)². Averaging last over a new direction turns the product for a fixed set of earlier directions into the square of its mean over x, because x and its random translate are independent. Jensen gives C_{m+1}(g)≥C_m(g)². For degree <m each m-fold additive derivative of P vanishes identically, including repeated directions, so the product of the phase factors is one. Hence

    |D(P,ψ)|^L ≤ C_m((−1)^P f) = C_m(f).                         (2)

The right side is nonnegative and independent of the choice of P. This avoids enumerating the 2^Θ(B²) quadratic phases.

## The single sign bit

Use m=3, L=8, ψ equal to the sign (−1)^(y mod 2) of the compressed point. With code e(O)=2p and e(P)=2x(P)+(y(P) mod 2), the group mean is 1/r by the opposite-point pairs. Each coordinate of the eight query addresses gives an independent uniform column among the 16 affine Boolean functions on F₂³. View those columns over F_r. They are the zero and one columns and the seven pairs (1±χ_s)/2 for nonconstant binary characters χ_s. The eight characters form a basis over F_r by orthogonality, since 8 is invertible.

If the columns span all eight dimensions, the group sums are independent uniform by the rank of the query matrix. The expectation over W of the centered product vanishes. Rank failure requires missing some nonconstant pair, or missing the one column while never observing both members of a pair. The latter event is covered by 2^7 choices of eight symbols each, including zero. Using |f|≤1+1/r gives

    Pr[max_{deg P≤2}|D(P,ψ)| > λ]
       ≤ λ^−8 (1+1/r)^8 (7(7/8)^B + 128(1/2)^B).                 (3)

At B=256 and λ=1/16 the probability is below 2^−14. At λ=1/8 it is below 2^−22. See [integer arithmetic](bounds.txt) and [support enumeration](independent.txt). The exponent in (3) cannot pay for a naive union over all 2^H masks. A sign argument alone would miss multi-bit tests.

## Stacking cubes to handle whole families

Raise (2) to an even power k. Expand C_m(f)^k by sampling k independent cubes **with the same weights**. Write n=kL and assume r>n. Each of the B independent columns of the n-row address matrix consists of k independent uniform affine Boolean functions on F₂^m.

For fixed addresses Z, a row outside the F_r-span of the others gives an independent uniform group sum. Its centered term kills the expectation over W, since the centering depends on that row's address. Otherwise every coordinate can be nonzero in some left null vector. In the entire left kernel at most n/r of the vectors have a zero somewhere, by a union bound. Thus a surviving matrix admits a normal with every coordinate nonzero. In particular its rank j is below n. For any j independent rows the sums are jointly uniform. Each of their centered terms has expected absolute value ≤1 by the variance bound for [−1,1]-valued variables, and every other term is at most two in absolute value. The absolute contribution is ≤2^(n−j).

### A bound on one column

Let v have n coordinates and assume each of its k blocks v_i of length L is nonzero. For a fresh column X we bound the largest atom of v·X. In block i write a_s=Σ_ω v_{i,ω}χ_s(ω) in F_r. This transform is invertible. The random dot product is distributed as (a_0±a_s)/2 with uniform s and independent fair sign. Thus its complex characteristic function at u has magnitude

    | L^−1 Σ_s cos(2π u (a_s/2)/r) |,

where a_s/2 is the field residue. Let p_i be the fraction of nonzero a_s. It belongs to [1/L,1]. By convexity of the even k-th power, averaging the k-th power of this magnitude over u gives at most

    A(p_i) = E_u (1−p_i + p_i cos(2πu/r))^k.

Indeed split off the zeros, apply Jensen over the nonzero frequencies, and use the fact that multiplication by a nonzero field residue permutes u. Convexity in p_i bounds this by c=max(A(1/L),A(1)). Fourier inversion, independence of the column blocks, the triangle inequality and Hölder over u now give Pr[v·X=t]≤c for **every** t. Since r>k the discrete average equals its continuous circle integral, or equivalently the constant coefficient

    A(p) = Σ_{0≤j≤k even} binom(k,j) (1−p)^(k−j) (p/2)^j binom(j,j/2).

For L=8 and k=16, c≈0.298785 and 8c²<1 by integer arithmetic. For k=2 the estimate is 0.7734375. A single extra cube would be insufficient for this argument.

### Counting surviving stacks

Choose j columns spanning the realized column space, exposing those columns first. If their span has no normal of full support it cannot give a surviving rank-j stack. Otherwise choose a normal using just the exposed columns. The remaining B−j independent columns must belong to that hyperplane, with probability at most c^(B−j). Only the choice of basis positions incurs a union bound. Combining this with (2), the rank-dependent contribution, Markov and the family size gives

    Pr[max_{deg P<m, ψ}|D(P,ψ)| > λ]
       ≤ F λ^−n Σ_{j=0}^{min(B,n−1)} binom(B,j) 2^(n−j) c^(B−j).   (4)

This argument does not model the k products as independent over W. With L=8, k=16 and λ=2^(−B/256), the leading exponential base for F=2^(B+O(1)) is 2^(3/2)c<1. The remaining factor is polynomial in B. This proves (1).

For H=B+1 the log₂ of the upper bound at B=256 is at most 415, which is vacuous. At B=8192 it is at most −825 with λ=2^−32. Both are analytic evaluations of (4). No curve at either size was sampled. [Independent arithmetic](independent.py) checks the summation, all 65,536 supports of one three-dimensional cube, all nonzero pairs of normals on two smaller cubes modulo five, and a stacked moment over 1,331 weight vectors modulo eleven. The last check sums over all 262,144 configurations of two two-dimensional cubes. Of these, 1,920 have a row outside the span of the others, and their expectations vanish. [Results](independent.txt)

## A growing degree extension

Let L=2^m≥4 and k=16L. For |θ|≤π, 1−cos θ≥2θ²/π². The integral for A(1/L) is bounded by the integral of exp(−32 θ²/π²) with measure dθ/(2π) over the real line, giving √π/(2√32)<1/4. At p=1 use symmetry and cos θ≤exp(−θ²/2) on [0,π/2], by integrating tan θ≥θ. The average is at most √(2/(π k))<1/4. These inequalities give c≤1/4 uniformly.

For n=16L² with n log B=o(B), take λ=2^(−B/(4n)) in (4). The sum before multiplying by F λ^−n is ≤4^−B 2^O(n log B). The failure probability for F≤2^(B+O(1)) is again 2^−Ω(B). Consequently a test receiving degree at most D=m−1 address polynomials can be controlled at discrepancy 2^−Ω(B/4^D), even for growing D in this range. For fixed D, replacing 16 by a sufficiently large even constant in k also accommodates any family of size 2^(A B) with A fixed, since both integral bounds then decay as the inverse square root of that constant. The resulting exponent constant deteriorates with A.

## Limitations

The probability is over independent W. Arbitrary fixed W can fail dramatically, including W=0. The polynomial degree is in the **original** address bits. Local degree-two gates composed in many layers need not have quadratic outputs. High-degree summaries, unrestricted functions learned from W on the target side and arbitrary hidden nonlinear consistency conditions require other arguments. None of (1)–(4) lower-bounds the time to solve a single target.
