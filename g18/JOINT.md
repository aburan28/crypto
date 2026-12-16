# Several residual constraints on the same seed

This is a local probability argument. The [twelve-row application](TWELVE.md) also uses a finite classification. We retain the [G17 model](../g17/PROOF.md), with m=3 unless otherwise specified.

## Setting

Identify a group of odd prime order r with F_r for counting. Write R=r^(1/3). Each slot independently hashes a fixed injective code of **all** group elements by a uniform affine permutation modulo a prime H₀, accepting the first w residues. Put ρ=w/H₀, L=rρ in [R,R+1), n=ceil(4L/3). The cap C requires each slot to have at most n points. Its failure probability is ≤27/L by pairwise negative correlation. Inputs can be arbitrarily correlated through the fixed encoding. Inclusion is uniform and two distinct points in one slot have the same joint probability p₂≤ρ².

The t independent uniform targets are independent of the seeds. Tags identify fresh draws. An unsigned row selects one formal point column per slot. We allow all available decompositions and arbitrary selection. For a circuit on q rows, A is the incidence matrix on v columns and H assigns its ℓ distinct tags. Rank A=q−1 over F_r. The unique dependence λ up to scaling has full support. It is net if u=Hᵀλ≠0. Write s=|supp u|. The rank of [A | H] is then q. Any dependence with nonzero projection contains such a circuit, since a smaller neutral dependence could be subtracted to cancel an entry. A neutral circuit cannot be priced with the net rank.

Take within-tag differences of AX=HT to get BX=0, with d=rank B=q−ℓ for a net circuit. Indeed differencing kills H and has row rank q−ℓ. Assignments solving BX=0 prescribe ℓ target values even when some values coincide. The expectation over draws and tag choices contributes (t)_ℓ/r^ℓ, where the falling factorial assigns distinct indices. This factor precedes any fractional power below.

## Conditional count

Fix the abstract pattern before seeing the seeds. Pick one slot i whose k_i columns in B have rank a>0. Contract it by projecting to the quotient by their span. For each compatible assignment elsewhere, the expected number of completions in slot i with its cap is ≤ρ n^(k_i−a) by [G16](../g16/PROOF.md). The slot equations are differences. In a consistent component one root determines every point by translation. For one edge with distinct endpoints, summing the pair probability over translations gives ≤rρ². Other free roots have at most n choices apiece on the cap. This is where we retain within-slot distinctness.

The remaining system has rank d−a. Select d−a−D independent columns as pivots, with 1≤D≤d−a. Their values are forced once the other W=v−k_i−(d−a−D) entries are specified. Ignore their membership, project out their span and retain D equations on the W entries. With N the number of solutions to those equations on the other two lists, the probability of at least one capped realization of this pattern, **conditional only on those other lists**, is bounded by

    1_{other caps} min(1, (t)_ℓ r^(−ℓ) ρ n^(k_i−a) N).             (1)

This bound follows by expectation over the first list and all targets, followed by the trivial upper bound one. Put B₀=(t)_ℓ r^(−ℓ) ρ n^(v−d). Replacing N by the elementary pivot bound n^(W−D) gives B₀. We need stronger estimates for N.

## Two bases of directions

Each surviving column is a vector in F_r^D. Suppose two disjoint collections of D pairs of columns can be chosen, where

* each pair has one column from each remaining slot, both nonzero and proportional,
* the D directions in each collection form a basis,
* no occurrence is used twice. Repeating a direction in the other collection is allowed.

Then the probability of a capped realization satisfies

    Pr[pattern and C] ≤ (B₀ n^D)^(1/D) (1/r + 1/n²).                (2)

In powers of R this is O(R^(e/D−1)) if B₀=O(R^e) at fixed q. When D=2 and e=1 it gives O(R^(−1/2)). This estimate concerns existence. It does not assert the same gain for the expected number of realizations on rare seeds.

**Proof.** For each list F write S_F(z)=Σ_{x∈F} exp(2πizx/r). On the cap let f(z)=|S_F(z)|/n and define it to be zero off that list's cap. Define g similarly for the other list. They are bounded by one. For z≠0 the uncapped second moment of S_F is r(ρ−p₂)≤n by summing over equal and distinct points. Thus E f(z)²≤1/n. This uses the exact full-domain law. It does not require joint independence at three points.

In a chosen pair write the columns as αv and βv with nonzero α,β. Define the random mixed moment

    M(α,β) = (1/r) Σ_z f(αz)² g(βz)².

The two lists have independent seeds, so E M≤1/r+1/n². The zero frequency is charged separately. Different pairs can have identical moments, even when all their column occurrences differ.

Apply character orthogonality to the D equations, allowing repeated entries in this step. For fixed lists under the caps, N/n^W is at most the average over a uniform frequency vector z of the product of the normalized magnitudes for the selected pairs. All omitted magnitudes are ≤1. For each pair the arguments are α(v·z) and β(v·z). Apply Cauchy–Schwarz to separate the two collections. Inside each squared product the D scalar frequencies are independent uniforms by the basis condition, **with lists fixed**. Hence

    1_{other caps} N ≤ n^W ∏_{j=1}^{2D} M_j^(1/2).

This also bounds any shift of the right-hand sides by the same expression, since phases were discarded. Insert into (1), then use min(1,x)≤x^(1/D). On averaging over the lists, Hölder with 2D equal exponents gives

    E ∏ M_j^(1/(2D)) ≤ ∏ (E M_j)^(1/(2D)).

This proves (2). Treating M_j as independent before taking the fractional power would be unjustified. The [exact controls](controls.txt) include an explicit failure of such a multiplication.

## A stronger criterion from distinct differences

Suppose instead the D equations after projection can be written as D disjoint constraints, each involving a difference of two distinct classes from each remaining slot,

    α_j (x_a−x_b) = β_j (y_c−y_d),    α_j β_j ≠ 0.

Row operations are allowed. Each constraint uses four separate columns and these supports are disjoint across j. Other columns can be ignored if they have zero coefficient in these equations. Let E_j count solutions with x_a≠x_b and y_c≠y_d. The uncapped mean is at most r²(r−1)ρ⁴≤n⁴/r since three values determine the fourth and the two slot seeds are independent. Here dropping the unequal-pair condition could introduce n² diagonal choices. Even for identical equations, using the same sets, the deterministic bound under the caps is N≤n^(W−4D)∏ E_j. Using (1), the same fractional power and Hölder with D factors gives

    Pr[pattern and C] ≤ B₀^(1/D) n/r.                               (3)

This has order R^(e/D−2). No product of unconditional mean counts on the same lists was used. Both criteria are sufficient. Failure to find one says nothing about the existence of a circuit.

## Growing support

For q≤Q, t≤cR and fixed arity three, the [G16 exponent](../g16/PROOF.md) for ℓ<q is

    e = floor(q/2)−ℓ−(q mod 2)−2−δ,   δ=3 floor(q/2)−v.

The prefactor in B₀ is at most exp(O(q)), and there are at most q^(4q) patterns. Thus for **any fixed ε>0**, the total probability of any certified circuit with e≤(1−ε)D in (2) or e≤(2−ε)D in (3) tends to zero if Q log(2Q)=o(log R). Choose certificates from the pattern, count the cap failure only once and sum over all certified patterns. This controls a class of growing lengths and arities of the residual system. It does not cover all patterns at those lengths.

Here is an infinite family reaching deep into the range e>0. For ν≥2 let h=2ν, q=4ν, and index all lists modulo h. Use the h positive rows and h negative rows

    x_j + y_j     + z_j     = T₀,
    x_j + y_{j−1} + z_{j+1} = T_{1+(j mod ν)}.

The union of the matchings is connected, so these form a circuit. The projected coefficients are (2ν,−2,…,−2), all active for r>2ν. The tag graph of x is connected, so a=h−1. We have d=3ν−1, D=ν and e=ν−3. Write b_j=y_{j−1}−z_j. Subtraction gives b_j−b_{j+1}=T_{1+(j mod ν)}−T₀. Summing over a half period gives b_j−b_{j+ν}=0 since the projected relation is twice the zero half-period sum and r is odd. The ν equations b_j=b_{j+ν} are independent on disjoint sets of four columns and exhaust the residual rank. They meet both criteria. The second gives a per-pattern bound of order R^(−1−3/ν) with a bounded prefactor for t≤cR. The elementary exponent instead grows with ν. [Construction checks](growth.py) verify the ranks and feasible distinct entries for ν from 2 through 20. The family is a mathematical example, with no assertion that such patterns dominate observed rows.
