# A repeated target pays for one more membership test

Local proof, pending outside review. The result concerns independent draws in the [G15 model](../g15/RANK.md). It bounds the existence of short certificates even for a selector with the entire point table. The computation needed to obtain the table is a separate question.

## Model

Let G have odd prime order r. Identify it abstractly with the additive group of F_r for counting. Give each of m≥2 slots its own random subset of G. Slots are independent. In one slot assume only

    Pr[x included] ≤ ρ,    Pr[x and y included] ≤ ρ² for x≠y.

The distributions and fixed point encodings may differ across slots. The full-code affine test with independent uniform nonzero multiplier and uniform offset modulo a prime h, accepting residues below w, has ρ=w/h and pair probability w(w−1)/(h(h−1)). Two distinct prescribed inputs have uniform distinct ordered outputs. Injectivity on the point domain is essential here. Entries within a slot are distinct points. Coincident points across slots retain separate formal columns. Signed choices can use one fixed representative per orbit and either sign, provided the representative set obeys these inequalities. Write σ=1 for unsigned, σ=2 for signed.

Use independent uniform targets T_i for i=1,…,t, independent of the slots. A **tag** identifies a draw, even if two draws give the same group point. A row v chooses one entry per slot with coefficient ±1 as allowed, and is available at tag i when vX=T_i for the vector X of slot entries. The pool includes every such tagged row. We allow arbitrary selection from it. Reusing the same tagged row adds no information.

For selected rows let A be their coefficient matrix and H their tag indicator matrix. All ranks here are over F_r. Write

    g = rank[A | H] − rank A = dim Hᵀ ker(Aᵀ).

A circuit is a minimally dependent set of rows of A. Call it **net** if its unique dependence up to scaling has u=Hᵀλ≠0. Otherwise it is neutral. Any dependence with nonzero projection contains a net circuit. Indeed, choose a smallest support with nonzero projection. A smaller dependence inside it would be neutral and could be subtracted to kill a nonzero coordinate, a contradiction. Thus for q rows of a net circuit, rank A=q−1, every λ entry is nonzero and rank[A | H]=q. No singleton column occurrence is possible. These properties include q=2 with equal rows on distinct tags.

For uniform independent pairs (a_i,b_i) and T_i=a_i P+b_i Q with P of order r, conditioning on the points leaves b uniform on F_r^t. For any fixed point-only selection the chance a first nonzero u has u·b≠0 is 1−1/r. For the entire projected space the chance at least one works is 1−r^(−g). Label-aware selection can affect the first probability. Existence of a net circuit remains necessary. For arbitrary row lengths this distinction can be decisive.

## Fixed-pattern estimate

An ordered pattern specifies the following data before any random choices.

* In slot i the positions of the q rows split into k_i classes, each of size at least two. Each class is one point variable. Classes in the same slot require distinct values. Fix the signs too.
* Partition the row positions into ℓ nonempty tag classes. The tags themselves can be assigned in (t)_ℓ falling-factorial ways. Distinct tags need not have distinct point values.
* Write v=Σ k_i, with v≤m floor(q/2). Retain only patterns forming net circuits over the specified field. Let s=|supp u|, so 1≤s≤ℓ.

Put L=rρ and choose any integer n≥max(1,L). Write C for the event that every slot has size at most n. If Z counts available ordered realizations of this pattern including actual tags, then

    E[1_C Z] ≤ (t)_ℓ r^(−ℓ) n^(v−q+ℓ) ρ^[ℓ<q].                    (1)

The square brackets in exponents denote indicators. The expectation includes failed seeds, with zero weight for exceeding the cap. Conditioning on C would require dividing by Pr[C].

**Eliminate the tags.** Use as D the q−ℓ row differences from a reference row in each tag class to its other members. Then DH=0 and D has full row rank. The constraints on point assignments are B X=0 for B=DA. Each solution gives ℓ prescribed target values with probability r^(−ℓ). Since [A | H] has full row rank, D[A | H]=[B | 0] has rank u₀=q−ℓ. For a neutral circuit the rank would be u₀−1 since its dependence lies in the row space of D. Applying (1) to such a pattern would lose an equation.

If ℓ=q there are at most n^v assignments under C. Otherwise u₀>0. Pick a slot i with B_i nonzero and a=rank B_i≥1. This choice depends only on the pattern. Fix the random sets of all other slots. Their variables must solve the equations projected to the quotient by im B_i. This projected system has rank u₀−a, by the dimension of the sum of the column images. On the other size caps there are at most

    n^(v−k_i−(u₀−a))

assignments. Choose nonpivot values in their lists, then the pivot values are forced. Dropping distinctness and membership of forced values only enlarges this count.

**Count the remaining slot.** For a fixed compatible assignment the system B_i x=c has a specific form. A row is zero, a pin ±2 x_j=c_d or an equation ±x_j±x_k=c_d with j≠k. Draw a graph on the variables with the two-variable equations as edges. In a consistent component, propagation along a spanning tree expresses every value as ±z+constant for its root z. Pins or a cycle with reversing sign determine z uniquely since r is odd. Every other component has a freely varying root, including isolated unconstrained vertices. Inconsistent equations contribute zero. By rank-nullity there are f=k_i−a free components.

1. If a component is pinned, one particular point must be in this slot. This costs probability at most ρ. For every successful seed respecting the cap there are at most n^f choices of free roots.
2. Otherwise B_i≠0 forces an edge in a free component. As its root ranges over r possibilities, the two endpoint values are determined. Discard equal endpoints because classes in the slot must be distinct. Each remaining pair occurs with probability at most ρ². For any seed under the cap there are at most n^(f−1) choices for the other roots. The expected capped count is at most rρ² n^(f−1)≤ρ n^f.

In both steps the cap bounds the other choices **pointwise**. We never condition a membership test on another accepted point, or on the size of this slot. Its seed is independent of the other slots already fixed. Summing the resulting expectations and multiplying by the tag factor gives (1). Only one slot receives the extra factor. After projection to a quotient the other equations need no longer have the two-variable form.

## A finite probability bound

Write S(q,ℓ) for the Stirling number of the second kind and S₂(q,k) for the number of set partitions with k blocks of size at least two. Define

    K_q(n) = Σ_k S₂(q,k) n^k,
    M(q,j) = σ^(mq) K_q(n)^m / q! ·
             Σ_{ℓ=j}^{min(t,q)} S(q,ℓ) (t)_ℓ ρ^[ℓ<q] / (r^ℓ n^(q−ℓ)).

By (1), M(q,j) bounds the expected capped number of unordered net circuits on q rows with at least j tags. Summing over all formal patterns after bounding the net ones adds only nonnegative terms. Each circuit has q! orderings because its tagged rows are distinct. Every retained term before relaxing v has v−q+ℓ≥0 by rank.

For the few active tags use the [G15 minor argument](../g15/HASH.md). For q≤Q choose q−1 independent columns of A modulo r. Their signed maximal minors generate the left kernel modulo r and have integer magnitudes ≤m^((q−1)/2) by Hadamard. Some minor is nonzero modulo r even if characteristic changes the rank. Summing by tag gives lifts of projected coefficients of magnitude at most C_Q=floor(Q m^((Q−1)/2)). Every fixed nonzero vector kills the uniform target tuple with probability 1/r. For any integer j≥1 this gives

    Pr[net circuit with 2≤q≤Q]
      ≤ Pr[C fails] + (1/r) Σ_{s=1}^{min(t,j−1)} binom(t,s)(2C_Q)^s
                     + Σ_{q=2}^Q M(q,j).                         (2)

The middle term uses active support s, while M counts all ℓ tags, including zero totals. This overlap is harmless. For the actual affine family with single probability ρ, each size has variance ≤L. With n=ceil((1+1/m)L) we have Pr[C fails]≤m³/L by Chebyshev and a union bound. This last variance calculation uses the exact single probability on the full domain or a fixed smaller domain with that same rate. The general assumptions in (1) alone need not give this variance bound.

## Consequences

Let R=r^(1/m), take the unsigned affine threshold L in [R,R+1) when R≥10m, and t≤c m R for constant c. The same power calculation works with σ=2 and the stated slot caps, or with constant-factor sizes and vanishing cap tail. Each pattern in (1) contributes at most a prefactor times R^e, where

    e = m floor(q/2) − q − (m−2)ℓ − (m−1)[ℓ<q]
      = (m−2)(floor(q/2)−ℓ) − (q mod 2) − (m−1)[ℓ<q].           (3)

For m≥3, if ℓ≥floor(q/2)−1 this is at most −1, including ℓ=q. At six rows the exponents for ℓ=2,3,4,5,6 are −1, 1−m, 3−2m, 5−3m, 6−3m. A single active tag would require a zero target. In unsigned rows a single tag is always neutral since summing a slot gives Σλ_i=0. At m=2 the repeated-tag terms have negative exponents for every fixed q, while distinct-tag collisions already occur on the square-root scale.

**Growing range.** For m≥3, choose Q=2m+3 and j=m in (2). Every ℓ≥m satisfies the preceding condition for q≤Q. There are at most q^(q(m+1)) σ^(mq) ordered patterns at q, and the factors from n=O(R), L=O(R) and t≤cmR contribute at most exp(O(mq log(2m))). Hence the last sum is at most exp(O(m² log(2m)))/R. The same estimate holds for the middle sum since t^(m−1)/r≤(cm)^(m−1)/R and log C_Q=O(m log(2m)). Therefore

    m³ log(2m) = o(log r)  implies  Pr[any net circuit of ≤2m+3 rows] = o(1).

This includes fixed m≥3 and the slowly growing arity in the published construction. For lengths up to any Q with mQ log(2mQ)=o(log R), the bound from (3) still rules out all circuits with ℓ≥floor(q/2)−1, including lengths above 2m+3. The argument for the remaining tag counts stops at q=2m+4, ℓ=m, s=m, where (3) gives m−3. This is a gap in the estimate. Existence of such patterns at appreciable frequency is open here. For fixed m and t=o(R), the minor term also removes s=m for fixed Q, extending the full conclusion to Q=2m+5.

**More draws for the six-row question.** For fixed m≥2 put β=min(m/2,(m+2)/3). At t=o(R^β), the probability of any net circuit through six rows is o(1). Indeed s≤2 is covered by O((t+t²)/r). For ℓ≥3 at q=6 replace e by e+(β−1)ℓ. Each resulting exponent is nonpositive and the little-o in t gives decay. For q=4,5 the [two-point bound](../g15/HASH.md) applies, giving O_m(t^q r^(floor(q/2)−q)), which vanishes. Three rows cannot form a circuit. Each slot would use only one column, and projection of their two-dimensional span to two pivot coordinates would give at most two sign directions. Thus m=3 or 4 permits every t=o(√r) in this short-circuit result. For larger fixed m the sufficient condition is t=o(r^((m+2)/(3m))). No matching threshold is asserted.

**Finite examples.** [Exact integer envelopes](audit.txt) use 2^(b−1)≤r<2^b, unsigned rows and t≤c m R. For b=256, m=3, c=256, the bound through nine rows is at most 2^−27. For b=256, m=4, c=1 it is at most 2^−13 through eleven rows. Increasing c to 256 in the latter example makes the estimate vacuous. For b=4096, m=8, c=256 the envelope through nineteen rows is at most 2^−218. These are upper bounds on mathematical event probabilities, independent of any particular curve or implementation. [Code](audit.py) uses the lower r bound in denominators and upper R in numerators, replacing n only after recombining powers in each retained term.

Nothing in this argument rules out a long circuit, a merged column model, correlated targets, a deliberately selected library of exceptional seeds, or an algorithm outside the labelled slot model.
