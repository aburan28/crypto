# Prime-field smoothness: exact support-size TV loss criterion

Run 17, 2026-12-01. Follow-up to merged #6207 and #6424 (states verified). Read the current main charter, full support-separation, occupancy-window, squarefree-threshold, ordered-law and discrepancy notes, and bounded PR summaries. Searches for support-size sufficiency, factorial threshold, conditional multiplicity and occupancy found no duplicate hourly continuation. Not a comprehensive novelty audit.

## Proven: exact finite criterion for loss under support-size projection

Use the abstract laws of Runs 14–16, on size-d multisets of s labels with 2<=d<=s. O is independent uniform draws with order forgotten, M is uniform multisets. Let K count occupied labels, B=binom(s+d-1,d), and A=d! B/s^d. For an atom with positive multiplicities m_i, O/M=A/product_i(m_i!). Let a=floor(d/k), r=d-ak for each k=1,...,d, and set

    L_k=(a!)^(k-r) ((a+1)!)^r,
    U_k=(d-k+1)!.

Then TV(O_K,M_K)=TV(O,M) if and only if there is no k with L_k < A < U_k. Strict inequalities matter: a zero difference does not cause cancellation.

Proof: within K=k, the product of multiplicity factorials is minimized by the balanced profile (a repeated k-r times and a+1 repeated r times). Indeed transferring one unit from x to y when x>=y+2 multiplies the product by (y+1)/x<1. Conversely the maximum is attained by concentrating excess in one part and keeping the others one: moving a unit from a part y>=2 to a largest part x>=y multiplies the product by (x+1)/y>1. Both extrema are feasible since s>=d. For each k the contribution to full TV is half the sum of absolute atom differences; the projected contribution is half the absolute sum. These agree exactly when the differences in that fiber do not have both signs. The extrema and the likelihood ratio give the stated necessary and sufficient condition. This is a finite criterion, not a claim that K identifies either probability law or preserves other divergences.

## Proven: conditional multiplicity bias and a minimal-degree counterexample

For d>=3 and k=d-2, there are only two profiles: one triple or two doubles (the latter absent if k=1). Conditional on K=k the triple probabilities are

    M(triple | K=k)=2/(k+1),
    O(triple | K=k)=4/(3k+1).

Proof: on each fixed support the two profile counts are k and binom(k,2). The M weights per atom are equal, while O weights are proportional to 1/6 and 1/4 respectively. The same count holds on every support. The conditional TV is therefore exactly 2(k-1)/((k+1)(3k+1)), since both laws are uniform within each profile conditional on K. The distributions differ for every k>=2, even though their *unconditional* TV can sometimes be preserved by K.

In the range d<=s, d<=4 always has support-size TV equality: for d<=3 each support has a single profile; for d=4 only k=2 has differing products (4 and 6), and A<=105/32<4. At s=d=5, A=3024/625 lies strictly between 4 and 6 for k=3. Hence this is a minimal-degree counterexample in the stated range. Full TV=8023/26250, projected TV=2271/8750, lost TV=121/2625 (about 4.61 percentage points). The conditional triple probabilities in that fiber are 1/2 and 2/5 respectively. Support-size histograms are not universally lossless even for these two specific laws. No priority claim.

## Executed synthetic validation

Python 3.13.5 standard library (rustc not on PATH). Direct exhaustive tuple and multiset enumeration with exact rational arithmetic: 30 cases, 1,094,950 tuples, 10,944 multisets, 110 support fibers. All assertions passed; four cases exhibit strict loss. The direct signed differences were computed independently of the extremal criterion.

| s | d | Full TV | Support TV | Lost TV | Mixed-sign support |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 319/1120 | 319/1120 | 0 | none |
| 5 | 5 | 8023/26250 | 2271/8750 | 121/2625 | 3 |
| 7 | 6 | 373759/1109262 | 11033/33614 | 4835/554631 | 4 |
| 8 | 6 | 176029/540672 | 680799/2342912 | 61495/1757184 | 4 |
| 9 | 6 | 864430/2814669 | 852298/2814669 | 1348/312741 | 4 |

Reproduce (executed):

~~~python
from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb, factorial, prod
from fractions import Fraction as F
cases=tuples=multisets=loss=checks=0
for s in range(2,10):
    for d in range(2,min(s,6)+1):
        O=Counter(tuple(sorted(t)) for t in product(range(s),repeat=d))
        B=comb(s+d-1,d); A=F(factorial(d)*B,s**d)
        delta=[F(0)]*(d+1); absolute=delta.copy()
        sizes=Counter(); triple_o=triple_m=0
        for t in combinations_with_replacement(range(s),d):
            v=list(Counter(t).values()); k=len(v)
            assert O[t]*prod(factorial(j) for j in v)==factorial(d)
            x=F(O[t],s**d)-F(1,B)
            delta[k]+=x; absolute[k]+=abs(x); sizes[k]+=O[t]
            if k==d-2 and max(v)==3:
                triple_o+=O[t]; triple_m+=1
        tv=sum(absolute)/2; projected=sum(map(abs,delta))/2
        strict=[]
        for k in range(1,d+1):
            a,r=divmod(d,k)
            low=factorial(a)**(k-r)*factorial(a+1)**r
            high=factorial(d-k+1)
            assert (absolute[k]>abs(delta[k]))==(low<A<high)
            if low<A<high: strict.append(k)
            checks+=1
        assert (tv>projected)==bool(strict)
        if d>=3:
            k=d-2
            assert F(triple_o,sizes[k])==F(4,3*k+1)
            assert F(triple_m,comb(s,k)*comb(d-1,k-1))==F(2,k+1)
        if strict or (s,d)==(4,4): print(s,d,str(A),str(tv),str(projected),str(tv-projected),strict)
        cases+=1; tuples+=s**d; multisets+=B; loss+=bool(strict)
print('cases,tuples,multisets,strict,fibers',cases,tuples,multisets,loss,checks)
~~~

## Original literature and barriers

* S. Janson (2012), [Simply generated trees, conditioned Galton–Watson trees, random allocations and condensation](https://arxiv.org/abs/1112.0510), original author abstract and indexed author-copy Example 12.1 verified; Example 12.2 also checked in a text mirror. These identify the classical Maxwell–Boltzmann and Bose–Einstein allocation weights 1/j! and 1, respectively. Those weights are prior art; the finite projection criterion here follows directly from them.
* B. O'Neill (2021), [The Classical Occupancy Distribution: Computation and Approximation](https://doi.org/10.1080/00031305.2019.1699445), original abstract checked: support-size distributions and moments for independent allocation.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), original publisher abstract checked: asymptotic negative result for the studied rational-lifting procedure due to relation coefficient bounds, not a universal impossibility theorem.
* A. Enge, P. Gaudry, E. Thome (2009 preprint), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177), original introduction inspected: heuristic subexponential bound in specified growing-genus families, with restrictions on field growth and model degrees. Section 2 explicitly requires inertia-degree-one support for the norm-smoothness equivalence discussed there. No general prime-field genus-one consequence.
* P.-J. Spaenlehauer (October 23, 2026), [Deterministic Root-Finding over Finite Fields with Elliptic Curves](https://arxiv.org/abs/2610.32508), author abstract checked: concerns smoothness of group orders in a root-finding setting, not a divisor-support smoothness theorem or new elliptic discrete-log complexity result. The existence/construction of the desired preprocessing data at the conjectured smoothness scale is not established by the abstract. Bounded recent search, not comprehensive.

Integer smoothness concerns prime factors of integers; polynomial smoothness concerns irreducible factor degrees over a specified field; divisor smoothness concerns residue degrees of actual geometric closed points. The present note is a statistical diagnostic audit on abstract labels only; none of these three predicates is interchangeable and none is shown to obey either law in actual geometric samples. In genus one, a rational divisor class has a degree-one representative, but that does not answer a restricted-support question.

Evidence labels: elementary proofs, proven negative result, executed exact finite validation; no conjecture or new cryptanalytic technique. Untested: external replication, geometric sampling, arbitrary nonuniform laws, other divergences and repository CI. No deployed curves, keys, solver modifications, runtime claim or automatic merge.
