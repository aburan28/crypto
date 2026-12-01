# Prime-field smoothness: sampling-space discrepancy and information loss

Run 13, 2026-12-01. Follow-up to merged charter #6207 and merged #6400 (states verified). Read the charter and prior-result sections of all twelve previous notes: invariance, fiber-support, residue-degree, twist-parity, class-fibers, degree3, uniformity, zeta-limit, squarefree, affine-multisets, discrepancy, ordered-law. The last two full notes quantify discrepancy in the **class** distribution. This note separates that from discrepancy in the underlying sampling law. Bounded PR-title searches for multiplicity profile, sampling/collision, smoothness/coupling, ordered/multiset and open smoothness work found no duplicate continuation. Not comprehensive novelty clearance.

## Proven: exact sample-space discrepancy

Let D be a finite alphabet of s>=2 labels and 1<=d<=s. Use the common sample space of multisets of size d on D. Define O as independent uniform ordered draws with the order forgotten, M as a uniform multiset, and S as a uniform d-element subset (regarded as a multiset). Let B=binom(s+d-1,d). For a partition lambda=(lambda_1,...,lambda_l) of d into l<=s positive parts, let m_j count the parts of size j. Then

    w(lambda)=d!/product_i(lambda_i!)
    a(lambda)=(s)_l/product_j(m_j!)
    TV(O,M)=1/2 sum_lambda a(lambda)*abs(w(lambda)/s^d - 1/B)

where (s)_l is the falling factorial. Proof: each multiset with that multiplicity profile has w distinct orderings and hence probability w/s^d under O, versus 1/B under M. Choose l distinct labels and assign multiplicities; permuting equal parts does not change the multiset, so a counts the multisets with that profile. Sum the absolute differences. This formula concerns the sampling space, not the distribution of sums.

## Proven: common squarefree conditioning

Conditioning either O or M on having no repeated label gives S. For any probability P, TV(P,P conditioned on A)=1-P(A) when P(A)>0 (subtract the probabilities inside and outside A). Consequently

    TV(O,S)=1-(s)_d/s^d
    TV(M,S)=1-binom(s,d)/B
    TV(O,M)<=TV(M,S).

For the last inequality use TV(P,Q)=1-sum_x min(P(x),Q(x)). On the squarefree slice, O assigns d!/s^d per sample and M assigns 1/B; the former is at least the latter since d!B=s(s+1)...(s+d-1)>=s^d. Their common mass is therefore at least the M probability of the squarefree slice. This is an elementary finite probability identity, not a new sampling theorem or algorithm.

## Proven: information loss under class projection

For any deterministic summary f, the triangle inequality gives TV(f_*P,f_*Q)<=TV(P,Q); equality holds iff in each fiber all nonzero signed differences P(x)-Q(x) have the same sign. In particular, a uniform class histogram does not certify a uniform distribution of underlying effective representatives. On the full abstract cyclic group C5 at degree 4, the independent ordered and uniform multiset class distributions are both exactly uniform (translation or earlier full-support criterion), yet their sample-space TV is 67/250. Thus testing only class histograms can entirely miss a 26.8% sampling-law discrepancy. This does not mean that either law is intrinsically incorrect: the intended sampling measure must be specified.

## Executed exact synthetic validation

Python 3.13.5 standard library; rustc not on PATH. Seven abstract finite abelian groups, full and identity-excluded support, d=1..min(s,5). Enumerated ordered draws independently of the partition formula, and enumerated multisets and subsets explicitly. All assertions passed: 61 cases, 251,593 ordered tuples, 9,125 multisets, 1,532 subsets. In 44 cases projection strictly reduced positive O-versus-M TV; in 16 it reduced it to zero. These are finite census observations, not probability estimates. No geometric realization assumed.

Reproduce with the executed script:

~~~python
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from math import comb, factorial, prod, perm


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for k in range(lo, n+1):
        for rest in partitions(n-k, k):
            yield (k,) + rest


def tv(a, b):
    return sum(abs(a.get(k, 0)-b.get(k, 0)) for k in a.keys() | b.keys()) / 2

cases = tuples = multisets = subsets = strict = zero = 0
for mod in [(3,), (5,), (7,), (8,), (2,2), (2,4), (3,3)]:
    G = list(product(*(range(m) for m in mod)))
    for affine in (False, True):
        D = G[int(affine):]
        s = len(D)
        for d in range(1,min(s,5)+1):
            A = Counter(tuple(sorted(xs)) for xs in product(range(s),repeat=d))
            M = {xs: F(1,comb(s+d-1,d)) for xs in combinations_with_replacement(range(s),d)}
            S = {xs: F(1,comb(s,d)) for xs in combinations(range(s),d)}
            O = {xs:F(w,s**d) for xs,w in A.items()}
            assert sum(O.values()) == sum(M.values()) == sum(S.values()) == 1
            B = comb(s+d-1,d)
            predicted = F(0); profiles = 0
            for lam in partitions(d):
                if len(lam)>s: continue
                count = perm(s,len(lam))//prod(factorial(v) for v in Counter(lam).values())
                w = factorial(d)//prod(factorial(v) for v in lam)
                predicted += count*abs(F(w,s**d)-F(1,B))/2
                profiles += count
            assert profiles == B
            assert tv(O,M) == predicted
            assert tv(O,S) == 1-F(perm(s,d),s**d)
            assert tv(M,S) == 1-F(comb(s,d),B)
            assert tv(O,M) <= tv(M,S)
            def push(P):
                out = Counter()
                for xs,w in P.items():
                    t = tuple(sum(D[x][i] for x in xs)%m for i,m in enumerate(mod))
                    out[t] += w
                return out
            a,b,c = map(push,(O,M,S))
            assert all(tv(x,y)<=tv(X,Y) for x,y,X,Y in [(a,b,O,M),(a,c,O,S),(b,c,M,S)])
            if predicted>0:
                strict += tv(a,b)<predicted
                zero += tv(a,b)==0
            if mod in [(5,), (7,), (2,4)] and d in (2,4) and not affine:
                print(mod,d,'sample',predicted,'class',tv(a,b),'O/S',tv(O,S),'M/S',tv(M,S))
            cases+=1; tuples+=s**d; multisets+=B; subsets+=len(S)
print('cases,tuples,multisets,subsets,strict,zero',cases,tuples,multisets,subsets,strict,zero)
~~~

Output:

~~~
(5,) 2 sample 2/15 class 0 O/S 1/5 M/S 1/3
(5,) 4 sample 67/250 class 0 O/S 101/125 M/S 13/14
(7,) 2 sample 3/28 class 0 O/S 1/7 M/S 1/4
(7,) 4 sample 214/1029 class 0 O/S 223/343 M/S 5/6
(2, 4) 2 sample 7/72 class 1/12 O/S 1/8 M/S 2/9
(2, 4) 4 sample 1673/8448 class 1/44 O/S 151/256 M/S 26/33
cases,tuples,multisets,subsets,strict,zero 61 251593 9125 1532 44 16
~~~

## Original literature and scope

* A. J. Stam (1978), [Distance between sampling with and without replacement](https://doi.org/10.1111/j.1467-9574.1978.tb01387.x), original publisher abstract verified. Classical L1 bounds for sample compositions; uniform multiset sampling is a different law from sampling without replacement.
* M. Kosters (2013), [The subset sum problem for finite abelian groups](https://arxiv.org/abs/1112.6294), original author abstract verified; established fixed-size subset counts.
* A. Muratovic-Ribic and Q. Wang (2015), [The multisubset sum problem for finite abelian groups](https://doi.org/10.26493/1855-3974.566.0da), original journal abstract verified; established multisubset counts.
* P. Gaudry (2000), [An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves](https://doi.org/10.1007/3-540-45539-6_2), bibliographic metadata and indexed author text on divisor smoothness checked, direct original PDF access denied in this run. The charter's earlier representation note already distinguishes smoothness of integer labels, polynomial factors, and closed-point divisor support. This note changes none of those definitions.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), indexed original publisher abstract verified. The negative asymptotic conclusion concerns the particular rational lifting construction; not a general impossibility theorem.

Evidence labels: proven elementary identities, proven information-loss counterexample and executed finite synthetic observations. No conjectures or claims of literature-wide novelty. Untested: external replication, geometric sampling, repository CI, implications for relation independence or complexity. The experiments examine only abstract full or identity-excluded support and do not propose a reduced factor base, attack, or speedup. No deployed curves, real keys or automatic merge.
