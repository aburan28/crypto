# Prime-field smoothness: quadratic-twist parity and closed-point census

Run 4. Follow-up to merged #6207, #6225, #6254 and #6279 (all four states checked). Elementary mathematical correctness audit, not a new algorithm.

## Scope and prior evidence

Read the charter and all three preceding notes on main: [representation](prime-field-smoothness-invariance.md), [linear fibers](prime-field-smoothness-fiber-support.md), [residue degrees](prime-field-smoothness-residue-degree.md). The last note proves a factor-of-two bound on pullback support degree. This note shows that even with the *same base polynomial and coordinates*, fiber splitting depends on the quadratic cover and the parity of the residue degree. A bounded repository PR search for smoothness and twist found no matching audit; not a comprehensive code search.

## Proven: twist parity

Let p>3, f=x^3+Ax+B squarefree, and c a nonsquare in F_p*. Compare the smooth projective models E: y^2=f(x) and E': y^2=c f(x), with their unique rational points at infinity. They are quadratic twists, with the same x-coordinate on the base line (over F_{p^2}, scale y by sqrt(c)). For a monic irreducible h of degree d, set K=F_p[x]/(h), r=f mod h.

If r=0, both fibers are ramified. Otherwise the square class of c in K is (-1)^d, since c^((p^d-1)/2)=(c^((p-1)/2))^(1+p+...+p^(d-1))=(-1)^d. Thus:

* d odd: split and inert fibers are interchanged, ramified fibers unchanged.
* d even: all fiber types are unchanged.

For odd d and r nonzero the maximum closed-point support degree is d on one model and 2d on the other. For even d it agrees. This is not a statement about isomorphism invariance over F_p: the twist need only be isomorphic over the quadratic extension. Integer and polynomial smoothness of the base labels are exactly unchanged in this comparison. The full fiber minus 2d times infinity is principal on each curve, by the previous note.

## Proven: degree-two census consistency identity

Write s_j, r_j, i_j for counts of split, ramified, and inert monic irreducible base polynomials of degree j. Let N_j=#E(F_{p^j}). Then
`N_1=1+2s_1+r_1` and
`N_2=N_1+2(2s_2+r_2+i_1)`.
The second formula counts degree-two closed points: two over each split quadratic, one over each ramified quadratic, and one over each inert linear polynomial. Every degree-two point gives precisely two additional geometric points over F_{p^2}; infinity is already counted in N_1. No independent random-root assumption is needed. In particular the degree-two census is not interchangeable with counts of degree-two base polynomials alone.

## Executed exact toy check

Use p=5, f=x^3+2x, c=2. Nonsingularity follows from squarefreeness (f has distinct roots in its splitting field); 2 is a nonsquare modulo 5. Exhaust all five linear and 25 monic quadratic base polynomials, retaining the ten irreducible quadratics. Independently enumerate points over F_5 and F_25, using F_25=F_5[t]/(t^2-2).

| Degree | E split/ramified/inert | E' split/ramified/inert |
|---|---|---|
| 1 | 0 / 1 / 4 | 4 / 1 / 0 |
| 2 | 2 / 1 / 7 | 2 / 1 / 7 |

| Model | N_1 | N_2 |
|---|---:|---:|
| E | 2 | 20 |
| E' | 10 | 20 |

All 15 retained fibers passed parity assertions, and both independently enumerated point counts passed the census identity. In degree one, the same five linear polynomials give one versus five fibers with degree-one support; all five polynomials are degree-one smooth. This is exact for one toy pair, not a probability estimate.

Reproduce with Python 3 standard library (executed; Rust compiler unavailable):
```python
from itertools import product
from collections import Counter
p=5
counts={}
for d in (1,2):
    c=Counter()
    for a in range(p):
        for b in (range(p) if d==2 else [0]):
            if d==1:
                r=(a**3+2*a)%p
                roots=lambda r:sum(y*y%p==r for y in range(p))
                c[roots(r),roots(2*r%p)]+=1
            else:
                if any((x*x+a*x+b)%p==0 for x in range(p)):continue
                r=(a*b%p,(a*a-b+2)%p)
                def roots(r):return sum(((i*i-b*j*j)%p,(2*i*j-a*j*j)%p)==r for i,j in product(range(p),repeat=2))
                c[roots(r),roots(tuple(2*x%p for x in r))]+=1
    counts[d]=c
    assert sum(c.values())==[0,5,10][d]
    assert all(b==(2-a if d==1 else a) for a,b in c)
    print(d, sorted(c.items()))
K=list(product(range(p),repeat=2))
def mul(x,y):return ((x[0]*y[0]+2*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
def f(x):return tuple((a+2*b)%p for a,b in zip(mul(mul(x,x),x),x))
for index,k in enumerate((1,2)):
    n1=1+sum(y*y%p==k*(x**3+2*x)%p for x,y in product(range(p),repeat=2))
    n2=1+sum(mul(y,y)==tuple(k*a%p for a in f(x)) for x,y in product(K,repeat=2))
    i1=sum(v for pair,v in counts[1].items() if pair[index]==0)
    s2=sum(v for pair,v in counts[2].items() if pair[index]==2)
    r2=sum(v for pair,v in counts[2].items() if pair[index]==1)
    assert n2==n1+2*(i1+2*s2+r2)
    print(k,n1,n2)
```

Output:
```
1 [((0, 2), 4), ((1, 1), 1)]
2 [((0, 0), 7), ((1, 1), 1), ((2, 2), 2)]
1 2 20
2 10 20
```

## Literature and limitations

* P. Gaudry, An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves (2000), https://doi.org/10.1007/3-540-45539-6_2 . Section 2.2, Definitions 2–4 and Propositions 2–3, inspected in the indexed original paper text at https://scispace.com/papers/an-algorithm-for-solving-the-discrete-log-problem-on-3dof9vd72e . Smoothness there concerns prime support of valid divisor representations, not arbitrary base labels.
* J. E. Cremona and A. V. Sutherland, On a theorem of Mestre and Schoof (2008 preprint), https://arxiv.org/abs/0901.0120 . Author abstract inspected; a point-counting application of quadratic twists, not an index-calculus complexity result. The parity proof here is elementary and independent of their theorem.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked; its asymptotic negative conclusion concerns the specific rational lifting construction analyzed, not every conceivable integer smoothness approach.

Proofs: twist parity and census identity. Negative result: base labels alone cannot determine pullback support at a fixed threshold across quadratic covers. Empirical observation: exact small census and independent point counts. No new conjecture, untested algorithm, performance claim or universal impossibility theorem. No CI or deployed curve or real key. Literature verification limited to original abstracts and indexed passages, not full proof review.
