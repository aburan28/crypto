"""Actual affine hashing of toy compressed point codes. No random-row proxy."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from fibers import Curve


def key(E,P):
    return 2*E.p if P is None else 2*P[0]+(P[1]&1)


def main(tau):
    E = Curve(7,1,1,5)
    r,h = E.r,17
    print("threshold",tau)
    rho = F(tau,h)
    enc = [key(E,P) for P in E.points]
    assert len(set(enc))==r and max(enc)<h
    bases = Counter(tuple(i for i,x in enumerate(enc) if (a*x+b)%h<tau)
                    for a in range(1,h) for b in range(h))
    N = h*(h-1)
    assert sum(bases.values())==N
    for j in (1,2,3):
        probs = [F(sum(n for s,n in bases.items() if set(pair)<=set(s)),N)
                 for pair in combinations(range(r),j)]
        print('points',j,'range',str(min(probs)),str(max(probs)),'rho^j',str(rho**j))
        if j==1:
            assert set(probs)=={rho}
        if j==2:
            assert set(probs)=={F(tau*(tau-1),h*(h-1))}
        if j==3:
            assert (max(probs)>rho**3) == (tau==3)
    # In two unsigned slots every four-row circuit is a rectangle.
    # Enumerate all three-target streams. Each vertex of the rectangle
    # must have a compatible tag, and its signed tag totals must be nonzero.
    t = 3
    hit = total = 0
    for (xs,c),(ys,d) in product(bases.items(),repeat=2):
        rect = []
        for x in combinations(xs,2):
            for y in combinations(ys,2):
                z = tuple((a+b)%r for a in x for b in y)
                assert len(set(z))>=3
                rect.append(z)
        if not rect:
            continue
        for stream in product(range(r),repeat=t):
            count = 0
            options = [[j for j,b in enumerate(stream) if b==a] for a in range(r)]
            for z in rect:
                for labels in product(*(options[x] for x in z)):
                    assert any(sum(s for i,s in zip(labels,(1,-1,-1,1)) if i==j)
                               % r for j in range(t))
                    count += 1
            total += c*d*count
            hit += c*d*bool(count)
    expected = F(total,N*N*r**t)
    L = r*rho
    upper = (t**4)*(L+3*L**2)**2/(24*r**4)
    # Independent exact count by differences. For every unordered pair
    # in slot one there are r matching unoriented pairs in slot two.
    # With three distinct targets exactly 3! streams cover that rectangle.
    independent = F(r*(r-1)//2*r*6,r**3)*F(tau*(tau-1),h*(h-1))**2
    assert 0 < expected == independent <= upper
    print('two slots, all',N*N*r**t,'seed/stream triples, q=4 net circuit',
          'presence',str(F(hit,N*N*r**t)), 'mean', str(expected), 'bound',str(upper))


if __name__=='__main__':
    main(7)
    main(3)
