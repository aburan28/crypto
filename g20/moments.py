"""Exact seed law, independent same-sum pair count and adverse codes."""
from collections import Counter, defaultdict
from fractions import Fraction as Rat
from itertools import permutations, product
from math import comb, factorial, prod
from panel20 import Curve, Pool, key, merged
from families import controls, weights


def experiment():
    E = Curve(5,2,1,7)
    r,m,H,w,K = E.r,3,17,7,4
    xcode = [key(E,P) for P in E.points]
    color = [x % K for x in xcode]
    rho = Rat(w,H)
    L = r*rho
    pair = Rat(w*(w-1),H*(H-1))
    counts = {():1}
    for k in range(K):
        c = Counter(tuple(i for i,x in enumerate(xcode) if color[i]==k and (a*x+b)%H < w)
                    for a in range(1,H) for b in range(H))
        counts = {u+v:n*s for u,n in counts.items() for v,s in c.items()}
    total = sum(counts.values())
    assert total == (H*(H-1))**K
    ts = [u for u in permutations(range(r),m) if len({color[j] for j in u}) == m]
    alpha = Rat(len(ts),r**m)
    assert sum(len(t)*v for t,v in counts.items()) == L*total
    print('r m H w K seed_arrays accepted_sets alpha',r,m,H,w,K,total,len(counts),alpha)
    eta = sum(comb(m,j)**2*factorial(j)/L**j for j in range(m+1))
    chain = tuple(weights(m,2,c) for c in controls(m,2))
    mixed = chain+((1,1,1),(1,1,2),(1,2,6))
    for family in (chain,mixed):
        F = sum(Rat(1,prod(map(factorial,Counter(a).values()))) for a in family)
        x = L**m*F/r
        # First oracle computes actual public sums, retaining orbit keys.
        sums = {}
        for a,u in product(family,ts):
            y = None
            for j,z in zip(u,a):
                for _ in range(z):
                    y = E.plus(y,E.points[j])
            v = merged(u,a,r,r)
            assert y == E.points[sum(i*z for i,z in enumerate(v))%r]
            sums[v] = y
        assert len(sums)==len(ts)*F
        by_support = defaultdict(list)
        for v,y in sums.items():
            by_support[frozenset(i for i,z in enumerate(v) if z)].append(y)
        Y = Y2 = Z = C = Rat(0)
        for members,n in counts.items():
            cnt = Counter(y for s,ys in by_support.items() if s.issubset(members) for y in ys)
            p = Rat(n,total)
            q = Rat(cnt.total(),r)
            Y += p*q
            Y2 += p*q*q
            Z += p*sum(z*z for z in cnt.values())/r
            C += p*len(cnt)/r
            if family == chain:
                table = Pool(E,members,[color[i] for i in members],m,2)
                assert cnt == {y:len(vs) for y,vs in table.fibers.items()}
        assert Y == alpha*x and Y2 <= eta*x*x and Z <= Y+eta*x*x
        # Second oracle works with supports and all assignments in Z/r.
        rows = {}
        for u in ts:
            if tuple(sorted(u)) != u:
                continue
            for a in family:
                for perm in set(permutations(a)):
                    rows[u,perm] = sum(i*z for i,z in zip(u,perm))%r
        assert len(rows) == len(sums)
        joint = {}
        pairs = equal = same_support = 0
        for (u,a),s in rows.items():
            for (v,b),y in rows.items():
                S = frozenset(u+v)
                if S not in joint:
                    c = Counter(color[i] for i in S)
                    assert max(c.values()) <= 2
                    joint[S] = prod(rho if z==1 else pair for z in c.values())
                p = joint[S]
                pairs += p
                if s == y:
                    equal += p
                    same_support += u==v and a!=b
        assert (Y2,Z)==(pairs/r**2,equal/r)
        print('F rows same_support_equal_offdiag',F,len(rows),same_support,
              'EY EY2 EZ EC',Y,Y2,Z,C)


def adverse():
    r,H,K = 7,29,4
    codes = tuple(i*K for i in range(r))
    collapsed = [x%K for x in codes]
    assert len(set(collapsed)) == 1 and max(codes)<H
    counts = Counter()
    for a in range(1,H):
        for b in range(H):
            buckets = [(a*x+b)%H%K for x in codes]
            counts[sum(len({buckets[i] for i in seq}) == 3 for seq in permutations(range(r),3))] += 1
    assert counts.total()==H*(H-1)
    alpha = Rat(sum(k*n for k,n in counts.items()),r**3*counts.total())
    assert alpha>0
    print('collapsed m=3 low-bit alpha 0 affine prehash alpha',alpha,'hist',sorted(counts.items()))


if __name__ == '__main__':
    experiment()
    adverse()
