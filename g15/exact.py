"""Target-conditioned policies on small coordinate slots, using explicit subspaces."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
from fibers import Curve,Table,abscissas,run,rank,netrank


def add(S,v,r):
    return frozenset(tuple((x+a*y)%r for x,y in zip(w,v))
                     for w in S for a in range(r))


def dp(T):
    # No elimination here. States contain every vector of the subspace.
    r = T.E.r
    fibers = list(T.fibers.values())
    reached = len(fibers)
    @lru_cache(None)
    def values(S):
        result = [F(r,reached)]*3
        for options in fibers:
            cont = []
            for v in options:
                if tuple(x%r for x in v) in S:
                    cont.append([F(0)]*3)
                else:
                    cont.append(values(add(S,v,r)))
            result[0] += cont[0][0]/reached
            result[1] += sum(x[1] for x in cont)/(len(cont)*reached)
            result[2] += min(x[2] for x in cont)/reached
        return result
    x = values(frozenset({(0,)*T.d}))
    assert x[2]<=min(x[:2])
    print('order',r,'widths',T.sizes,'sizes of fibers',sorted(map(len,fibers)),
          'E attempts first,uniform,optimal',*(str(a) for a in x),'states',values.cache_info().currsize)
    return x


def brute_choice(T,t):
    r = T.E.r
    hist = Counter()
    calls = 0
    for seq in product(T.E.points,repeat=t):
        choices = [T.fibers[p] for p in seq if p in T.fibers]
        possible = False
        for rows in product(*choices):
            calls += 1
            space = {(0,)*T.d}
            for v in rows:
                space = add(space,v,r)
            dep = len(space) < r**len(rows)
            assert dep == (rank(rows,r)<len(rows))
            possible |= dep
        f = run(T,seq,'first')[0]
        a = run(T,seq,'reuse')[0]
        u = run(T,seq,'all')[0]
        assert max(f,a) <= possible <= u
        hist.update({'first':f,'reuse':a,'offline':int(possible),'all':u})
    print('sequences',r**t,'one-per-target choices',calls,'net hit counts',dict(hist))
    return hist


def brute_tags(T,t):
    r = T.E.r
    h = Counter()
    for seq in product(T.E.points,repeat=t):
        rows = []
        labels = []
        for i,x in enumerate(seq):
            for v in T.fibers.get(x,()):
                rows.append(v)
                labels.append(i)
        h['assignments'] += r**len(rows)
        projected = set()
        for c in product(range(r),repeat=len(rows)):
            if any(sum(a*v[i] for a,v in zip(c,rows))%r for i in range(T.d)):
                continue
            u = tuple(sum(a for a,j in zip(c,labels) if i==j)%r for i in range(t))
            projected.add(u)
        g = netrank(rows,labels,t,r)
        assert len(projected) == r**g and run(T,seq,'all')[0] == (g>0)
        h['nontrivial'] += int(g>0)
        h['neutral only'] += int(len(rows)>rank(rows,r) and not g)
        # Conditional on targets, independently exhaust all denominator labels.
        good = sum(any(sum(a*x for a,x in zip(c,b))%r for c in projected)
                   for b in product(range(r),repeat=t))
        assert good == r**t-r**(t-g)
        h['good'] += good
    print('all rows and denominators r',r,'targets',t,
          'labelled pairs of sequences',r**(2*t),dict(h))
    return h


def controls():
    r = 5
    a,b = (1,1),(1,-1)
    assert rank([a,b],r)==2 and rank([a,b],2)==1
    assert netrank([a,a],[0,0],1,r)==0
    assert netrank([a,a],[0,1],2,r)==1
    assert netrank([a,(-1,-1)],[0,0],1,r)==1  # feasible only at zero target
    assert netrank([(0,0)],[0],1,r)==1
    assert rank([(1,0,-1,0)],r)==1  # distinct slots, equal point
    # Same slot merge would cancel these formal coefficients completely.
    assert rank([(1-1,0)],r)==0
    print('controls passed: opposite sign, characteristic two, repeated, zero, merged slots')


if __name__ == '__main__':
    controls()
    E = Curve(7,1,1,5)
    X = abscissas(E)
    A = Table(E,[X,X[:1]])
    dp(A)
    brute_choice(A,3)
    brute_tags(A,2)
    Z = Table(E,[X[:1],X[:1]])
    assert brute_tags(Z,2)['good'] == 264
    E = Curve(5,2,1,7)
    X = abscissas(E)
    B = Table(E,[X[:1],X[1:2]])
    assert len(B.fibers) < E.r
    neutral = brute_tags(Table(E,[X[:2]]*4,signed=False),1)
    assert neutral['neutral only'] and not neutral['good']
    dp(B)
    brute_choice(B,3)
    brute_tags(B,2)
    E = Curve(11,1,6,13)
    X = abscissas(E)
    C = Table(E,[X[:2],X[2:4]])
    opt = dp(C)
    assert opt[2]<opt[0]<opt[1]
    assert brute_choice(C,3)['offline'] > 0
