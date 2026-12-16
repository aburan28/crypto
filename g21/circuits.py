"""Count every minimal dependence on every ordered two-draw stream of one list."""
from collections import Counter
from itertools import combinations, product
from common import Curve, Pool, key, netrank


def kernel(A,r,n):
    # Eliminate while retaining exact operations on row labels.
    q = len(A)
    a = [list(v)+[int(i==j) for j in range(q)] for i,v in enumerate(A)]
    h = 0
    for j in range(n):
        i = next((i for i in range(h,q) if a[i][j]),None)
        if i is None:
            continue
        a[i],a[h] = a[h],a[i]
        inv = pow(a[h][j],-1,r)
        a[h] = [x*inv%r for x in a[h]]
        for k in range(h+1,q):
            if a[k][j]:
                a[k] = [(x-a[k][j]*y)%r for x,y in zip(a[k],a[h])]
        h += 1
    if h==q-1 and all(a[h][n:]):
        u = a[h][n:]
        assert not any(sum(x*y for x,y in zip(u,c))%r for c in zip(*A))
        return u
    return None


def census(fixed):
    E = Curve(5,2,1,7)
    colors = [key(E,P)%4 for P in E.points]
    pts = [colors.index(i) for i in range(4)]
    table = Pool(E,pts,list(range(4)),3,2,fixed)
    r,n = E.r,table.d
    stats = Counter()
    streams = 0
    for t in product(E.points,repeat=2):
        tagged = [(i,a) for i,y in enumerate(t) for a in table.fibers.get(y,())]
        hit = False
        for q in range(2,min(n+1,len(tagged))+1):
            for sub in combinations(tagged,q):
                tags,A = zip(*sub)
                u = kernel(A,r,n)
                if u is None:
                    continue
                g = any(sum(x for x,z in zip(u,tags) if z==j)%r for j in range(2))
                assert netrank(A,tags,2,r)==int(g)
                if g and len(set(tags))==1:
                    assert t[tags[0]] is None
                if fixed and g:
                    assert t[0]==t[1] and sum(u)%r==0
                stats[q,len(set(tags)),int(g)] += 1
                hit |= g
        if tagged:
            tags,A = zip(*tagged)
            assert hit == (netrank(A,tags,2,r)>0)
        streams += hit
    print('fixed' if fixed else 'chain','points rows covered streams net',
          pts,table.rows,len(table.fibers),r*r,streams)
    print('q distinct_tags neutral net')
    for q in range(2,n+2):
        for k in (1,2):
            print(q,k,stats[q,k,0],stats[q,k,1])


if __name__ == '__main__':
    census(True)
    census(False)
