"""Enumerate affine pair distances and answer ordering on finite sets."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product,permutations
from math import comb


def affine():
    # The code is intentionally uneven in its five-element ambient field.
    r,P,w,m=3,5,3,3
    code=(4,1,3)
    k=(w-1).bit_length()
    images=[[(a*x+h)%P for x in code] for a in range(1,P) for h in range(P)]
    pair=Counter((y^z).bit_count() for y in range(w) for z in range(w) if y!=z)
    hist=Counter()
    words=blank=cases=repeated=0
    tuples=list(product(range(r),repeat=m))
    for pools in product(images,repeat=m):
        T=[[] for _ in range(r)]
        for I in tuples:
            v=0
            for i,f in zip(I,pools,strict=True):
                y=f[i]
                if y>=w:
                    break
                v=(v<<k)+y
            else:
                T[sum(I)%r].append(v)
                repeated+=len(set(I))!=m
        for S in T:
            cases+=1
            words+=len(S)
            blank+=not S
            for x,y in product(S,repeat=2):
                if x!=y:
                    hist[(x^y).bit_count()]+=1
    X=Q(r**(m-1)*w**m,P**m)
    assert Q(words,cases)==X
    expected=Counter()
    # The j slot differences must be nonzero and sum to zero.
    for j in range(1,m+1):
        z=((r-1)**j+(r-1)*(-1)**j)//r
        assert z==sum(sum(dx)%r==0 for dx in product(range(1,r),repeat=j))
        poly=Counter({0:1})
        for _ in range(j):
            nxt=Counter()
            for a,b in product(poly,pair):
                nxt[a+b]+=poly[a]*pair[b]
            poly=nxt
        for d,count in poly.items():
            expected[d]+=Q(comb(m,j)*z*count,(w*(P-1))**j)
    assert all(Q(hist[d],words)==expected[d] for d in range(1,m*k+1))
    for D in range(m*k+1):
        bound=sum(comb(m*k,h) for h in range(D+1))*sum(
            comb(m,j)*Q(r**(j-1),(P-1)**j) for j in range(2,m+1))
        assert sum(Q(hist[d],words) for d in range(1,D+1))<=bound
    print('affine cases words blank repeated mean ordered_pair_distances',
          cases,words,blank,repeated,X,sorted(hist.items()))


def order():
    # All accepted subsets on three bits, all bit orders and polarities,
    # every initial segment. For each, use exact affine hash probabilities.
    n=8
    P=37
    H=4
    w=P//(2*H)
    theta=Q(w,P)
    hashes=Counter(sum(1<<x for x in range(n) if (a*x+h)%P<w)
                   for a,h in product(range(P),repeat=2))
    T=(1<<0)+(1<<7)
    for x in range(n):
        assert sum(c for mask,c in hashes.items() if mask>>x&1)==w*P
    for A in range(1<<n):
        size=A.bit_count()
        survivors=Counter()
        for mask,c in hashes.items():
            survivors[(mask&A).bit_count()]+=c
        mean=sum(Q(v*k,P**2) for v,k in survivors.items())
        var=sum(Q(k,P**2)*(v-mean)**2 for v,k in survivors.items())
        assert mean==theta*size and var==theta*(1-theta)*size
    orders=pieces=0
    for p in permutations(range(3)):
        for flip in range(n):
            perm=sorted(range(n),key=lambda x:tuple(((x^flip)>>j)&1 for j in p))
            for A in range(1,1<<n):
                seq=[x for x in perm if A>>x&1]
                orders+=1
                head=0
                for i,x in enumerate(seq):
                    head|=1<<x
                    path=A
                    prefix=0
                    count=0
                    for j in p:
                        mask=sum(1<<y for y in range(n) if ((y^flip)>>j)&1)
                        if mask>>x&1:
                            prefix|=path&~mask
                            path&=mask
                            count+=1
                        else:
                            path&=~mask
                    assert head==prefix|path and count+1<=4
                    pieces+=count+1
    # An order selected after seeing the fresh hash can target a
    # particular survivor. The first-in-order argument cannot assume
    # that this adaptive segment was fixed beforehand.
    fixed=adaptive=single=0
    for mask,k in hashes.items():
        if mask:
            fixed+=k*bool((mask&-mask)&T)
            adaptive+=k*bool(mask&T)
            single+=k*((mask&T).bit_count()==1)
    assert adaptive>fixed
    print('orders prefix_cells hash_draws fixed_first oracle_first true_singleton',
          orders,pieces,P**2,fixed,adaptive,single)


if __name__=='__main__':
    affine()
    order()
