"""Exhaustive finite checks of single-slot masks, with separate failure examples."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction


def affine(p):
    return product(range(1,p), range(p))


def thinning():
    p=17
    worst=1
    sets=tests=0
    for mu in range(1,5):
        d=p//(4*mu)
        h=Fraction(d,p)
        masks=[sum(1<<x for x in range(p) if (a*x+c)%p<d) for a,c in affine(p)]
        for k in range((mu+1)//2,2*mu+1):
            for A in combinations(range(p),k):
                bits=sum(1<<x for x in A)
                wins=sum((bits&v).bit_count()==1 for v in masks)
                prob=Fraction(wins,len(masks))
                assert prob>=k*h-k*(k-1)*h*h>=Fraction(1,32)
                sets+=1
                tests+=len(masks)
                worst=min(worst,prob)
    print('sets affine_tests minimum_singleton',sets,tests,worst)


def small():
    p,r=5,3
    pools=[[(x,(a*2*x+c)%p) for x in range(r) if (a*2*x+c)%p<4] for a,c in affine(p)]
    t=Counter()
    # All ordered pool pairs and shared masks. Compare incremental
    # coefficient multiplication with direct congruence enumeration.
    for A,B in product(pools,repeat=2):
        prior={}
        for a,c in affine(p):
            good=lambda j:(a*j+c)%p<2
            state={0:(1,0,0)}
            for i,pool in enumerate((A,B)):
                new={}
                for v,(n,X,Y) in state.items():
                    for x,j in pool:
                        if i==0 and not good(j):
                            continue
                        w=(v+x)%r
                        m,S,T=new.get(w,(0,0,0))
                        new[w]=((m+n)%p,(S+X+n*j*(1-i))%p,(T+Y+n*j*i)%p)
                state=new
            for u in range(r):
                raw=[(i,j) for x,i in A for y,j in B if (x+y)%r==u and good(i)]
                n,X,Y=state.get(u,(0,0,0))
                assert n==len(raw) and (X,Y)==tuple(sum(w[t] for w in raw)%p for t in range(2))
                t['tests']+=1
                t['empty']+=n==0
                t['ties']+=n>1
                if n==1:
                    assert raw==[(X,Y)]
                    t['single']+=1
                    t['zero']+=(X,Y)==(0,0)
                    prior.setdefault(u,(X,Y))
                if u in prior:
                    t['earlier']+=n==1 and prior[u]!=(X,Y)
        assert len(prior)==len({(x+y)%r for x,i in A for y,j in B})
    assert all(t[k]>0 for k in ('empty','single','zero','ties','earlier'))
    print('dual products',dict(sorted(t.items())))


def adverse():
    # In Z/5, fixing slot one to 0 leaves two tuples of sum 1.
    raw=[w for w in product([0],[0,1],[0,1]) if sum(w)%5==1]
    assert len(raw)==2 and all(sum((a*w[0]+c)%5<2 for w in raw)!=1 for a,c in affine(5))
    # Ignoring the count can select a genuine word even in a tie.
    pairs=[(x,y) for x,y in product((0,1),(0,4)) if (x+y)%5==0]
    digit=tuple(sum(w[i] for w in pairs)%5 for i in (0,1))
    assert len(pairs)==2 and digit==(1,4) and digit in pairs
    # An injective 2-digit code in characteristic 5. All counts wrap to 1.
    A=[(j,0) for j in range(5)]
    def alias(B):
        assert len(set(B))==len(B)==6 and len(B)%5==1
        return tuple(sum(x[i] for x in B)%5 for i in range(2))
    assert alias(A+[(3,1)])==(3,1)
    B=A[:4]+[(0,1),(1,1)]
    assert alias(B)==(2,2) and (2,2) not in B
    print('shared-slot failure, true and false modular aliases passed')


if __name__=='__main__':
    thinning()
    small()
    adverse()
