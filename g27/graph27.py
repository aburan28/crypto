"""Independent exact cut, density, spanning tree and deletion tests."""
from itertools import product
from collections import Counter
from fractions import Fraction as Q
from plane27 import plane


def cuts(t):
    P,L,edges,ports=plane(t)
    V=len(ports)-1
    E=len(edges)-len(L)
    m=t+1
    alpha=Q(2*t-1,t*t)
    assert alpha==Q(V-1,E) and E==t*t*m and len(edges)==t*m*m
    # All subsets on the side away from the added vertex. Compute
    # induced densities independently, via bit masks on the point set.
    masks=[sum(1<<i for i in line) for line in L]
    low=closed=V*V
    tight=ties=0
    for A in range(1<<len(P)):
        vals=[(A&mask).bit_count() for mask in masks]
        h=A.bit_count()
        n=e=last=0
        for k in range(1<<len(L)):
            b=k^(k>>1)
            if k:
                j=(b^last).bit_length()-1
                add=1 if b>>j&1 else -1
                n+=add
                e+=add*vals[j]
            last=b
            if h+n==0:
                continue
            if h+n>1:
                # Summing over parts proves the deletion bound for
                # every partition without enumerating 2^36 edge sets.
                assert e*(V-1)<=E*(h+n-1)
                tight+=int(e*(V-1)==E*(h+n-1))
            boundary=m*h+t*n-2*e
            if h+n<V:
                low=min(low,boundary)
            closed=min(closed,boundary+n)
            ties+=int(boundary+n==m)
    assert low==t and closed==m
    print('t all_nonempty_subsets open_cut closed_cut density_equal closed_minimizers',
          t,2**V-1,low,closed,tight,ties)


def orbit(t):
    P,L,edges,ports=plane(t)
    E=len(edges)-len(L)
    V=len(ports)-1
    # Build one tree by growing the reached set.
    have={0}
    tree=[]
    while len(have)<V:
        old=len(have)
        for p,l in edges[:E]:
            if (p in have)!=(l in have):
                have.update((p,l))
                tree.append((p,l-len(P)))
        assert len(have)>old
    assert len(tree)==V-1
    lookup={frozenset(line):i for i,line in enumerate(L)}
    count=Counter()
    size=0
    for a,b,c,d in product(range(t),repeat=4):
        if (a*d-b*c)%t==0:
            continue
        for u,v in P:
            pi=[((a*x+b*y+u)%t)*t+(c*x+d*y+v)%t for x,y in P]
            ls=[lookup[frozenset(pi[x] for x in line)] for line in L]
            count.update((pi[p],ls[k]) for p,k in tree)
            size+=1
    assert size==t*t*(t*t-1)*(t*t-t)
    assert len(count)==E and all(n*E==size*(V-1) for n in count.values())
    assert all(p in L[k] for p,k in count)
    print('t affine_maps flags uses_per_flag tree_fraction',t,size,E,max(count.values()),Q(V-1,E))


def exhaustive_small():
    t=2
    P,L,edges,ports=plane(t)
    E=len(edges)-len(L)
    V=len(ports)-1
    incident=[sum(1<<j for j in I) for I in ports]
    def components(mask,n):
        labels=list(range(n))
        for j,(a,b) in enumerate(edges):
            if mask>>j&1:
                continue
            x,y=labels[a],labels[b]
            if x!=y:
                labels=[x if v==y else v for v in labels]
        return len(set(labels))
    two=0
    for mask in range(1<<E):
        c=components(mask|incident[-1],V)
        assert E*(c-1)<=(V-1)*mask.bit_count()
        two+=int(mask.bit_count()==2 and c>1)
    assert two==len(L)
    pins=root=tight=0
    for mask in range(1<<len(edges)):
        k=sum(mask&u==u for u in incident[:-1])
        if not k:
            continue
        c=components(mask,V+1)
        d=int(mask&incident[-1]==incident[-1])
        assert 3*(c-2+d)<=2*(mask.bit_count()-3)
        tight+=k*int(3*(c-2+d)==2*(mask.bit_count()-3))
        pins+=k
        root+=d*k
    print('excluded_t2 open_masks two_edge_exceptions closed_masks pinned root_isolated tight',
          1<<E,two,1<<len(edges),pins,root,tight)


if __name__=='__main__':
    exhaustive_small()
    for t in (2,3):
        cuts(t)
    for t in (3,5,7):
        orbit(t)
