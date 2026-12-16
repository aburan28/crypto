"""Check the candidate volume, the matching-slot bound, and the probe construction."""
from collections import Counter
from itertools import product, combinations
from math import prod


def paths():
    # 8 slots of size three after one free bit. Tags distinguish their
    # exceptional symbol exactly, and each ordinary class has size two.
    count=Counter()
    volumes=Counter()
    for free in range(2):
        for w in product(range(3),repeat=8):
            bits=tuple(x==2 for x in w)
            j=(sum(bits)+free)%8
            k=(j+1+w[j])%8
            token=(free,bits,j,w[j],k,w[k])
            count[token]+=1
    assert sum(count.values())==2*3**8
    for (free,bits,j,x,k,y),v in count.items():
        expected=2**sum(not z and i not in (j,k) for i,z in enumerate(bits))
        assert v==expected
        if v<4:
            assert sum(bits)>=4
        volumes[v]+=1
    assert min(volumes)==1 and max(volumes)==64
    # An extra address selecting the all-zero word leaves one of 64.
    assert count[0,(False,)*8,0,0,1,0]==64
    print('words, path classes by volume, address escape',sum(count.values()),dict(sorted(volumes.items())),1)


def sets():
    r,a,t=31,4,2
    lists=[(i,i+4,i+8) for i in range(a)]
    subs=[[C for j in range(4) for C in combinations(X,j)] for X in lists]
    tries=0
    for bad in product(*subs):
        s=sum(map(len,bad))
        hits={sum(w)%r for w in product(*lists) if sum(x in B for x,B in zip(w,bad))>=t}
        assert len(hits)*t**t<=2**a*s**t*3**(a-t)
        tries+=1
    print('all slot subsets',tries)


def probes():
    # All signed vectors on three two-entry slots, including zero factors.
    p=5
    tests=vanish=search=0
    for A in product(product(range(p),repeat=2),repeat=3):
        tests+=1
        values=[[(u+v*x)%p for u,v in A] for x in range(4)]
        result=[prod(row)%p for row in values]
        expected=[prod(w)%p for w in product(*A)]
        if not any(result):
            vanish+=1
            assert not any(expected)
            continue
        t=next(j for j,v in enumerate(result) if v)
        search+=t>0
        F=values[t]
        B=[[(x*prod(F[:i]+F[i+1:])*pow(result[t],-1,p))%p for x in pair] for i,pair in enumerate(A)]
        assert [result[t]*prod(w)%p for w in product(*B)]==expected
    print('probe inputs, zero product, later node used',tests,vanish,search)


if __name__=='__main__':
    paths()
    sets()
    probes()
