"""Exhaustive closure of every address-output constraint up to a given width."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
from network import Curve


def masks(length,d):
    return [sum(1<<i for i in I) for I in combinations(range(length),d)]


def closure(points,w,h,d,extra=False):
    r=len(points)
    assert len(set(points))==r and 1<<w<=r
    def word(j,y):
        return (j<<h)|y|(((j.bit_count()&1)<<(w+h)) if extra else 0)
    tests=masks(w+h+int(extra),d)
    prod_words=[word(j,y) for j in range(1<<w) for y in points]
    # Bitsets let one support eliminate all inconsistent pairs at once.
    cylinders=[]
    for t in tests:
        groups={}
        for i,x in enumerate(prod_words):
            groups[x&t]=groups.get(x&t,0)|(1<<i)
        cylinders.append((t,groups))
    accepted=full=0
    for a,b in product(range(r),repeat=2):
        graph={word(j,points[(a+b*j)%r]) for j in range(1<<w)}
        survivors=(1<<len(prod_words))-1
        for t,groups in cylinders:
            choices={v&t for v in graph}
            for key,mask in groups.items():
                if key not in choices:
                    survivors &= ~mask
            if survivors.bit_count()==len(graph):
                break
        assert survivors.bit_count()>=len(graph)
        accepted+=survivors.bit_count()
        full+=survivors.bit_count()==len(graph)
    mass=F(accepted,len(prod_words)*r*r)
    assert 1-mass<=F(len(tests)*2**d,2**w)
    print('r',r,'w',w,'h',h,'d',d,'parity',int(extra),
          'survivor mass',round(float(mass),6),'exact seeds',full,'of',r*r)
    return mass


if __name__=='__main__':
    E=Curve(11,1,6,13)
    for extra in (False,True):
        seq=[closure(E.enc,3,E.H,d,extra) for d in (1,2,3,4)]
        assert seq==sorted(seq,reverse=True) and seq[-1]==F(1,13)
    for d in (1,2):
        closure(list(range(67)),6,7,d)
    for b in (64,256,1024,4096,65536):
        w=b//2
        N=w+2*b+1
        # Largest support for which expected excluded mass <= 1/4.
        lo,hi=0,w
        while hi-lo>1:
            d=(lo+hi)//2
            if comb(N,d)*2**(d+2)<=2**w:
                lo=d
            else:
                hi=d
        print('bit scale',b,'w',w,'all supports up to',lo,'exclude <=1/4 on average')
