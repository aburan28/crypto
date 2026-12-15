"""Cross-check all filtered orientations for tiny lists and explicit denominator cases."""
from itertools import product
from fractions import Fraction as F
from conditioning import masks


def compare(r):
    # With one fixed sign a mod +/- orbit collider needs an extra sign test.
    same=opposite_only=zero=0
    for a,b,c,d in product(range(r),repeat=4):
        left,right=(a+b)%r,(c+d)%r
        if left==right:
            same+=1
            zero+=int(left==0)
        elif (left+right)%r==0:
            opposite_only+=1
    assert (same,opposite_only,zero)==(r**3,(r-1)*r*r,r*r)
    print('single sign x',r,'matches',same,'extra candidates',opposite_only,'zero',zero)
    for U in [tuple(range(r)),tuple(range(3))]:
        # Check exact hit probability on n=2 using no histogram.
        hits=raw=raw2=0
        for x in product(U,repeat=8):
            values=[(a+b-c-d)%r for a,b,c,d in product(x[:2],x[2:4],x[4:6],x[6:])]
            z=values.count(0)
            raw+=z
            raw2+=z*(z-1)
            hits+=int(z!=0)
        hist=masks(r,U)
        u=len(U)
        assert hits==sum(a*b for L,a in hist.items() for R,b in hist.items() if L&R)
        assert raw2<=16*15*u**6
        assert raw*raw<=hits*(raw+raw2)
        # For any selected row the four independent denominator labels obey this count.
        den=sum((a+b-c-d)%r!=0 for a,b,c,d in product(range(r),repeat=4))
        assert den==r**3*(r-1)
        print('U',U,'factorial2',F(raw2,u**8),'first usable',F(hits*den,u**8*r**4))


if __name__=='__main__':
    compare(5)
