"""Early stopping and multi-feature shift examples. No DLP targets."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from network import Curve
from shifts import profile, tags, sumset


def early(E):
    r=E.r
    cases=0
    for w in range(1,E.p+1):
        H=tags(E,w,2)
        mass=profile(H)
        for t in range(1,r+1):
            for B in range(1,t+1):
                q=(t+B-1)//B
                # Offsets 0 through t-1. Stop within each candidate only.
                cost=0
                for i,j in product(range(r),repeat=2):
                    if H[i]!=H[j]:
                        continue
                    v=(i-j)%r
                    for step in range(q):
                        cost+=1
                        if 0<=v-step*B<B and v<t:
                            break
                predicted=sum(sum(mass)-sum(mass[:min(t,l*B)]) for l in range(q))
                assert cost==predicted
                cases+=1
    print('first hit query bills checked',cases)


def features(E):
    p,r=E.p,E.r
    u=isqrt(p)
    T=range(1,isqrt(r)+1)
    ell=len(sumset(T,T,r))
    for name in ('x+y pair','two digits','duplicate'):
        def tag(P):
            if P is None:
                return None
            x,y=P
            if name=='two digits':
                return (x%u//3,x//u//3)
            return (x//u,(y if name=='x+y pair' else x)//u)
        H=list(map(tag,E.points))
        m=profile(H)
        beta=F(sum(m),r*r)
        total=sum(m[v] for v in T)
        if name=='duplicate':
            assert H==[None if P is None else (P[0]//u,)*2 for P in E.points]
            assert m==profile(tags(E,u,2))
            print('p',p,name,'linear dependence detected, profile equals x')
            continue
        if name=='two digits':
            # Difference set D contains dx + u*dy for dx,dy in [-2,2].
            D={(x+u*y)%p for x,y in product(range(-2,3),repeat=2)}
            size=len(D)
            large=len(sumset(D,D,p))
            ambient=p
            d=2
        else:
            size=(2*u-1)**2
            large=min(4*u-3,p)**2
            ambient=p*p
            d=3
        # Common pole; for either admissible family every nonzero
        # linear combination has just that pole on this curve.
        diff=max(0,(total-1)*ambient-ell*r*large)
        assert diff**2*len(T)*size<= (4*d*d*p*ambient)**2*ell*large
        print('p',p,name,'beta',round(float(beta),6),'aggregate',total,'/',r,
              'field size ratio',round(large/ambient/float(beta),4),'doubling',round(large/size,4))


if __name__=='__main__':
    for par in ((5,2,1,7),(11,1,6,13),(19,2,9,23)):
        early(Curve(*par))
    for par in ((1279,3,8,1291),(2017,3,2,2027)):
        features(Curve(*par))
