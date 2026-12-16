"""Exact small-model oracle for the product on points of a short Weierstrass curve."""
from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g30'))
from panel30 import Curve,prime,nextprime


def fixture(start,a=43):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*a**3+27*c*c)%p:
            r=1+sum(roots[(x**3+a*x+c)%p] for x in range(p))
            if prime(r) and r not in (2,p,p+1):
                E=Curve(p,a,c,r)
                E.c=c
                return E
    raise ValueError


def nu(p):
    return next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)


def norm(p,v,t,z):
    x,y=t or (0,0)
    a,b=z or (0,0)
    return ((x-a)**2-v*(y-b)**2)%p


def slow(E,A,B,t):
    v=nu(E.p)
    return prod(norm(E.p,v,t,E.plus(x,y)) for x in A for y in B)%E.p


def engine(E):
    p=E.p
    v=nu(p)
    # F_p[X,Y]/(Y^2-X^3-aX-c), sparse monomials
    class Element(dict):
        def __add__(self,b):
            d=Element(self)
            for i,c in aspoly(b).items():
                d[i]=(d.get(i,0)+c)%p
                if not d[i]:
                    del d[i]
            return d
        __radd__=__add__
        def __neg__(self):
            return Element({k:-x%p for k,x in self.items()})
        def __sub__(self,b):
            return self+(-b)
        def __rsub__(self,b):
            return -self+b
        def __mul__(self,b):
            out=Counter()
            for (i,j),a in self.items():
                for (k,l),c in aspoly(b).items():
                    if j+l<2:
                        out[i+k,j+l]+=a*c
                    else:
                        out[i+k+3,0]+=a*c
                        out[i+k+1,0]+=a*c*E.a
                        out[i+k,0]+=a*c*E.c
            return Element({k:z%p for k,z in out.items() if z%p})
        __rmul__=__mul__
        def __pow__(self,n):
            t=aspoly(1)
            while n:
                if n&1:
                    t=t*self
                n//=2
                if n:
                    self=self*self
            return t
        def __call__(self,T):
            x,y=T
            return sum(c*pow(x,i,p)*pow(y,j,p) for (i,j),c in self.items())%p
    def aspoly(x):
        if isinstance(x,Element):
            return x
        return Element({(0,0):x%p}) if x%p else Element()
    X,Y=Element({(1,0):1}),Element({(0,1):1})
    def run(A,B,t,counts):
        U,V=Counter(A),Counter(B)
        x,y=t or (0,0)
        def direct(a,b):
            counts['direct']+=1
            return pow(norm(p,v,t,E.plus(a,b)),U[a]*V[b],p)
        def rectangle(L,R):
            if not L or not R:
                return 1
            counts['pieces']+=1
            counts['factors']+=len(L)*len(R)
            F=G=aspoly(1)
            for P in L:
                a,b=P
                dx,dy=X-a,Y-b
                g=dy**2-(X+a)*dx**2
                h=dy*(a*dx**2-g)-b*dx**3
                num=(x*dx**3-g*dx)**2-v*(y*dx**3-h)**2
                F=F*num**U[P]
                G=G*dx**(6*U[P])
            val=1
            for Q in R:
                den=G(Q)
                assert den
                val=val*pow(F(Q)*pow(den,-1,p),V[Q],p)%p
            return val
        def split(L,R,j):
            if not L or not R:
                return 1
            if j<0:
                return prod(direct(a,b) for a in L for b in R)%p
            L0,L1=([a for a in L if (a[0]>>j)&1==bit] for bit in (0,1))
            R0,R1=([b for b in R if (b[0]>>j)&1==bit] for bit in (0,1))
            return rectangle(L0,R1)*rectangle(L1,R0)*split(L0,R0,j-1)*split(L1,R1,j-1)%p
        inf=prod(direct(None,b) for b in V if None in U)*prod(direct(a,None) for a in U if a and None in V)
        return inf*split([a for a in U if a],[b for b in V if b],p.bit_length()-1)%p
    return run


def test(E):
    points=E.points
    calc=engine(E)
    counts=Counter()
    # Exhaust all containers through length two including repeated points.
    lists=[I for n in range(3) for I in product(points,repeat=n)]
    cases=zeros=wrongx=0
    for A,B in product(lists,repeat=2):
        vals={E.plus(a,b) for a in A for b in B}
        for t in points:
            actual=calc(A,B,t,counts)
            assert actual==slow(E,A,B,t) and (actual==0)==(t in vals)
            cases+=1
            zeros+=not actual
            wrongx+=t not in vals and E.neg(t) in vals
    for t in points:
        assert calc(points,points,t,counts)==0
    print('p a c r cases zeros extra_x',E.p,E.a,E.c,E.r,cases,zeros,wrongx,sorted(counts.items()))


if __name__=='__main__':
    for p in (5,7):
        test(fixture(p,2))
    for start in (401,701):
        E=fixture(start)
        sample=E.points[0:9]+[E.neg(E.points[2]),E.points[4]]
        B=E.points[2:13]+[None,E.points[2]]
        calc=engine(E)
        log=Counter()
        for t in E.points[:24]:
            assert calc(sample,B,t,log)==slow(E,sample,B,t)
        print('adverse',E.p,E.a,E.c,E.r,sorted(log.items()))
