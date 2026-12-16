"""All shifts in tiny public examples. The scalar-index control is never a proposed tag."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import isqrt
from network import Curve


def tags(E,w,degree,control=False):
    return [i//w if control else (None if P is None else pow(P[0],degree//2,E.p)//w)
            for i,P in enumerate(E.points)]


def profile(H):
    r=len(H)
    groups={}
    for i,z in enumerate(H):
        groups.setdefault(z,[]).append(i)
    mass=[0]*r
    for seq in groups.values():
        for i,j in product(seq,repeat=2):
            mass[(i-j)%r]+=1
    assert sum(mass)==sum(x*x for x in Counter(H).values())
    return mass


def sumset(T,U,r):
    return {(a+b)%r for a in T for b in U}


def check(mass,T,U,p,w,d):
    r=len(mass)
    t=len(T)
    ell=len(sumset(T,U,r))
    k=sum(mass[v] for v in T)
    # Normalize by r and clear denominators before squaring.
    excess=max(0,(k-d*d)*p-4*w*ell*r)
    assert excess**2*len(U) <= (8*d*d*p*p)**2*ell
    beta=F(sum(mass),r*r)
    A=F(k,r)
    return A, beta, ell


def tiny():
    E=Curve(11,1,6,13)
    r=E.r
    tests=0
    for w in (1,2):
        for d in (2,4):
            mass=profile(tags(E,w,d))
            for mask in range(1,1<<r):
                T=[i for i in range(r) if mask>>i&1]
                check(mass,T,T,E.p,w,d)
                tests+=1
    print('tiny all nonempty T including identity, U=T',tests)


def batch(E):
    r,p=E.r,E.p
    t=isqrt(r)
    n=round(r**(1/3))
    # Two structured families and one family with potentially large doubling.
    av=range(1,t+1)
    rank2={i+1+5*t*j for i in range(isqrt(t)) for j in range(isqrt(t))}
    irregular={pow(i,3,r) for i in av}
    for w in (n,isqrt(r)):
        for d in (2,4):
            mass=profile(tags(E,w,d))
            for name,T in [('interval',av),('rank2',rank2),('cubes',irregular)]:
                A,beta,ell=check(mass,T,T,p,w,d)
                h=min(1,F(n*n,r)*A)
                vals=[(B*h+2*n+n*n*beta*((len(T)+B-1)//B),B)
                      for B in range(1,len(T)+1)]
                W,B=min(vals)
                print('p',p,'w',w,'d',d,name,'t',len(T),'double',ell,
                      'sum',round(float(A),5),'t*beta',round(float(beta*len(T)),5),
                      'ideal table',B,'cold floor',round(float(W/h),3) if h else 'inf')
        control=profile(tags(E,w,2,True))
        print('hidden oracle sum interval',round(sum(control[v] for v in av)/r,5))


if __name__=='__main__':
    tiny()
    for par in ((1279,3,8,1291),(2017,3,2,2027)):
        batch(Curve(*par))
