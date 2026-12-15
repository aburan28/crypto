"""G6. Independent affine point checks, direct small counts and integer audit."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
import conditioning
import translates
import reuse


def compose(r):
    # Independent exhaustive ordered compositions at all feasible total sizes.
    proxy,_=reuse.optimize(r)
    g=4*r.bit_length()
    minimum=None
    tested=0
    for s in range(4,int(proxy)//g):
        for bits in range(1<<(s-1)):
            if bits.bit_count()<3:
                continue
            cuts=[0]+[i for i in range(1,s) if (bits>>(i-1))&1]+[s]
            full=prod(2*(b-a) for a,b in zip(cuts,cuts[1:]))
            left=1
            for j,(a,b) in enumerate(zip(cuts,cuts[1:]),1):
                left*=2*(b-a)
                if j<2 or len(cuts)-1-j<2:
                    continue
                tested+=1
                work=g*(1+s)+left+full//left
                if work>proxy:
                    continue
                value=work/min(F(1),F(full//2*(r-1),r*r))
                if minimum is None or minimum>value:
                    minimum=value
    assert minimum==proxy
    print('ordered compositions',r,tested,'min',minimum)


def arbitrary_sets(r):
    cases=0
    for mask in range(1,1<<r):
        U=[j for j in range(r) if mask>>j&1]
        u=len(U)
        counts=[int(j in U) for j in range(r)]
        probs=[]
        for k in range(1,6):
            probs.append(F(sum(v*v for v in counts),u**(2*k)))
            counts=[sum(counts[(i-x)%r] for x in U) for i in range(r)]
        assert probs[0]==F(1,u)
        assert probs[1]==F(conditioning.energy(r,U),u**4)
        for k in range(1,5):
            assert probs[k-1]>=probs[k]>=probs[0]*(u*probs[1])**k
        cases+=1
    print('sets',r,cases,'orientations of arity 2,4,6,8,10')


def heterogeneous():
    # Real autocorrelation plus imaginary part computed by an explicit DFT.
    import cmath
    r=5
    data=[]
    for mask in range(1,1<<r):
        a=[j for j in range(r) if mask>>j&1]
        coef=[sum(cmath.exp(2j*cmath.pi*x*y/r) for x in a)/len(a) for y in range(r)]
        data.append((a,max(map(abs,coef[1:]))))
    for (a,p),(b,q),(c,h) in product(data,repeat=3):
        actual=sum((x+y-z)%r==0 for x,y,z in product(a,b,c))/(len(a)*len(b)*len(c))
        bound=min(p/(len(b)*len(c))**.5,q/(len(a)*len(c))**.5,h/(len(a)*len(b))**.5)
        assert abs(actual-1/r)<=bound+1e-12
    print('heterogeneous signed triples',len(data)**3,'abs tol 1e-12')


def holdout():
    p,a,b,r=conditioning.CURVES[2]
    assert (p,a,b,r)==(3329,3,17,3407)
    pts=[None]+[(x,y) for x in range(p) for y in range(p) if (x**3+a*x+b-y*y)%p==0]
    assert len(pts)==r
    inv=[0]+[pow(x,p-2,p) for x in range(1,p)]
    def add(P,Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x,y=P
        z,t=Q
        if x==z and (y+t)%p==0:
            return None
        k=(3*x*x+a)*inv[2*y%p] if x==z else (y-t)*inv[(x-z)%p]
        X=(k*k-x-z)%p
        return X,(k*(x-X)-y)%p
    order=[None]
    for _ in range(1,r):
        order.append(add(order[-1],pts[1]))
    assert set(order)==set(pts) and add(order[-1],pts[1]) is None
    xs=conditioning.abscissas(p,a,b,r)
    assert xs==[P[0] if P else None for P in order]
    for tag,values in [('x',xs),('square',[x*x%p if x!=None else None for x in xs])]:
        for width in (p//16,p//4):
            U=[P for P,x in zip(order,values) if x!=None and x<width]
            sums=Counter(add(P,Q) for P,Q in product(U,repeat=2))
            E=sum(v*v for v in sums.values())
            assert E==conditioning.energy(r,[j for j,x in enumerate(values) if x!=None and x<width])
            print('held out',p,tag,'w',width,'u',len(U),'energy',E,'ratio',round(E*r/len(U)**4,6))
        for w in (15,58,p//8):
            tags=[None if x==None else x//w for x in values]
            beta,m=translates.stats(tags)
            # Compute the *difference points* by affine algebra, with no scalar indexing.
            collisions=Counter()
            for P,z in zip(order,tags):
                for Q,t in zip(order,tags):
                    if z==t:
                        collisions[add(P,(Q[0],-Q[1]%p) if Q else None)]+=1
            assert [collisions[P] for P in order]==m
            assert sum(collisions.values())==beta*r*r
            print('held out',p,tag,'w',w,'best 7',sum(sorted(m[1:])[-7:]),'/',7*r)
    translates.panel(conditioning.CURVES[2])


if __name__=='__main__':
    for r in (101,1009,10007):
        compose(r)
    for r in (3,5,7,11):
        arbitrary_sets(r)
    heterogeneous()
    holdout()
