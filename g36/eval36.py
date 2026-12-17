"""Literal third-kind partial fractions over a quadratic extension on toy curves."""
from collections import Counter
from functools import lru_cache


def evaluator(E,records,images,d):
    p=E.p
    a=E.a
    q=next(i for i in range(p) if pow((i**3+a*i+E.c)%p,(p-1)//2,p)==p-1)
    nu=(q**3+a*q+E.c)%p
    # h^2=nu, Q=(q,h). Pair components in the basis 1,h.
    h=(0,1)
    def plus(u,v):
        return ((u[0]+v[0])%p,(u[1]+v[1])%p)
    def minus(u,v):
        return ((u[0]-v[0])%p,(u[1]-v[1])%p)
    def mul(u,v):
        return ((u[0]*v[0]+nu*u[1]*v[1])%p,(u[0]*v[1]+u[1]*v[0])%p)
    def inv(u):
        t=pow((u[0]**2-nu*u[1]**2)%p,-1,p)
        return (u[0]*t%p,-u[1]*t%p)
    def shifted(P):
        if P is None:
            return (q,0),h
        x,y=P
        k=mul(minus(h,(y,0)),inv((q-x,0)))
        X=minus(mul(k,k),(x+q,0))
        Y=minus(mul(k,minus((x,0),X)),(y,0))
        assert mul(Y,Y)==plus(mul(X,plus(mul(X,X),(a,0))),(E.c,0))
        return X,Y
    def outside(V,R):
        # finite part at O is zero with parameter -x/y
        if V is None:
            return (0,0)
        x,y=V
        X,Y=R
        return mul(plus(Y,(y,0)),inv(minus(X,(x,0))))
    def rational(V,P):
        # Principal coefficient and finite part of f_P at V relative to
        # invariant differential, with translated parameter -x/y.
        if V is None:
            return 1,0
        x,y=V
        X,Y=P
        if x==X:
            if y==Y:
                return -1,0
            return 0,-(3*x*x+a)*pow(2*y,-1,p)%p
        return 0,(y+Y)*pow(X-x,-1,p)%p
    Q=shifted(None)
    grouped={}
    for I,P in records:
        w=grouped.setdefault(P,[0]*(1+d))
        w[0]+=1
        for i,t in enumerate(I):
            w[1+i]+=images[t]
    pieces=[(P,shifted(P),outside(E.neg(P),Q),w) for P,w in grouped.items()]
    stats=Counter()
    stats['support']=len(pieces)

    @lru_cache(None)
    def direct(W):
        value=outside(W,Q)
        # coefficient of h is 1/(q-x_W) or zero at infinity.
        return 1-pow(value[1],p-1,p),value

    @lru_cache(None)
    def evaluate(V):
        stats['nodes']+=1
        answer=[0]*(1+d)
        for P,R,C,w in pieces:
            stats['terms']+=1
            res=int(V is None)
            value=outside(V,R)
            if P is not None:
                s,b=rational(V,P)
                res-=s
                value=minus(plus(value,C),(b,0))
                stats['opposite']+=int(V==E.neg(P))
            # Independent Frobenius comparison on the unshifted kernel.
            assert (res,value)==direct(E.plus(V,E.neg(P)))
            if res:
                for j,z in enumerate(w):
                    answer[j]=(answer[j]+res*z)%p
        return tuple(answer)
    return q,evaluate,stats
