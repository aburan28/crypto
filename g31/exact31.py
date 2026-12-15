"""Small affine pushforwards, disagreement operators and concentration failures."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
import numpy as np


def intervals():
    P,r,w=7,5,2
    code=(0,1,3,5,6)
    raw=[[(a*x+b)%P for x in code] for a in range(1,P) for b in range(P)]
    pools=[tuple(sorted((y,x) for x,y in enumerate(row) if y<w)) for row in raw]
    mask=np.array([[int(y<w) for y in row] for row in raw])
    spectrum=np.fft.fft(mask)
    expected=r*(Q(w,P)-Q(w*(w-1),P*(P-1)))
    assert np.allclose((np.abs(spectrum[:,1:])**2).mean(axis=0),float(expected))
    cases=pairs=words=bad=first=0
    for X,Y,Z in product(pools,repeat=3):
        h=Counter()
        reps={}
        for _,x in X+Y:
            for _,y in Z:
                u=(x+y)%r
                reps.setdefault(u,x!=y)
                h[u]+=1
                bad+=x==y
        n=sum(h.values())
        d=sum(m*(m-1) for m in h.values())
        t=sum(reps.values())
        assert n-t<=d+sum(not b for b in reps.values())
        words+=n
        pairs+=d
        first+=t
        cases+=1
    N=Q(r*w,P)
    M=2*N*N
    assert Q(words,cases)==M and Q(bad,cases)==M/r
    assert Q(pairs,cases)<=2*M*M/r
    print('affine triples spectral_mean words pairs repeat first',cases,expected,words,pairs,bad,first)


def spectrum():
    r=5
    X=np.arange(r)
    F=np.array(list(product(range(r),repeat=r)),dtype=int)
    cases=gap=0
    worst=0
    for setmask in range(1,1<<r):
        u=np.array([x for x in X if setmask>>x&1])
        mu=np.bincount(u,minlength=r)/len(u)
        diff=(u[:,None]-u[None,:]).ravel()%r
        walk=np.bincount(diff,minlength=r)/len(diff)
        A=walk[(X[None,:]-X[:,None])%r]
        vals=np.abs(np.fft.fft(mu))**2
        assert np.allclose(np.linalg.eigvalsh(A),np.sort(vals))
        e=vals[1:].max()
        # All colorings, including nonbinary ones. Evaluate disagreement directly.
        agree=(F[:,:,None]==F[:,None,:])
        indep=agree.mean(axis=(1,2))
        same=(agree*A).sum(axis=(1,2))/r
        assert (same<=indep+e*(1-indep)+1e-12).all()
        if e<=0.25+1e-12:
            mass=np.stack([(F==i).mean(axis=1) for i in X],axis=1).max(axis=1)
            assert (mass>=1-4*(1-same)/3-1e-12).all()
            gap+=1
        worst=max(worst,float((same-indep-e*(1-indep)).max()))
        cases+=len(F)
    print('walk sets gap_sets colorings error_below_1e-12',2**r-1,gap,cases,worst<1e-12)
    for q in (2,3):
        tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
        T=np.array([(1+i)*s%r for i,s in tags])
        Y={tuple((l*(i+1)+c)%r for i in range(q)) for l in range(r)
           for c in (range(r) if q==3 else [0])}
        count=0
        for z in product(range(r),repeat=q):
            Z=np.array([s*z[i]%r for i,s in tags])
            ok=np.all((F[:,(X[None,:]+T[:,None]-T[0])%r]-F[:,None,:]
                       -Z[None,:,None]+Z[0])%r==0,axis=(1,2))
            assert bool(ok.any())==(z in Y)
            count+=len(F)
        print('all increment comparisons q cases',q,count)


def adverse():
    # Sparse sums in one short interval have very poor spectral gap.
    r,L,D=1000003,16,4000
    x=np.arange(r)
    f=x//D
    failures=[]
    for step,tag in ((0,0),(1,0),(D,1)):
        misses=sum(np.count_nonzero((f-f[(x+u-step)%r])%r!=tag) for u in range(L))
        assert 32*misses<r*L
        failures.append(misses)
    assert abs(np.exp(2j*np.pi*np.arange(L)/r).mean())>0.999
    print('narrow interval r L D total failures',r,L,D,r*L,*failures)


if __name__=='__main__':
    intervals()
    spectrum()
    adverse()
