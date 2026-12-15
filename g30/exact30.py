"""Independent finite coverage and wrong-label counts, with no curve inputs."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product,combinations
from math import isqrt
import numpy as np


def affine():
    r,P,w=5,7,3
    code=[0,1,3,5,6]
    perms=[[(a*x+c)%P for x in code] for a in range(1,P) for c in range(P)]
    single=Counter(tuple(i for i,x in enumerate(row) if x==0) for row in perms)
    assert single[()]==(P-1)*(P-r) and all(single[(i,)]==P-1 for i in range(r))
    print('width_one seeds empty each',len(perms),single[()],single[(0,)])
    pools=[sorted((x,i) for i,x in enumerate(row) if x<w) for row in perms]
    freq=Counter()
    cases=repeats=0
    for A,B in product(pools,repeat=2):
        bysum=[[] for _ in range(r)]
        for (_,x),(_,y) in product(A,B):
            bysum[(x+y)%r].append((x,y))
        for u,options in enumerate(bysum):
            expected={(x,(u-x)%r) for _,x in A if (u-x)%r in {z for _,z in B}}
            assert set(options)==expected
            freq[len(options)]+=1
            repeats+=sum(x==y for x,y in options)
            cases+=1
    mean=Q((r*w)**2,P**2*r)
    fact=Q(r*(r-1)*(w*(w-1))**2,(P*(P-1))**2)
    assert Q(sum(n*f for n,f in freq.items()),cases)==mean
    assert Q(sum(n*(n-1)*f for n,f in freq.items()),cases)==fact
    assert Q(repeats,cases)==mean/r
    print('affine residuals frequencies mean factorial2 repeated',cases,sorted(freq.items()),mean,fact,repeats)


def identities():
    # Every function, every wrong tag vector, both signs or three positives.
    r=5
    F=np.array(list(product(range(r),repeat=r)),dtype=np.int16)
    x=np.arange(r)
    for q in (2,3):
        tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
        T=np.array([s*(1+i)%r for i,s in tags])
        good={tuple((l*(i+1)+c)%r for i in range(q)) for l in range(r)
              for c in (range(r) if q==3 else [0])}
        for kind in 'UW':
            count=0
            least=r*r
            pairs=np.add.outer(x,x)%r
            for labels in product(range(r),repeat=q):
                if labels in good:
                    continue
                z=np.array([s*labels[i]%r for i,s in tags])
                if kind=='U':
                    # Reference point and formal label both zero.
                    lhs=F[:,(T[:,None,None]-pairs)%r]
                    endpoint=(z[0]-F[:,(T[0]-x)%r])%r
                    rhs=z[None,:,None,None]-endpoint[:,None,:,None]-endpoint[:,None,None,:]
                    failures=np.any((lhs-rhs)%r!=0,axis=1).sum(axis=(1,2))
                    assert (failures*32>r*r).all()
                else:
                    m=3
                    u=pow(m+1,-1,r)
                    ids=(u*T[:,None]-x)%r
                    endpoint=(u*z[0]-F[:,ids[0]])%r
                    miss=((m+1)*(F[:,ids]+endpoint[:,None,:])-z[None,:,None])%r!=0
                    anchor=F[:,(pow(m,-1,r)*T[0]-2*x)%r]
                    dilated=(m*(anchor+2*endpoint)-z[0])%r!=0
                    failures=(miss.any(axis=1)|dilated).sum(axis=1)
                    assert (failures*8*r.bit_length()>r).all()
                count+=len(F)
                least=min(least,int(failures.min()))
            print('law q wrong_function_label_pairs min_failed_inputs',kind,q,count,least)


def paths():
    cases=0
    for r in (5,7,11,13,17,19,23,29,31):
        b=r.bit_length()
        for d,e in product(range(1,r),range(r)):
            # Check a full binary walk on all possible inputs and translations.
            v=np.arange(r)[None,:]
            n=np.arange(r)[:,None]
            p=y=v
            for bit in reversed(range(b)):
                p=(2*p+e)%r
                y=(2*y+e+((n>>bit)&1)*d)%r
            assert ((y-p-n*d)%r==0).all()
            assert (np.sort(y,axis=1)==v).all()
            cases+=r*r
    print('binary paths',cases)
    for r in (101,1009,10007,100003):
        assert all(r%i for i in range(2,isqrt(r)+1))
        d=isqrt(r)
        x=np.arange(r)
        f=x//d
        bad=(f[(x+1)%r]!=f)|(f[(x+d)%r]!=(f+1)%r)
        assert bad.sum()<=r/d+d+1
        # Effective targets 1,2,1+d give dilation offset for m=3.
        e=(4*pow(3,-1,r)-2)%r
        err=(f[(2*x+e)%r]-2*f)%r
        best=r-int(np.bincount(err).max())
        assert best*8*r.bit_length()>r
        print('translations_only r d failed best_dilation_failed',r,d,int(bad.sum()),best)


def pairs():
    r=13
    # Include zero and duplicate targets before conditioning. Check every
    # residual-pair frequency and exhibit failure after fixing the targets.
    for q in (2,3):
        tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
        for law in 'UW':
            l=2 if law=='U' else 1
            T=np.indices((r,)*(q+l),dtype=np.int64).reshape(q+l,-1)
            x=T[q]
            if law=='U':
                y=T[q+1]
                values=[T[0]-x-4,T[0]-y-4]+[s*T[i]-x-y for i,s in tags]
            else:
                values=[pow(4,-1,r)*s*T[i]-x for i,s in tags]+[pow(3,-1,r)*T[0]-2*x]
            samples=0
            for a,b in combinations(values,2):
                h=np.bincount((a%r)*r+(b%r),minlength=r*r)
                assert (h==r**(q+l-2)).all()
                samples+=len(a)
            # Last two U tests or first two W tests have the same endpoint term.
            i,j=(-2,-1) if l==2 else (0,1)
            mask=np.all(T[:q]==np.arange(1,q+1)[:,None],axis=0)
            assert len(set(((values[i]-values[j])[mask]%r).tolist()))==1
            print('independent_before_fixed_targets law q assignments_by_pair',law,q,samples)


if __name__=='__main__':
    affine()
    identities()
    paths()
    pairs()
