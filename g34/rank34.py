"""Finite linear rank, slope growth and nonconstant shift tests."""
from itertools import product
from math import comb,isqrt
from product34 import fixture,prime,nu,norm
from rank30 import rank
from linear30 import echelon
import numpy as np


def orbit(p,r):
    s={1}
    h=p%r
    while h!=1:
        s.add(h)
        h=h*p%r
    return s


def plus(X,Y,r):
    return {(x+y)%r for x in X for y in Y}


def slopes(H,r):
    S=sorted(H)[:isqrt(r)]
    D={(x-y)%r for x in S for y in S}
    L={x*pow(y,-1,r)%r for x in D for y in D if y}
    assert len(S)<2 or len(L)>=len(S)*(len(S)-1)
    return L


def growth(H,r):
    d=len(H)
    R=slopes(H,r)
    diff={(a-b)%r for a in H for b in H}
    A=plus(H,H,r)
    assert len(diff)*d<=len(A)**2
    assert len(R)*d<=len(diff)**2+d
    sizes=[]
    for _ in range(2):
        B=plus(A,A,r)
        assert len(B)*(r*r+d*len(A)**2)>=r*d*len(A)**2
        sizes.append(len(A))
        A=B
    return R,A,(*sizes,len(A))


def small():
    ct=0
    for r in range(5,116):
        if not prime(r):
            continue
        for a in range(2,r):
            H=orbit(a,r)
            R,A,sizes=growth(H,r)
            if len(H)%2==0:
                assert all(-x%r in H for x in H)
            ct+=1
    print('subgroup growth and slopes',ct)
    # Direct checks for every shift restriction and every nonconstant table.
    for p,r in [(2,5),(2,7),(3,5)]:
        H=orbit(p,r)
        R,A,sizes=growth(H,r)
        d=len(H)
        count=0
        minimum=[r]*(r+1)
        sets=[[i for i in range(r) if m>>i&1] for m in range(1,1<<r)]
        targets=[]
        for B in sets:
            def upper(S):
                best=max(len(plus(B,[(x*z)%r for x in B],r)) for z in S)
                assert best*(len(S)+len(B)**2)>=len(B)**2*len(S)
                return best
            targets.append((upper(A),upper(R) if d%2==0 else 0))
        for f in product(range(p),repeat=r):
            if len(set(f))==1:
                continue
            shifts=[[f[(i-j)%r] for i in range(r)] for j in range(r)]
            assert rank(shifts,p)>=d
            for B,(s,t) in zip(sets,targets):
                k=rank([shifts[j] for j in B],p)
                assert k**9*r>=d*s and k**4*r>=d*t
                minimum[len(B)]=min(k,minimum[len(B)])
                count+=1
        print('p r order restrictions min_rank_by_width',p,r,d,count,minimum[1:])
    # Powers of a root of x^3+x+1 in F_8. The span is over F_2.
    vals=[1]
    for _ in range(6):
        x=vals[-1]<<1
        vals.append(x^11 if x&8 else x)
    assert len(set(vals))==7 and vals[0]^vals[1]^vals[3]==0
    def dim(T):
        return rank([[(vals[x%7]>>j)&1 for j in range(3)] for x in T],2)
    assert dim([0,1,3])==2 and dim([0,-1,-3])==3
    print('opposite exponent dimensions',dim([0,1,3]),dim([0,-1,-3]))


def matrices():
    for start in (401,701):
        E=fixture(start)
        p,r=E.p,E.r
        H=orbit(p,r)
        R,A,sizes=growth(H,r)
        # Distinct sums of a pair of nonconsecutive subsets for the shifts.
        C=E.points[1:18:3]
        D=E.points[13:80:7]
        B=list(dict.fromkeys(E.plus(a,b) for a in C for b in D))
        assert len(B)>5
        def best(S):
            n=len(B)
            # Group indices here serve only to test the combinatorial lemma.
            pos={x:i for i,x in enumerate(E.points)}
            V=[pos[x] for x in B]
            cap=max(len(plus(V,[i*j%r for j in V],r)) for i in S)
            assert cap*(len(S)+n*n)>=n*n*len(S)
            return cap
        ratio=best(R)
        additive=best(A)
        v=nu(p)
        degrees=(1,4,12)
        print('p r d sizeB slopes doubled_sizes best_ratio best_positive',p,r,len(H),len(B),len(R),sizes,ratio,additive)
        for k in degrees:
            words=E.points[2:2+k]
            f={}
            for x in E.points:
                value=1
                for a in words:
                    value=value*norm(p,v,x,a)%p
                f[x]=value
                assert (value==0)==(x in words)
            M=np.array([[f[E.plus(x,E.neg(y))] for y in B] for x in E.points],dtype=np.int64)
            def ranks(Q):
                return echelon(np.column_stack((Q,np.zeros(len(Q),dtype=np.int64))),p,Q.shape[1])[0][0]
            rank0=ranks(M.copy())
            assert rank0>=min(len(B),(r-1)//(6*k+1))
            assert rank0**9*r>=len(H)*additive
            if len(H)%2==0:
                assert rank0**4*r>=len(H)*ratio
            for i in range(len(B)):
                M[(3*i)%r,i]=0
                M[(3*i+1)%r,i]=0
            erank=ranks(M)
            assert erank>=min(len(B),(r-1)//(6*k+3))
            print('factors rank corrupted_rank',k,rank0,erank)
        E.plus.cache_clear()


def sharp():
    # Same equality pattern, potentially different nonzero values on every row.
    # Every element of F_3^* is allowed. Include arbitrary empty rows and columns.
    p,r=3,5
    checked=0
    for code in range(1,1<<r):
        support={i for i in range(r) if code>>i&1}
        B=(0,1,3)
        mask=[[int((u-y)%r in support) for y in B] for u in range(r)]
        goal=rank(mask,p)
        holes=[(u,j) for u in range(r) for j in range(len(B)) if not mask[u][j]]
        for entries in product((1,2),repeat=len(holes)):
            T=[[0]*len(B) for _ in range(r)]
            for cell,v in zip(holes,entries):
                T[cell[0]][cell[1]]=v
            D=rank(T,p)
            s=max(len(set(row)-{0}) for row in T)
            assert goal<=comb(D+s,s)
            for u,row in enumerate(T):
                vals=set(row)-{0}
                for j,x in enumerate(row):
                    z=1
                    for a in vals:
                        z=z*(1-x*pow(a,-1,p))%p
                    assert z==mask[u][j]
            checked+=1
    # A large vocabulary can have very low rank for one common zero on each row.
    p,r=17,13
    T=[[(i-j)%p for j in range(r)] for i in range(r)]
    Z=[[int(x==0) for x in row] for row in T]
    assert rank(T,p)==2 and rank(Z,p)==r
    print('arbitrary fillings, escape score and indicator ranks',checked,rank(T,p),rank(Z,p))


def nearby():
    # Auxiliary finite diagnostic, independent of all curve generation.
    primes=[x for x in range(3,8200,2) if prime(x)]
    pairs=[(a,b) for a,b in zip(primes,primes[1:]) if b-a<=isqrt(b)]
    big=sum(len(orbit(p,r))**2>=r for r,p in pairs)
    print('nearby consecutive pairs of primes order_at_least_sqrt',len(pairs),big)


if __name__=='__main__':
    small()
    matrices()
    sharp()
    nearby()
