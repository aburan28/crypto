"""Verify weighted port cancellation, exact ranks and a finite flow count."""
from collections import Counter
from itertools import combinations, product
from graph23 import lift, signs, components


def rank(A,r):
    basis={}
    for row in A:
        v=list(row)
        while any(v):
            i=next(i for i,x in enumerate(v) if x%r)
            if i not in basis:
                basis[i]=[x*pow(v[i],-1,r)%r for x in v]
                break
            v=[(x-v[i]*y)%r for x,y in zip(v,basis[i])]
    return len(basis)


def matrices(a,w,r):
    m=len(a)
    V,E,B=lift(m,[(x,1-x) for x in (0,1)*3])
    H=[[0]*(len(E)+len(B)) for _ in V]
    for e,(u,v,j,k) in enumerate(E):
        H[u][e]=a[k]
        H[v][e]=w[j] if k==0 else a[k]
    for i,(u,j,k) in enumerate(B):
        H[u][len(E)+i]=a[k]
    scales=signs(V,a,w,r)
    lhs=[sum(s*b for s,b in zip(scales,c))%r for c in zip(*H)]
    inv=pow(a[0],-1,r)
    assert lhs==[0]*len(E)+[w[j]*a[k]*inv%r for u,j,k in B]
    assert sum(s for s,(_,_,j) in zip(scales,V) if j==m)%r==r-1
    assert sum(s for s,(_,_,j) in zip(scales,V) if j<m)%r==sum(w)*inv%r
    return V,E,B,H


def exhaust():
    count=0
    for r in (3,5,7):
        for w in product(range(1,r),repeat=3):
            a=(r-1,1,2)
            V,E,B,H=matrices(a,w,r)
            assert rank([row[:len(E)] for row in H],r)==len(V)-1
            assert rank(H,r)==len(V)
            count+=1
    print('weight schedules with signed cancellations',count)
    V,E,B,H=matrices((1,2,3),(1,2,4),7)
    bins=Counter()
    for h in range(5):
        for J in combinations(range(len(E)),h):
            J=set(J)
            small=[[z for k,z in enumerate(v[:len(E)]) if k not in J] for v in H]
            c=components(len(V),E,J)
            assert rank(small,7)==len(V)-c
            bins[h,c-1]+=1
    print('deletions, extra components',sorted(bins.items()))
    # Given a compatible boundary, impose arbitrary values on chords.
    # Exhaust every chord assignment at order 5 by direct elimination.
    r=5
    V,E,B,H=matrices((1,2,3),(1,2,4),r)
    for good in (False,True):
        boundary=[1,2,2,3,1,4]
        t0=2
        u=[(t0-2*x-3*y)%r for x,y in zip(boundary[::2],boundary[1::2])]
        t=(sum(a*b for a,b in zip(u,(1,2,4)))+int(not good))%r
        mat=[row[:len(E)]+[((t if j==3 else t0)-sum(x*y for x,y in zip(row[len(E):],boundary)))%r]
             for row,(_,_,j) in zip(H,V)]
        piv=[]
        for i in range(len(E)):
            k=len(piv)
            p=next((p for p in range(k,len(V)) if mat[p][i]),None)
            if p is None:
                continue
            mat[k],mat[p]=mat[p],mat[k]
            mat[k]=[v*pow(mat[k][i],-1,r)%r for v in mat[k]]
            for h in range(len(V)):
                if h!=k:
                    mat[h]=[(x-mat[h][i]*y)%r for x,y in zip(mat[h],mat[k])]
            piv.append(i)
        free=[i for i in range(len(E)) if i not in piv]
        hits=0
        for a in product(range(r),repeat=len(free)):
            sol=[0]*len(E)
            for i,b in zip(free,a):
                sol[i]=b
            for j,p in enumerate(piv):
                sol[p]=(mat[j][-1]-sum(mat[j][i]*sol[i] for i in free))%r
            if all(sum(x*y for x,y in zip(row,sol+boundary))%r==(t if j==3 else t0)
                   for row,(_,_,j) in zip(H,V)):
                hits+=1
        print('compatible flows',good,hits)
        assert hits==(r**(len(E)-len(V)+1) if good else 0)


if __name__=='__main__':
    exhaust()
