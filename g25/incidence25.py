"""Finite shifted incidence. All ranks use the actual toy group order."""
from itertools import combinations, product
from collections import defaultdict
import numpy as np


def digits(m,D):
    return sorted({a*D**k+e for k in range(m)
                   for a in range(-D,D+1) for e in (-1,0,1)})


def words(anchors,shifts,r):
    return [(i,pool,x,s,(x+s)%r) for i,(pool,x) in enumerate(anchors)
            for s in shifts[pool]]


def stream(W,T,r):
    groups=defaultdict(list)
    index=defaultdict(list)
    for i,(a,pool,x,s,y) in enumerate(W):
        groups[pool].append(i)
        index[pool,y].append(i)
    for a,b,c in combinations(sorted(groups),3):
        for i,j in product(groups[a],groups[b]):
            x,y=W[i][-1],W[j][-1]
            if x==y:
                continue
            for t,v in enumerate(T):
                for sign in ((1,-1) if len(T)==2 else (1,)):
                    z=(sign*v-x-y)%r
                    if z in (x,y):
                        continue
                    for k in index[c,z]:
                        yield (i,j,k),t,sign


def rank_pair(A,n,r):
    # Pivot first on point columns, then on the tag columns.
    k=0
    for i in range(A.shape[1]):
        if i==n:
            h=k
        nz=np.flatnonzero(A[k:,i])
        if not len(nz):
            continue
        j=k+int(nz[0])
        A[[j,k]]=A[[k,j]]
        A[k,i:]=A[k,i:]*pow(int(A[k,i]),-1,r)%r
        a=k+nz[1:]
        A[a,i:]=(A[a,i:]-A[a,i,None]*A[k,i:])%r
        k+=1
    return h,k-h


def matrices(W,rows,q,r,which):
    phys={v:i for i,v in enumerate(sorted({w[-1] for w in W}))}
    n=max((w[0] for w in W),default=-1)+1
    dim={'anchors':n,'slopes':2*n,'words':len(W),'points':len(phys)}[which]
    A=np.zeros((len(rows),dim+q),dtype=np.int64)
    for i,(J,t,sign) in enumerate(rows):
        A[i,dim+t]=sign%r
        for j in J:
            a,pool,x,s,y=W[j]
            if which=='words':
                A[i,j]=1
            elif which=='points':
                A[i,phys[y]]=1
            else:
                A[i,a]=1
                if which=='slopes':
                    A[i,n+a]=s%r
    return A,dim


def measure(W,rows,q,r,crosscheck=None):
    z=[]
    for name in ('anchors','slopes','words','points'):
        A,n=matrices(W,rows,q,r,name)
        if crosscheck is not None:
            a=crosscheck(A[:,:n].tolist(),r)
            b=crosscheck(A.tolist(),r)
        h,g=rank_pair(A,n,r)
        if crosscheck is not None:
            assert (a,b)==(h,h+g)
        z.append((h,g))
    (a,ga),(b,gb),(c,gc),(d,gd)=z
    assert ga>=gb>=gc and gd>=gc and a<=b<=c and d<=c
    return tuple(z)
