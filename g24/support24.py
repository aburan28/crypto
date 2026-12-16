"""Finite support diagnostics. Return ranks and bounds only."""
from itertools import product
import numpy as np


def stats(M,H,n,q,r):
    k=len(M)
    assert r<20000 and k==len(H)
    if not k:
        return 0,0,0
    A=np.array(M,dtype=np.int64)%r
    B=np.array(H,dtype=np.int64)%r
    R=np.concatenate([A,B,np.eye(k,dtype=np.int64)],axis=1)
    piv=0
    for j in range(n):
        nz=np.flatnonzero(R[piv:,j])
        if not len(nz):
            continue
        z=piv+int(nz[0])
        R[[piv,z]]=R[[z,piv]]
        R[piv,j:]=R[piv,j:]*pow(int(R[piv,j]),-1,r)%r
        t=piv+nz[1:]
        R[t,j:]=(R[t,j:]-R[t,j,None]*R[piv,j:])%r
        piv+=1
    assert not R[piv:,:n].any()
    J=R[piv:,n:n+q]
    W=R[piv:,n+q:]
    hits=np.flatnonzero(J.any(axis=1))
    if not len(hits):
        return piv,0,0
    support=W[hits]
    assert not (support@A%r).any()
    assert np.array_equal(support@B%r,J[hits])
    g=0
    for j in range(q):
        nz=np.flatnonzero(J[g:,j])
        if not len(nz):
            continue
        z=g+int(nz[0])
        J[[g,z]]=J[[z,g]]
        J[g]=J[g]*pow(int(J[g,j]),-1,r)%r
        J[g+1:]=(J[g+1:]-J[g+1:,j,None]*J[g])%r
        g+=1
    upper=min(np.count_nonzero(support,axis=1))
    assert upper<=piv+1
    return piv,g,int(upper)


def lower(T,r,m=3):
    # Exact minimum centered l1 norm among projected directions.
    if len(T)==2:
        v=T[1],-T[0]
    else:
        v=T[1]-T[2],T[2]-T[0],T[0]-T[1]
    assert any(x%r for x in v)
    norm=min(sum(min(a*x%r,-a*x%r) for x in v) for a in range(1,r))
    d=len(T)
    while d*d*m**(d-1)<norm*norm:
        d+=1
    return d


def rows(points,colors,T,r):
    assert len(set(points))==len(points)
    slots=[[(i,x) for i,x in enumerate(points) if colors[i]==j] for j in range(3)]
    index={x:i for i,x in slots[2]}
    M,H=[],[]
    for j,y in enumerate(T):
        for sign in ((1,-1) if len(T)==2 else (1,)):
            for (i,x),(k,z) in product(*slots[:2]):
                t=index.get((sign*y-x-z)%r)
                if t is None:
                    continue
                a=[0]*len(points)
                a[i]=a[k]=a[t]=sign
                M.append(tuple(a))
                H.append(tuple(int(j==l) for l in range(len(T))))
    return M,H
