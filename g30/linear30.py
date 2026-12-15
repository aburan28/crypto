"""Finite F_r rank after eliminating one or two private columns per block."""
from collections import Counter
import numpy as np


def reduce_block(rows,n,r,l):
    # Row format (common point IDs, common weight, private coefficients, tag, sign).
    # Emit original row combinations giving a basis of the local left kernel.
    piv={}
    reduced=[]
    for j,(ids,w,x,t,s) in enumerate(rows):
        v=np.array(x,dtype=np.int64)%r
        assert len(v)==l
        u={j:1}
        for i in range(l):
            if not v[i]:
                continue
            if i not in piv:
                h=pow(int(v[i]),-1,r)
                piv[i]=(v*h%r,{a:b*h%r for a,b in u.items()})
                break
            d=int(v[i])
            y,z=piv[i]
            v=(v-d*y)%r
            for a,b in z.items():
                u[a]=(u.get(a,0)-d*b)%r
        else:
            assert not v.any()
            z=Counter()
            for a,b in u.items():
                A,c,_,tag,sign=rows[a]
                for i in A:
                    z[i]+=c*b
                z[n+tag]+=sign*b
            reduced.append(({a:b%r for a,b in z.items() if b%r},u))
    return len(piv),reduced


def echelon(A,r,n):
    # Keep the original row IDs used for pivots. Small primes only.
    assert r<10**8 and A.dtype==np.int64
    idx=np.arange(len(A))
    rank=0
    for i in range(A.shape[1]):
        if i==n:
            h=rank
        nz=np.flatnonzero(A[rank:,i])
        if not len(nz):
            continue
        j=rank+nz[0]
        idx[[j,rank]]=idx[[rank,j]]
        A[[j,rank]]=A[[rank,j]]
        A[rank,i:]=A[rank,i:]*pow(int(A[rank,i]),-1,r)%r
        ix=rank+nz[1:]
        A[ix,i:]=(A[ix,i:]-A[ix,i,None]*A[rank,i:])%r
        rank+=1
    return (h,rank-h),idx[:rank]


class Stream:
    def __init__(self,n,q,r,k,keep):
        self.n,self.q,self.r=n,q,r
        self.limit=n-(k-1)    # equal pool coefficients, sharpen for U in the caller.
        self.keep=keep
        self.local=0
        self.basis=[]
        self.pending=[]
        self.rank=(0,0)
        self.certificate=None

    def insert(self,rows,block,l):
        local,red=reduce_block(rows,self.n,self.r,l)
        self.local+=local
        if self.rank!=(self.limit,1):
            self.pending.extend((v,(block,u) if self.keep else None) for v,u in red if v)
            if len(self.pending)>=max(512,4*self.n):
                self.flush()

    def matrix(self,data):
        A=np.zeros((len(data),self.n+self.q),dtype=np.int64)
        for j,(v,_) in enumerate(data):
            for i,w in v.items():
                A[j,i]=w
        return A

    def flush(self):
        if self.pending:
            data=self.basis+self.pending
            self.pending=[]
            self.rank,ids=echelon(self.matrix(data),self.r,self.n)
            self.basis=[data[i] for i in ids]
            h,g=self.rank
            assert h<=self.limit and g<=1
            if self.keep and g and self.certificate is None:
                self.certificate=self.recover()
        h,g=self.rank
        return (self.local+h,g)

    def recover(self):
        # Selected original augmented rows have exactly one useful dependency.
        A=self.matrix(self.basis)
        m=len(A)
        n,r=self.n,self.r
        W=np.column_stack((A,np.eye(m,dtype=np.int64)))
        h=0
        for i in range(n):
            nz=np.flatnonzero(W[h:,i])
            if len(nz):
                j=h+nz[0]
                W[[h,j]]=W[[j,h]]
                W[h]=W[h]*pow(int(W[h,i]),-1,r)%r
                ix=h+nz[1:]
                W[ix]=(W[ix]-W[ix,i,None]*W[h])%r
                h+=1
        assert h==m-1 and not W[h,:n].any() and W[h,n:n+self.q].any()
        out=Counter()
        for c,(_, (b,u)) in zip(W[h,n+self.q:],self.basis,strict=True):
            for j,x in u.items():
                out[b,j]+=int(c)*x
        return {i:v%r for i,v in out.items() if v%r}
