"""Direct linear images of raw port and edge variables, plus scale checks."""
from collections import Counter
from itertools import combinations
from math import comb, log2
from graph23 import lift
from flow23 import rank


def directions(A,r):
    # Homogeneous constraints. Return each coordinate's linear functional
    # on a basis of free variables. Use the entire matrix, including ports.
    A=[row.copy() for row in A]
    piv=[]
    cols=len(A[0])
    for i in range(cols):
        h=len(piv)
        k=next((k for k in range(h,len(A)) if A[k][i]),None)
        if k is None:
            continue
        A[k],A[h]=A[h],A[k]
        inv=pow(A[h][i],-1,r)
        A[h]=[v*inv%r for v in A[h]]
        for j,u in enumerate(A):
            if j!=h and u[i]:
                A[j]=[(x-u[i]*y)%r for x,y in zip(u,A[h])]
        piv.append(i)
    free=[i for i in range(cols) if i not in piv]
    out=[None]*cols
    for j,i in enumerate(piv):
        out[i]=tuple(-A[j][k]%r for k in free)
    for i in free:
        out[i]=tuple(int(i==k) for k in free)
    for row in A:
        active=[(d,v) for d,v in zip(row,out) if d]
        assert all(sum(d*v[k] for d,v in active)%r==0 for k in range(len(free)))
    return out


def project(v,r):
    d=pow(next(x for x in v if x),-1,r)
    return tuple(x*d%r for x in v)


def check(m):
    r=17
    D=m*(m-1)
    N=D+1
    V,E,B=lift(m,[[(i+k)%N for i in range(N)] for k in range(D)])
    n=len(E)
    a=list(range(1,m+1))
    w=a[:-1]+[m+1]
    H=[[0]*(n+D) for _ in V]
    for i,(u,v,j,k) in enumerate(E):
        H[u][i]=a[k]
        H[v][i]=a[k] if k else w[j]
    for i,(u,j,k) in enumerate(B):
        H[u][n+i]=a[k]
    # First fix every boundary value.
    fixed=directions([row[:n] for row in H],r)
    assert len(fixed[0])==n-len(V)+1
    grouped=Counter(project(v,r) for v in fixed)
    exceptional=sum(comb(h,2) for h in grouped.values())
    assert exceptional==(D if m==3 else 0)
    # Free raw representations subject to m fixed inputs.
    for j in range(m):
        H.append([0]*n+[a[k] if l==j else 0 for u,l,k in B])
    raw=directions(H,r)
    assert len(raw[0])==len(fixed[0])+m*(m-2)
    ids=[project(v,r) for v in raw]
    assert len(set(ids[:n]))==n
    assert not set(ids[:n])&set(ids[n:])
    if m==3:
        for i,j in combinations(range(n),2):
            assert rank([raw[i],raw[j]],r)==2
    print('m vertices edges ports fixed_exceptions raw_independent_pairs',
          m,len(V),n,D,exceptional,comb(n,2)+n*D)


def scales():
    for m in (3,4,5,8):
        previous=float("inf")
        for b in (256,1024,4096):
            V=(2*b*b-1)*(m+1)
            B=m*(m-1)
            E=(m*V-B)//2
            assert m*(V-1)-2*E==B-m
            logq=2*log2(E)-6*log2(b)
            tail=(b+1)*logq+b*(B//m)
            assert logq<0 and tail<previous
            previous=tail
            assert 2*b/m+6*log2(b)+log2(3*b)<b
            print('proxy m b log2_ratio log2_first_tail_term',m,b,
                  f'{logq:.4f}',f'{tail:.2f}')
        assert previous<0


if __name__=='__main__':
    check(3)
    check(4)
    check(5)
    scales()
