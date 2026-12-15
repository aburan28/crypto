"""Power flattenings at actual rational points with point-dependent rescaling."""
from projective37 import add,affine_point,fixture,power
import numpy as np


def rank(A,p):
    Z=np.array(A,dtype=np.int64)%p
    n=0
    for j in range(Z.shape[1]):
        pivots=np.flatnonzero(Z[n:,j])
        if not len(pivots):
            continue
        b=n+int(pivots[0])
        Z[[n,b]]=Z[[b,n]]
        row=Z[n,j:]*pow(int(Z[n,j]),-1,p)%p
        Z[n+1:,j:]=(Z[n+1:,j:]-Z[n+1:,j:j+1]*row)%p
        n+=1
    return n


def panel(start):
    E=fixture(start,a=59)
    p=E.p
    pts=E.points
    print('fixture',p,E.a,E.c,E.r)
    left=pts[1:211]
    right=pts[221:431]
    x=np.array([affine_point(v,1+(17*i)%101) for i,v in enumerate(left)],dtype=np.int64).T[:,:,None]
    y=np.array([affine_point(v,1+(37*i)%107) for i,v in enumerate(right)],dtype=np.int64).T[:,None,:]
    grid=add(x,y,p,E.a,E.c)
    z=grid[2]
    control=np.array([[int(E.plus(i,j) is None) for j in right] for i in left])
    assert np.array_equal(1-power(z,p-1,p),control)
    for e in (1,2,4,8,16,32):
        R=power(z,e,p)
        k=rank(R,p)
        assert 3*e+1<=k<=6*e
        print('balanced e rank lower',e,k,3*e+1)
    # Pick one exceptional final residual with no partners on a rectangle.
    x0=x[:,:64,:]
    y0=np.array([affine_point(v) for v in pts[65:129]],dtype=np.int64).T[:,None,:]
    last=add(x0,y0,p,E.a,E.c)[2]
    assert rank(power(last,p-1,p),p)==1
    assert rank(1-power(last,p-1,p),p)==0
    print('blank rectangle rank before final, final power, indicator',rank(power(last,8,p),p),1,0)

    # Two levels above a row subtree. Both outside slots vary across columns.
    outer=np.array([affine_point(v) for v in pts[2:212]],dtype=np.int64).T[:,None,:]
    assert len({E.plus(v,w) for v,w in zip(right,pts[2:212])})==len(right)
    Z=add(grid,outer,p,E.a,E.c)[2]
    for e in (1,8,16):
        k=rank(power(Z,e,p),p)
        assert e*12<len(left) and k<=e*12
        assert k==len(right) or e<=(k-1)*(k+1)*12
        print('nested e rank',e,k)
    # A normalization with two disjoint poles per column.
    q=next(x for x in range(p)
           if pow((x**3+E.a*x+E.c)%p,(p-1)//2,p)==p-1)
    g=np.array([[pow(q-v[0],-1,p) if (v:=E.plus(i,j)) is not None else 0
                 for j in right] for i in left])
    for e in (1,2,4,8,16,32):
        k=rank(power(g,e,p),p)
        assert k>=min(len(right),(len(left)-1)//(2*e))
        print('reciprocal q e rank',q,e,k)
    E.plus.cache_clear()


if __name__=='__main__':
    panel(601)
    panel(947)
