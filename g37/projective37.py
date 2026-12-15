"""Complete addition and an explicitly expanded tensor for synthetic checks."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g34'))
from product34 import Curve,fixture


def affine_point(P,scale=1):
    if P is None:
        return (0,scale,0)
    return P[0]*scale,P[1]*scale,scale


def add(A,B,p,a,b):
    # Factored form of the (2,2) law for Y=0, Renes, Costello and Batina sec. 3.
    x,y,z=A
    u,v,w=B
    xx,yy,zz=x*u%p,y*v%p,z*w%p
    xy,xz,yz=(x*v+y*u)%p,(x*w+z*u)%p,(y*w+z*v)%p
    t=(a*xz+3*b*zz)%p
    d=(3*xx+a*zz)%p
    e=(3*b*xz+a*(xx-a*zz))%p
    return (xy*(yy-t)-yz*e)%p, ((yy-t)*(yy+t)+d*e)%p, (yz*(yy+t)+xy*d)%p


def power(Z,n,p):
    R=1
    while n:
        if n%2:
            R=R*Z%p
        Z=Z*Z%p
        n//=2
    return R


def lift_grid(E,entries,slots):
    # All dimensions are retained. The complete addition tree is evaluated
    # on broadcast coordinates without point dictionary lookups.
    assert E.p<2000 and 0<=E.a<E.p and 0<E.c<E.p
    leaves=[]
    for j,indices in enumerate(slots):
        shape=[1]*len(slots)
        shape[j]=len(indices)
        points=[affine_point(entries[i][0]) for i in indices]
        leaves.append(tuple(np.array([P[k] for P in points],dtype=np.int64).reshape(shape)
                            for k in range(3)))
    while len(leaves)>1:
        leaves=[add(leaves[i],leaves[i+1],E.p,E.a,E.c) if i+1<len(leaves) else leaves[i]
                for i in range(0,len(leaves),2)]
    return leaves[0]


def evaluator(E,entries,slots):
    grid=lift_grid(E,entries,slots)
    p=E.p
    stats=Counter()
    first=[entries[i][1] for i in slots[0]]
    lengths=tuple(map(len,slots))
    @lru_cache(None)
    def evaluate(u):
        stats['nodes']+=1
        X,Y,Z=add(grid,affine_point(E.neg(u)),p,E.a,E.c)
        assert Z.shape==lengths
        assert np.all((Z!=0)|((X==0)&(Y!=0)))
        hit=1-power(Z,p-1,p)
        assert np.all((hit==0)|(hit==1))
        stats['entries']+=hit.size
        out={}
        # Sum on all other axes before any masking. The test pays for
        # the entire indicator grid, including every zero.
        for j,d0 in enumerate(first):
            group=hit[j]
            count=int(group.sum())
            digits=[count*d0]
            for t,indices in enumerate(slots[1:]):
                axes=tuple(k for k in range(len(slots)-1) if t!=k)
                n=group.sum(axis=axes)
                digits.append(sum(int(n[k])*entries[i][1] for k,i in enumerate(indices)))
            out[d0]=[count%p]+[z%p for z in digits]
        return out
    return evaluate,stats


def tests():
    for p,a,b,r in [(5,2,1,7),(7,2,1,5)]:
        E=Curve(p,a,b,r)
        stats=Counter()
        for U,V,i,j in product(E.points,E.points,range(1,p),range(1,p)):
            R=E.plus(U,V)
            X,Y,Z=add(affine_point(U,i),affine_point(V,j),p,a,b)
            assert any((X,Y,Z))
            assert 1-power(Z,p-1,p)==int(R is None)
            if R is None:
                assert X==Z==0 and Y
            else:
                assert (X,Y)==(Z*R[0]%p,Z*R[1]%p)
            stats['total']+=1
            stats['opposite']+=V==E.neg(U)
            stats['double']+=U==V
            stats['identity']+=U is None or V is None
        print('field',p,a,b,r,dict(sorted(stats.items())))
    # Over F5 on y^2=x^3+x the difference is two-torsion.
    assert add(affine_point(None),affine_point((0,0)),5,1,0)==(0,0,0)
    print('rational two-torsion failure detected')


if __name__=='__main__':
    tests()
