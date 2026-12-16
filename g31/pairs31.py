"""Matching and overlap checks on all tiny bipartite relations."""
from itertools import product
import numpy as np


def main():
    # Use the full space of draws, including duplicate point values.
    r=3
    x,y,u,v=np.indices((r,)*4)
    examples=overlap=ties=slack=0
    for code in range(1<<(r*r)):
        graph=np.array([(code>>j)&1 for j in range(r*r)]).reshape(r,r)
        a,b,c,d=graph[x,u],graph[x,v],graph[y,u],graph[y,v]
        edges=a+b+c+d
        adjacent=a*b+c*d+a*c+b*d
        best=(edges>0).astype(int)+((a*d+b*c)>0)
        assert (edges-adjacent<=best).all()
        assert int(edges.sum())==4*int(graph.sum())*r*r
        assert adjacent.sum()==2*r*((graph.sum(axis=1)**2).sum()+(graph.sum(axis=0)**2).sum())
        slack+=int((edges-adjacent<best).all())
        # Delete any one vertex and check 1-Lipschitz resampling.
        for axis in range(4):
            assert np.ptp(best,axis=axis).max()<=1
        if (a*b).sum()!=int(graph.sum())**2:
            overlap+=1
        examples+=edges.size
        ties+=int((best==2).sum())
    print('binary_graphs cases perfect_pairs nonindependent_shared_event strict_every_draw',512,examples,ties,overlap,slack)
    # Weighted residual counts are pairwise uncorrelated for two address pairs
    # sharing one occurrence because every row has the same conditional mean.
    r=5
    points=np.indices((r,)*4)
    x,y,u,v=points
    total=0
    for multiplicity in product(range(3),repeat=r):
        f=np.array(multiplicity)
        A=f[(1-x-u)%r]+f[(2-x-u)%r]
        B=f[(1-x-v)%r]
        C=f[(3-y-u)%r]
        assert (A*B).sum()*A.size==A.sum()*B.sum()
        assert (A*C).sum()*A.size==A.sum()*C.sum()
        total+=1
    print('multiplicities matched_second_moments',total)


if __name__=='__main__':
    main()
