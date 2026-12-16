"""Finite address-polynomial check. The moments here are explicitly enumerated."""
from itertools import product
from collections import Counter
from functools import lru_cache


def run(p,r,n):
    v=next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)
    def mult(a,b):
        x,y=a
        z,w=b
        return (x*z+v*y*w)%p,(x*w+y*z)%p
    def add(x,y):
        return (x[0]+y[0])%p,(x[1]+y[1])%p
    zero,one=(0,0),(1,0)
    @lru_cache(None)
    def roots(sums,k):
        e=[one]
        for j in range(1,k+1):
            t=zero
            for i in range(1,j+1):
                t=add(t,mult(e[j-i],sums[i]))
            e.append(mult(t,(-pow(j,-1,p),0)))
        def eval_at(label):
            val=one
            for c in e[1:]:
                val=add(mult(val,label),c)
            return val
        return {z for z in product(range(p),repeat=2) if eval_at(z)==zero}
    stats=Counter()
    # Full two-slot words with distinct addresses and independently varying values.
    for coords in product(range(r),repeat=2*n):
        cells=[[] for _ in range(r)]
        for i,j in product(range(n),repeat=2):
            cells[(coords[i]+coords[n+j])%r].append((i,j))
        for cell in cells:
            H=4
            sums=[zero]*(H+1)
            for z in cell:
                t=one
                for i in range(H+1):
                    sums[i]=add(sums[i],t)
                    t=mult(t,z)
            k=sums[0][0]
            stats['cells']+=1
            stats['empty']+=not cell
            if len(cell)<=H:
                assert roots(tuple(sums),k)==set(cell)
                stats['thin']+=1
            else:
                stats['heavy']+=1
                if k<=H:
                    stats['wrapped']+=1
                    assert roots(tuple(sums),k)!=set(cell)
            if len(cell)==p:
                assert k==0
    print('p r n cap',p,r,n,4,sorted(stats.items()))


if __name__=='__main__':
    run(5,3,3)
    run(7,5,3)
