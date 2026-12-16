"""Exact tests for sampled linear constraints and dense functional equations."""
from collections import Counter
from itertools import combinations, product
from math import comb
from incidence import rank, CHAIN


def stability():
    # All functions and all target slices on the order-five group.
    r = 5
    slopes = Counter()
    for f in product(range(r),repeat=r):
        for T in range(r):
            vals = Counter((f[x]+2*f[y]+3*f[(T-x-2*y)*2%r])%r
                           for x,y in product(range(r),repeat=2))
            z,hits = vals.most_common(1)[0]
            bad = r*r-hits
            dif = []
            for h in range(r):
                g,n = Counter((f[(x+h)%r]-f[x])%r for x in range(r)).most_common(1)[0]
                assert r*n >= r*r-2*bad
                dif.append(g)
            if 6*bad < r*r:
                assert all(v == j*dif[1]%r for j,v in enumerate(dif))
                slopes[bad] += 1
                c,n = Counter((v-dif[1]*x)%r for x,v in enumerate(f)).most_common(1)[0]
                assert r*n >= r*r-2*bad
                if 7*bad < r*r:
                    assert z==(dif[1]*T+6*c)%r
    # Nonzero error within the stability regime.
    r=101
    f=[(11*i+8+int(i in (1,7)))%r for i in range(r)]
    bad = sum((f[x]+2*f[y]+3*f[(9-x-2*y)*pow(3,-1,r)%r]-11*9-6*8)%r!=0
              for x,y in product(range(r),repeat=2))
    assert 0 < bad*7 < r*r
    for h in range(r):
        diffs = Counter((f[(x+h)%r]-f[x])%r for x in range(r))
        assert diffs[11*h%r]*r>=r*r-2*bad
    print('dense slices',5**6,'small_error',sorted(slopes.items()),'noisy_bad',bad,'of',r*r)


def validation():
    # Use distinct anchor values for slots 2 and 3, then fix a target.
    # Slots for the three tests are disjoint from both anchor slots.
    r=13
    A,B=(0,1,2),(3,4,5)
    available=sorted(set(range(r))-set(A+B))
    d=len(A+B)+2
    targets=(5,8)
    rep={}
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            v=[0]*d
            v[i],v[len(A)+j],v[-2]=-2,-3,1
            rep.setdefault((targets[0]-2*x-3*y)%r,tuple(v))
    def edges(slots):
        out=[]
        for xs in product(*slots):
            if not all(x in rep for x in xs):
                continue
            for w in CHAIN:
                t=sum(a*x for a,x in zip(w,xs))%r
                if t in targets:
                    v=[sum(a*rep[x][i] for a,x in zip(w,xs))%r for i in range(d)]
                    v[-2+targets.index(t)]-=1
                    out.append((xs,tuple(v)))
        return out
    counts=Counter()
    for a in combinations(available,2):
        for b in combinations(sorted(set(available)-set(a)),2):
            for c in combinations(sorted(set(available)-set(a+b)),2):
                rows=edges((a,b,c))
                test=sorted(rows)
                basis=[]
                chosen=set()
                for xs,v in test:
                    if rank(basis+[v],r)>len(basis):
                        basis.append(v)
                        chosen.update(xs)
                assert len(chosen)<=3*len(basis)
                cert=[v for xs,v in rows if set(xs)<=chosen]
                assert rank(cert,r)==rank([v for _,v in rows],r)==len(basis)
                counts[len(basis)]+=1
    print('anchor values covered',len(rep),'ordered disjoint test blocks by rank',sorted(counts.items()))
    assert len(counts)>1


def traces():
    r=3
    counts=Counter()
    vectors=list(product(range(r),repeat=2))
    for sample in combinations(vectors,6):
        patterns=set()
        for f in vectors:
            mask=tuple(i for i,v in enumerate(sample) if sum(a*b for a,b in zip(f,v))%r==0)
            basis=[]
            for i in mask:
                if rank(basis+[sample[i]],r)>len(basis):
                    basis.append(sample[i])
            closure=tuple(i for i,v in enumerate(sample) if rank(basis+[v],r)==len(basis))
            assert closure==mask
            patterns.add(mask)
        assert len(patterns)<=sum(comb(6,j) for j in range(3))
        counts[len(patterns)]+=1
    print('zero trace counts',sorted(counts.items()))


if __name__=='__main__':
    stability()
    validation()
    traces()
