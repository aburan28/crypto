"""Finite exhaustive tests of the distribution, increments and support count."""
from collections import Counter
from itertools import product,combinations
from math import comb
from cycles38 import rank


def increments():
    # F3 includes zero as a base slice for this abstract identity test.
    p=3
    fs=list(product(range(p),repeat=p))
    hist=Counter()
    for f,h,g in product(fs,repeat=3):
        counts=[Counter((f[x]+h[y]+g[(t-x-y)%p])%p for x,y in product(range(p),repeat=2))
                for t in range(p)]
        for z in fs:
            error=max(p*p-c[v] for c,v in zip(counts,z))
            feasible=(z[0]-2*z[1]+z[2])%p==0
            hist[feasible,error]+=1
            if 16*error<=p*p:
                assert feasible
                assert all((f[(x+1)%p]-f[x]-z[1]+z[0])%p==0 for x in range(p))
    print('function triples x tags',sum(hist.values()),'exact',hist[True,0],
          'best wrong max misses',min(v for good,v in hist if not good))
    # If g can see the slice directly, every wrong constant passes.
    wrong=(0,0,1)
    assert all((0+0+wrong[t])%p==wrong[t] for x,y,t in product(range(p),repeat=3))
    print('slice-dependent closure wrong misses 0')


def law():
    p=5
    tests=0
    max_tv=0
    for A,B in product(combinations(range(p),2),repeat=2):
        W=[(x+y)%p for x,y in product(A,B)]
        V=len(W)
        counts=Counter(W)
        chi=sum((p*counts[i]-V)**2 for i in range(p))
        double=Counter((a+b)%p for a,b in product(W,repeat=2))
        assert sum(double.values())==V**2
        assert all(p*abs(p*double[i]-V**2)<=chi for i in range(p))
        assert sum(counts[i]**2 for i in range(p))*p*p==chi+p*V*V
        for offset in range(p):
            data=[Counter(),Counter(),Counter()]
            for a,b in product(range(p),repeat=2):
                x,y=(offset-a)%p,(1-b)%p
                z=(y+offset-x)%p
                for counter,pair in zip(data,[(x,y),(x,z),(y,z)]):
                    counter[pair]+=double[a]*double[b]
            assert all(sorted(c.values())==sorted(data[0].values()) for c in data)
            assert all(sum(c.values())==V**4 for c in data)
            max_tv=max(max_tv,sum(abs(p*double[i]-V**2) for i in range(p)))
            tests+=1
    print('double-word laws with offsets',tests,'max TV numerator over 160',max_tv)


def slot():
    # Pack each slot by an independent ordered draw. Count cases in which
    # arbitrary remaining addresses can leave no singleton occurrences.
    checks=0
    for n in (3,4,5):
        for f,c,t in [(2,1,1),(2,1,2),(3,2,1),(3,2,2)]:
            k=(f+c)*t//2
            total=0
            for W in product(range(n),repeat=f*t):
                cnt=Counter(W)
                if sum(v==1 for v in cnt.values())<=c*t:
                    assert len(cnt)<=k
                    total+=1
                checks+=1
            if k<=n:
                assert total<=comb(n,k)*k**(f*t)
    print('one-slot free tuples',checks)


def union():
    # All two-attempt anchor reductions on binary slots with sums 0..7 mod 7.
    # Zeros among individual synthetic entries are allowed in this incidence test.
    p=7
    words=list(product((0,1),repeat=3))
    value={w:sum(v<<i for i,v in enumerate(w))%p for w in words}
    records=[]
    for a,b in product(words,repeat=2):
        for i,s in product(range(2),(1,-1)):
            demand=(s*(1+i)-value[a]-value[b])%p
            opts=[]
            for w in words:
                if value[w]!=demand:
                    continue
                f=[sum(u[j]==k for u in [a,b,w]) for j in range(3) for k in range(2)]
                opts.append(f+[s*(i==0),s*(i==1)])
            records.append(opts)
    hist=Counter()
    def g(M):
        return rank(M,p)-rank([v[:-2] for v in M],p)
    for first,second in product(records,repeat=2):
        all_rows=first+second
        one,full=g([first[0],second[0]]),g(all_rows)
        assert 0<=one<=full<=1
        hist[one,full]+=1
        if one:
            assert first[0][:-2]==second[0][:-2]
    print('binary slots two-attempt (first,union) histogram',sorted(hist.items()))
    pool=records[::13]
    hist.clear()
    for batch in combinations(pool,4):
        one=g([A[0] for A in batch])
        full=g(sum(batch,[]))
        assert 0<=one<=full<=1
        hist[one,full]+=1
    print('four-attempt subsets from stride 13',sorted(hist.items()))


if __name__=='__main__':
    increments()
    law()
    slot()
    union()
