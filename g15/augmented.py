"""Exact joint counting over base points AND targets. Tiny synthetic groups."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction
from fibers import patterns,rank,netrank


def test(r,m,n,t,signed):
    d = n*m
    rows = list(patterns([n]*m,signed))
    pair = [(v,j) for v in rows for j in range(t)]
    # Offline truth for every base and full target tuple. Bit positions index
    # complete assignments. No rank argument in the event mask computation.
    assignments = list(product(range(r),repeat=d+t))
    masks = []
    for v,j in pair:
        masks.append(sum(1 << i for i,x in enumerate(assignments)
                         if (sum(a*b for a,b in zip(v,x))-x[d+j])%r==0))
    whole = (1 << len(assignments))-1
    seen = one = neutral = 0
    bysize = Counter()
    for q in range(2,d+2):
        for c in combinations(range(len(pair)),q):
            mat,labels = zip(*(pair[i] for i in c))
            # Enumerate nonzero coefficients directly, normalized at index zero.
            # Independent rows after dropping the first rule out smaller circuits.
            if rank(mat[1:],r) != q-1:
                continue
            if rank(mat,r)==q:
                continue
            coeff = next(((1,)+u for u in product(range(1,r),repeat=q-1)
                          if all(sum(a*b for a,b in zip((1,)+u,col))%r==0
                                 for col in zip(*mat))),None)
            if coeff is None:
                continue
            nonzero = any(sum(a for a,j in zip(coeff,labels) if j==i)%r for i in range(t))
            assert int(nonzero) == netrank(mat,labels,t,r)
            body = whole
            for i in c:
                body &= masks[i]
            assert body.bit_count() == r**(d+t-q+(not nonzero))
            if nonzero:
                seen |= body
                if len(set(labels))==q:
                    one |= body
                bysize[q] += 1
            else:
                neutral += 1
    # Check circuit coverage against independent Gaussian elimination on the
    # entire pool, including several witnesses of the same target.
    counts = []
    for i in range(len(assignments)):
        have = [pair[j] for j,x in enumerate(masks) if x >> i & 1]
        counts.append(len(have))
        g = netrank([a for a,j in have],[j for a,j in have],t,r)
        assert (g>0) == bool(seen >> i & 1)
    mean = Fraction(t*len(rows),r)
    assert Fraction(sum(counts),len(counts)) == mean
    assert sum((x-mean)**2 for x in counts)/len(counts) == mean*Fraction(r-1,r)
    assert seen.bit_count() <= sum(r**(d+t-q)*k for q,k in bysize.items())
    assert one & ~seen == 0
    print('r m n t signed',r,m,n,t,signed,'assignments',len(counts),'net hits one/all',
          one.bit_count(),seen.bit_count(),'neutral circuits',neutral,
          'net circuits',sorted(bysize.items()),'mean rows',mean)


def pivots(n,q):
    # Fixed pivot set in one slot. Reveal pivot hits, pair ids, and the odd
    # unpaired index. Check the 2^(-new pairs) survival bound for every pattern.
    r = 5
    checked = 0
    for s in range(n//4+1):
        for symbols in product(range(n),repeat=q):
            coeff = [1+(sum(x for x in symbols if x<s)+j)%(r-1) for j in range(q)]
            # Once pair names and pivot outcomes are fixed these coefficients
            # do not depend on which member of any pair is selected.
            pairs = [(x-s)//2 if s<=x<s+2*((n-s)//2) else -1 for x in symbols]
            ids = set(pairs)-{-1}
            if not ids:
                continue
            fixed = [pairs.index(z) for z in ids]
            ways = 0
            for bits in product(range(2),repeat=len(ids)):
                sample = list(symbols)
                for j,v in zip(fixed,bits):
                    sample[j] = s+2*pairs[j]+v
                ways += all(sum(a for x,a in zip(sample,coeff) if x==i)%r==0
                            for i in range(s,n))
            assert ways <= 1
            checked += 1
    print('pair orientation checks',checked)


if __name__=='__main__':
    test(5,2,1,2,True)
    test(3,3,1,2,True)
    test(3,2,2,2,False)
    test(3,2,2,2,True)
    pivots(8,4)
