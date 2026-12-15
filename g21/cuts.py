"""Direct combinatorial tests of the private point, cut and span arguments."""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from common import mask, rank


def private_points():
    n,m = 6,3
    all_sets = [sum(1<<i for i in S) for S in combinations(range(n),m)]
    tested = 0
    for q in (1,2,3,4):
        for rows in combinations_with_replacement(all_sets,q):
            H = sum((x&y).bit_count()**2 for i,x in enumerate(rows) for j,y in enumerate(rows) if i!=j)
            sums = [sum((x&y).bit_count() for j,y in enumerate(rows) if i!=j) for i,x in enumerate(rows)]
            assert min(sums)**2 <= H
            tested += 1
    # A common point in all rows requires squared-overlap accounting,
    # even when other occurrences of that point outnumber the lost positions.
    print('multisets tested',tested)


def cut():
    tested = 0
    for n,m,k in ((5,3,5),(6,4,4)):
        choices = list(combinations(range(n),m))
        for sets in combinations_with_replacement(choices,k):
            blocks = [set(t) for t in sets]
            for den in (2,4):
                good = [i for i,s in enumerate(blocks)
                        if den*len(s & set().union(*(z for j,z in enumerate(blocks) if i!=j)))>=m]
                if not good:
                    continue
                counts = []
                for bits in range(1<<k):
                    other = set().union(*(s for i,s in enumerate(blocks) if bits>>i&1))
                    counts.append(sum(not (bits>>i&1) and 2*den*len(blocks[i]&other)>=m for i in good))
                # Each good block is on the test side and gets half the
                # repeated coordinates on the opposite side with chance >=1/4.
                assert 4*sum(counts)>=len(good)*len(counts)
                tested += 1
    print('cut tests',tested)


def compression():
    # Exhaust a tiny joint event, including a vector chosen after two tags
    # are seen. The sample is taken independently afterwards.
    n,m,r,j,s = 6,2,3,1,2
    rows = [tuple(1 if i==a else 2 if i==b else 0 for i in range(n))
            for a,b in combinations(range(n),m)]
    good = compressed = 0
    for x,y in combinations(rows,2):
        U = {tuple((a*z+b*t)%r for z,t in zip(x,y)) for a,b in product(range(r),repeat=2)}
        supp = {mask(v) for v in U if mask(v).bit_count()<=s*m*j}
        for a,b in product(map(mask,rows),repeat=2):
            if any((v&a)==a and (v&b)==b for v in supp):
                good += 1
            for sample in range(1<<n):
                W = 0
                for v in supp:
                    if not v&sample:
                        W |= v
                compressed += W&a==a and W&b==b
    assert good*(1<<n) <= compressed*2**(m*s)
    print('two-tag event hits joint_sample_hits sample_count',good,compressed,1<<n)


def budget():
    # Verify integer split sizes, lightest tags, and normalized witness counts.
    count = 0
    for m in (64,65,127,256):
        for B in (2,m*m-1,m*m,m*m+1,2*m*m-1,2*m*m,5*m*m+1,11*m*m):
            s = max(1,B//(2*m*m))
            assert B <= 4*m*m*s
            for k in {2,3,B,B//(m*m),B//(m*m)+1,B//(m*m)+2}:
                if k<2 or k>B or k*m*m<=B:
                    continue
                assert 2*s <= k
                # j^2 <= J*B/(k-s+1) gives j <= sqrt(2J)*m.
                assert B <= 2*m*m*(k-s+1)
                count += 1
    assert all((2*j-1)**j*2 >= (2*j)**j for j in range(1,257))
    # Stress the large-arity exponents at their smallest admissible m.
    # m^2 delta terms are paid by the powers in the final union bound.
    for m in range(64,1025):
        assert m*m <= 2**m and m**3 <= 2**m and m>=64
        assert m//32 >= 2 and m//64>=1
    print('integer boundaries',count,'arity checks through 1024')


if __name__ == '__main__':
    private_points()
    cut()
    compression()
    budget()
