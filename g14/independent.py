"""Independent counts for single and stacked cube obstructions."""
from collections import Counter
from itertools import product
from math import comb
from bounds import atom_counts, product_bound, single
from predict import parity


def cols(L):
    return [tuple(int(parity(s,x) < 0)^b for x in range(L))
            for s,b in product(range(L),range(2))]


def rank(columns, r):
    basis = {}
    for v in columns:
        row = list(v)
        for j,c in enumerate(row):
            if not c:
                continue
            if j not in basis:
                basis[j] = [u*pow(c,-1,r) % r for u in row]
                break
            row[:] = [(x-c*y)%r for x,y in zip(row,basis[j])]
    return len(basis)


def single_check():
    c = cols(8)
    # Exhaust all supports. No probabilistic estimate enters this check.
    bad = Counter()
    for mask in range(1 << 16):
        sub = [col for j,col in enumerate(c) if mask >> j & 1]
        missing = any(not (mask >> (2*j) & 3) for j in range(1,8))
        constant = bool(mask & 2) or any((mask >> (2*j) & 3)==3 for j in range(1,8))
        defect = rank(sub,17) < 8
        assert defect == (missing or not constant)
        if defect:
            bad[len(sub)] += 1
    # Count sequences with exactly s symbols used by choosing onto functions.
    B = 256
    total = sum(n*sum((-1)**(s-j)*comb(s,j)*j**B for j in range(s+1)) for s,n in bad.items())
    assert total <= 7*14**B+128*8**B
    r0 = 2**255
    assert (total*(r0+1)**8 << (4*8+14)) < 16**B*r0**8
    assert single(B,4,r0) == -14
    print('all 65536 cube supports mod 17, deficient supports',sum(bad.values()),
          'dominant size',max(bad),'B=256 sign tail < 2^-14')


def atom_check():
    # Pair of 2-dimensional cubes. r > k suffices for just the atom bound.
    p,L = 5,4
    C = cols(L)
    hist = Counter()
    for v in product(range(p),repeat=L):
        if not any(v):
            continue
        h = Counter(sum(a*b for a,b in zip(c,v)) % p for c in C)
        hist[tuple(h[i] for i in range(p))] += 1
    peak = max(sum(a[i]*b[(t-i)%p] for i in range(p))
               for a,b,t in product(hist,hist,range(p)))
    assert peak == atom_counts(L,2)[0]
    print('two blocks mod 5, all',sum(hist.values())**2,'nonzero block-normal pairs,',
          'maximum atom',peak,'/ 64')
    for L in (4,8,16,32):
        for k in (2,4,8,16,32):
            # Independent weighted random walk counts. Exercise every nonzero
            # support size rather than relying on convexity.
            middle = []
            for j in range(1,L+1):
                prev = {0:1}
                for _ in range(k):
                    now = Counter()
                    for x,n in prev.items():
                        now[x] += 2*(L-j)*n
                        now[x-1] += j*n
                        now[x+1] += j*n
                    prev = now
                middle.append(prev[0])
            assert max(middle) == atom_counts(L,k)[0]
    print('20 endpoint maxima checked by integer random walks at every support size')


def moment():
    # B=3, m=2, k=2, r=11 > kL. Mixed sign h_z(t) centered separately at z.
    p = 11
    addresses = range(8)
    F = []
    for x in addresses:
        values = [(-1)**((a & 1)^((x & (a >> 1)).bit_count() & 1)) for a in range(p)]
        F.append([p*v-sum(values) for v in values])
    one = [(x,x^a,x^b,x^a^b) for x,a,b in product(addresses,repeat=3)]
    rows = [[F[x][((x&1)*u+((x>>1)&1)*v+(x>>2)*w) % p] for x in addresses]
            for u,v,w in product(range(p),repeat=3)]
    lhs = sum(sum(g[x]*g[y]*g[z]*g[t] for x,y,z,t in one)**2 for g in rows)
    both = [u+v for u in cols(4) for v in cols(4)]
    rhs = survived = killed = 0
    multiplicity = Counter(tuple(sorted(x+2*y+4*z for x,y,z in zip(c1,c2,c3)))
                           for c1,c2,c3 in product(both,repeat=3))
    assert sum(multiplicity.values()) == 64**3
    for xs, copies in multiplicity.items():
        t = 0
        for g in rows:
            term = 1
            for x in xs:
                term *= g[x]
            t += term
        # Detect a row outside the span of the others independently.
        vectors = [(x&1,(x>>1)&1,x>>2) for x in xs]
        j = rank(vectors,p)
        if any(rank(vectors[:i]+vectors[i+1:],p) < j for i in range(8)):
            assert t == 0
            killed += copies
        else:
            assert abs(t) <= p**11 * 2**(8-j)
            survived += copies
        rhs += copies*t
    assert lhs == rhs and killed > 0 and survived > 0
    print('two stacked cubes mod 11 moment numerator',lhs,'killed',killed,'survived',survived)


def tail_check():
    # Recompute the large bound as a sum of integer binomial terms, using
    # a common denominator with 16 copies of an eight-vertex cube.
    a,b = atom_counts(8,16)
    assert 8*a*a < b*b
    for B in (256,4096,8192):
        gain = B//256
        tail = sum(comb(B,j)*a**(B-j)*b**j*2**(128-j) for j in range(128))
        tail <<= (B+1+128*gain)
        den = b**B
        e = product_bound(B,8,16,gain,B+1)
        assert (den << max(0,e)) >= (tail << max(0,-e))
        assert (den << max(0,e-1)) < (tail << max(0,1-e))
        if B == 8192:
            assert e == -825
    print('direct binomial bounds B=256,4096,8192 passed')


if __name__ == '__main__':
    single_check()
    atom_check()
    moment()
    tail_check()
