"""Recheck the augmented-row corollary and arity comparison on small systems."""
from itertools import product
from math import factorial
from fractions import Fraction
from acquisition import law, rank
from families import factor


def augmented():
    r,n,B = 5,2,2
    rows = law(n,r,((1,1),(1,2),(1,-1),(1,1,1)))
    unique = sorted(set(rows))
    equations = [v+tuple(-int(j==i) for j in range(B)) for v in unique for i in range(B)]
    hits = [set() for _ in equations]
    sizes = []
    for h,x in enumerate(product(range(r),repeat=n+B)):
        count = 0
        for j,u in enumerate(equations):
            if sum(a*b for a,b in zip(u,x)) % r == 0:
                hits[j].add(h)
                count += 1
        sizes.append(count)
    N = len(sizes)
    mean = Fraction(sum(sizes),N)
    assert mean == Fraction(B*len(unique),r)
    assert sum((s-mean)**2 for s in sizes)/N == mean*(1-Fraction(1,r))
    from itertools import combinations
    checked = repeated = 0
    for q in range(1,n+2):
        for ids in combinations(range(len(equations)),q):
            A = [equations[i][:n] for i in ids]
            if rank(A,r)!=q-1 or any(rank(A[:j]+A[j+1:],r)<q-1 for j in range(q)):
                continue
            aug = [equations[i] for i in ids]
            if rank(aug,r)==q:
                checked += 1
                repeated += len({u[n:] for u in aug}) < q
                assert len(set.intersection(*(hits[i] for i in ids))) * r**q == N
    print('formal merged joint_inputs mean variance net_circuits repeated_tags',
          len(rows),len(unique),N,mean,mean*(1-Fraction(1,r)),checked,repeated)
    assert repeated>0 and len(rows)>len(unique)


def arity():
    # Compare A0^s to A^s via the common ms-th power. Arithmetic scales only.
    print('m g equal_slots bit_length_r A0_lt_A')
    for m in (4,8,16,32):
        g = 2*m-2
        s = g+1
        r = (1<<(64*m))-1
        f = factor(m,m-1)
        assert f == factorial(m-1)
        fixed = (r/f)**s
        equal = (r*factorial(s))**m
        assert equal < fixed
        print(m,g,s,r.bit_length(),equal<fixed)


if __name__ == '__main__':
    augmented()
    arity()
