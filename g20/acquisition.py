"""Independent rank, split and full offline event checks for a mixed family."""
from collections import Counter
from fractions import Fraction as Rat
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from panel20 import merged, rank, netrank


def law(n,r,W):
    rows = []
    M = 0
    for w in W:
        classes = Counter(z%r for z in w)
        assert 0 not in classes
        M += prod(comb(n+k-1,k) for k in classes.values())
        for u in product(*(combinations_with_replacement(range(n),k) for k in classes.values())):
            rows.append(merged(sum(u,()),tuple(classes.elements()),n,r))
    assert len(rows)==M
    return rows


def offline(r,points,W):
    n = len(points)
    rows = law(n,r,W)
    goals = [sum(a*x for a,x in zip(row,points))%r for row in rows]
    fibers = [set(row for row,y in zip(rows,goals) if y==x) for x in range(r)]
    # Enumerate minimal dependent sets, allowing the same formal row on
    # several tags. A zero row is a one-element circuit.
    covered, counts = set(), Counter()
    for q in range(1,4):
        for ids in product(range(len(rows)),repeat=q):
            A = [rows[j] for j in ids]
            if rank(A,r)!=q-1 or any(rank(A[:j]+A[j+1:],r)<q-1 for j in range(q)):
                continue
            counts[q] += 1
            for tags in combinations(range(3),q):
                forced = dict(zip(tags,(goals[i] for i in ids)))
                covered.update(product(*([forced[j]] if j in forced else range(r) for j in range(3))))
    # Direct vector combinations instead of another rank routine.
    direct = set()
    for seq in product(range(r),repeat=3):
        seen = {(0,)*n}
        for x in seq:
            new = {tuple((a+b*c)%r for a,b in zip(v,w)) for v in seen
                   for w in fibers[x] for c in range(1,r)}
            if (0,)*n in new:
                direct.add(seq)
                break
            seen |= new
    assert covered==direct
    upper = sum(Rat(comb(3,q)*v,r**q) for q,v in counts.items())
    assert Rat(len(covered),r**3) <= upper
    print('r n arities M unique zero circuits streams total upper',r,n,sorted(set(map(len,W))),len(rows),
          len(set(rows)),rows.count((0,)*n),sorted(counts.items()),len(direct),r**3,upper)


def masks():
    r = 7
    vs = [(1,2,4),(4,1,2),(2,4,1),(1,1,1),(0,0,0)]
    # Direct image size of every projected left kernel on three tags.
    total = 0
    for A in product(vs,repeat=3):
        for tags in ((0,0,0),(0,0,1),(0,1,2)):
            images = set()
            for u in product(range(r),repeat=3):
                if any(sum(x*y for x,y in zip(col,u))%r for col in zip(*A)):
                    continue
                images.add(tuple(sum(x for x,y in zip(u,tags) if j==y)%r for j in range(3)))
            g = netrank(A,tags,3,r)
            assert len(images)==r**g
            if total % 31==0:
                bad = sum(all(sum(x*y for x,y in zip(v,c))%r==0 for v in images)
                          for c in product(range(r),repeat=3))
                assert bad==r**(3-g)
            total += 1
    assert netrank([vs[0]]*2,(0,0),2,r)==0
    assert netrank([vs[0]]*2,(0,1),2,r)==1
    print('projection tests',total)


def splits():
    # Conditional class splits given one pivot and two nonpivot totals.
    n=5
    W = ((1,1,1),(1,1,2),(1,2,3))
    M = len(law(n,7,W))
    cells = Counter()
    probs = Counter()
    for w in W:
        sizes = Counter(w)
        mass = Rat(prod(comb(n+k-1,k) for k in sizes.values()),M)
        for seq in product(range(n),repeat=3):
            urn = Counter()
            p = mass
            for j,(z,i) in enumerate(zip(w,seq)):
                p *= Rat(1+urn[z,i],n+w[:j].count(z))
                urn[z,i] += 1
            pivot = tuple(urn[z,0] for z in sizes)
            totals = tuple(urn[z,i]+urn[z,i+1] for z in sizes for i in (1,3))
            hidden = tuple(urn[z,i] for z in sizes for i in (1,3))
            key = (w,pivot,totals)
            cells[key] += p
            probs[key,hidden] += p
    assert len(probs)==M and set(probs.values())=={Rat(1,M)}
    assert all(p*M == prod(v+1 for v in key[2]) for key,p in cells.items())
    print('mixed laws M cells',M,len(cells))


if __name__ == '__main__':
    offline(11,(1,3,7),((1,1),(1,2),(1,-1)))
    offline(7,(1,3),((1,1,1),(1,1,2),(1,2,3),(1,2,4)))
    offline(11,(1,3,7),((1,1),(1,1,1)))
    splits()
    masks()
