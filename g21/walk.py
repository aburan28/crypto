"""Exhaustive stopping sets, projected rank and the first repeated tag."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product, permutations
from common import rank, netrank, mask


def partitions(n):
    if n == 0:
        yield ()
    else:
        for t in partitions(n-1):
            for j in range(2+max(t,default=-1)):
                yield t+(j,)


def walk(rows,tags):
    # Follow only rows of the selected stopping set. Adjacent rows
    # must differ. Incoming and outgoing coordinates must differ.
    i,entered = 0,-1
    seen,trail = {},[]
    while tags[i] not in seen:
        seen[tags[i]] = len(trail)
        x = next(x for x,a in enumerate(rows[i]) if a and x!=entered)
        trail.append((i,x))
        i = next(j for j,v in enumerate(rows) if j!=i and v[x])
        entered = x
    tail = trail[seen[tags[i]]:]
    assert len(tail)>=2 and len({tags[j] for j,_ in tail})==len(tail)
    for (_,a),(j,b) in zip(tail,tail[1:]):
        assert rows[j][a] and rows[j][b] and a!=b
    return len(tail),i!=tail[0][0]


def exhaust():
    for n,m,q in ((4,2,4),(4,3,4),(5,3,4),(4,2,5)):
        pool = [tuple(int(j in s) for j in range(n)) for s in combinations(range(n),m)]
        stats = Counter()
        for rows in combinations_with_replacement(pool,q):
            if 1 in [sum(v) for v in zip(*rows)]:
                continue
            bits = list(map(mask,rows))
            for tags in partitions(q):
                stats['stopping'] += 1
                if any(tags[i]==tags[j] and bits[i]&bits[j] for i,j in combinations(range(q),2)):
                    stats['within'] += 1
                    continue
                k,changed = walk(rows,tags)
                stats[k] += 1
                stats['different_end_rows'] += changed
        assert stats['stopping']==stats['within']+sum(stats[j] for j in range(2,q+1))
        print('n m q stopping within different_end_rows length_counts',n,m,q,stats['stopping'],
              stats['within'],stats['different_end_rows'],[stats[j] for j in range(2,q+1)])


def kernels():
    # Direct F_5 combinations on all two-point rows with both weight orders.
    r,n,q = 5,3,3
    rows = sorted(set(permutations((1,2,0))))
    stats = Counter()
    for block in product(rows,repeat=q):
        kernel = [u for u in product(range(r),repeat=q)
                  if not any(sum(a*b for a,b in zip(u,c))%r for c in zip(*block))]
        assert len(kernel)==r**(q-rank(block,r))
        for tags in partitions(q):
            images = {tuple(sum(x for x,t in zip(u,tags) if t==j)%r for j in range(q))
                      for u in kernel}
            v = netrank(block,tags,q,r)
            assert len(images)==r**v
            stats['net' if v else 'neutral_only' if len(kernel)>1 else 'independent'] += 1
    print('kernel outcomes',sorted(stats.items()))


def paths():
    # Fixed rows grouped by color. Sum the path witnesses over every tag
    # sequence directly, then sum over point strings in the opposite order.
    n,r,m = 4,7,2
    pts = (0,1,2,5)
    groups = [[] for _ in range(r)]
    for i,j in permutations(range(n),2):
        groups[(pts[i]+2*pts[j])%r].append({i,j})
    V = [set().union(*g) for g in groups]
    pair = {(a,b):sum(any({a,b} <= row for row in g) for g in groups)
            for a,b in permutations(range(n),2)}
    for k in (2,3,4):
        direct = 0
        for seq in product(range(r),repeat=k):
            cur = Counter(V[seq[0]])
            for y in seq[1:]:
                cur = {b:sum(cur.get(a,0) for a in range(n) if a!=b and
                             any({a,b} <= row for row in groups[y])) for b in range(n)}
            direct += sum(cur.get(a,0) for a in V[seq[0]])
        reverse = 0
        for xs in product(range(n),repeat=k):
            count = sum({xs[0],xs[-1]} <= S for S in V)
            for a,b in zip(xs,xs[1:]):
                count *= pair.get((a,b),0)
            reverse += count
        upper = sum(len(S)**2 for S in V)*n**(k-2)*max(pair.values())**(k-1)
        assert direct == reverse <= upper
        print('length point_paths bound',k,direct,upper)


if __name__ == '__main__':
    exhaust()
    kernels()
    paths()
