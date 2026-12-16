"""Exact small likelihoods for disjoint prescribed-sum tuples in arrays."""
from itertools import product,permutations
from fractions import Fraction as Q
from collections import Counter


def run(r,m,w,l,targets):
    perms=list(permutations(range(w),l))
    seeds=list(product(perms,repeat=m))
    # Count values directly, without forming the likelihood rank formula.
    yes=Counter()
    for seed in seeds:
        for raw in product(range(r),repeat=m*w-l):
            row=list(raw[:(m-1)*w])
            slots=dict(zip((j for j in range(w) if j not in seed[-1]),raw[(m-1)*w:]))
            for h in range(l):
                slots[seed[-1][h]]=(targets[h]-sum(row[j*w+seed[j][h]] for j in range(m-1)))%r
            yes[tuple(row+[slots[j] for j in range(w)])]+=1
    support=r**(m*w)
    n=len(seeds)
    assert sum(yes.values())==n*support//r**l
    z={s:Q(v*r**l,n) for s,v in yes.items()}
    second=sum(v*v for v in z.values())/support
    tv=(support-len(z)+sum(abs(v-1) for v in z.values()))/(2*support)
    # Independent per-seed graph calculation. Fix the first tuple locations.
    moments=closed=conflict=0
    for seed in seeds:
        G=[[] for _ in range(2*l)]
        for part in seed:
            for b,a in enumerate(part):
                if a<l:
                    G[a].append(l+b)
                    G[l+b].append(a)
        seen=set()
        c=0
        ok=True
        for i in range(2*l):
            if i in seen:
                continue
            comp={i}
            todo=[i]
            while todo:
                a=todo.pop()
                for b in G[a]:
                    if b not in comp:
                        comp.add(b)
                        todo.append(b)
            seen.update(comp)
            if all(len(G[j])==m for j in comp):
                c+=1
                imbalance=sum((1 if j<l else -1)*targets[j%l] for j in comp)
                ok &= imbalance%r==0
        closed+=c>0
        conflict+=not ok
        moments+=ok*r**c
    assert second==Q(moments,n)
    assert 4*tv*tv<=second-1
    # Pair of disjoint hidden tuples can be exchanged between the two roles.
    # The planted variance bound allows this dependence.
    statistic=Counter()
    for v in product(range(r),repeat=m*w):
        h=sum(sum(v[i*w+j] for i,j in enumerate(t))%r==targets[0]
              for t in product(range(w),repeat=m))
        statistic['null']+=h
        statistic['planted']+=h*z.get(v,0)
        statistic['square']+=h*h*z.get(v,0)
    mu=Q(w**m,r)
    avg=mu+targets.count(targets[0])-Q(l,r)
    assert Q(statistic['null'],support)==mu and statistic['planted']/support==avg
    assert statistic['square']/support-avg**2<=mu+Q(2**m*l*l,r)
    print('r m W L targets arrays placements closed inconsistent second TV',
          r,m,w,l,targets,support,n,closed,conflict,second,tv)


if __name__=='__main__':
    for args in ((3,3,2,1,(1,)),(3,3,2,2,(1,1)),(3,3,2,2,(1,2)),(2,3,3,2,(0,1)),
                 (2,4,2,2,(0,1)),(2,3,4,1,(0,))):
        run(*args)
