"""Target-dependent local recompilation. Exact boundary count vs arbitrary truth tables."""
from itertools import product,combinations
from math import comb,log2


def tiny():
    # Address leaves z0,z1,z2 at edge indices 0,1,2, hidden edges 3,4.
    ports=((0,3),(1,3,4),(2,4))
    base=(0b1001,0b10010110,0b1001)
    def projection(row,p):
        return sum(((row>>j)&1)<<k for k,j in enumerate(p))
    def outcomes(ws,rows):
        return {sum(w*((a>>k)&1) for k,w in enumerate(ws))%5 for a in rows}
    for changes in (1,2):
        checked=reached=0
        for U in combinations(range(3),changes):
            fixed=set(range(3))-set(U)
            good=[row for row in range(32) if all((base[i]>>projection(row,ports[i]))&1 for i in fixed)]
            frozen={}
            for a in good:
                frozen.setdefault(tuple(projection(a,ports[i]) for i in U),[]).append(a)
            assert len(frozen)<=2**len(set().union(*(ports[i] for i in U)))
            # Full Boolean replacements, deduplicating equivalent surviving rows.
            languages=set()
            for tables in product(*(range(1<<(1<<len(ports[i]))) for i in U)):
                languages.add(tuple(a for key,rows in frozen.items()
                                    if all((table>>g)&1 for table,g in zip(tables,key)) for a in rows))
            for W in product(range(5),repeat=3):
                direct=set()
                messages=set()
                for part in languages:
                    values=outcomes(W,part)
                    if len(values)==1:
                        direct.update(values)
                for part in frozen.values():
                    values=outcomes(W,part)
                    if len(values)==1:
                        messages.update(values)
                assert messages==direct
                checked+=1
                reached+=len(messages)
        print('changed',changes,'weight/layout cases',checked,'pure targets across cases',reached)


def threshold(B,n,D):
    # Necessary updates to pass an upper bound of 1/2 for r>2^(B-1).
    count=0
    for t in range(n+1):
        count+=comb(n,t)<< (D*t)
        if count>=1<<(B-2):
            print('B',B,'vertices',n,'degree',D,'at least',t,'edits for success >=1/2')
            return
    print('bound excludes 1/2 success even with all edits')


if __name__=='__main__':
    tiny()
    for B in (128,256,512,1024):
        for D in (3,7,16):
            threshold(B,2*B,D)
