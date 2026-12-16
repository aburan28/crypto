"""Tiny composition, addressing and postselection checks with integer comparisons."""
from collections import Counter
from itertools import product, permutations, combinations


def defect(r,records,mul):
    # Optimal K for every pair sum. No assumed identity or prescribed K.
    groups=[Counter() for _ in range(r)]
    for x,f in records:
        for y,g in records:
            groups[(x+y)%r][mul[f][g]]+=1
    return len(records)**2-sum(max(h.values(),default=0) for h in groups)


def noncommuting():
    S=list(permutations(range(3)))
    mult=[[S.index(tuple(p[x] for x in q)) for q in S] for p in S]
    assert any(mult[i][j]!=mult[j][i] for i,j in product(range(6),repeat=2))
    r=5
    scores=Counter()
    for seq in product(range(6),repeat=6):
        left=seq[:5]
        right=(0,seq[-1])
        records=[((x+y)%r,mult[f][g]) for x,f in enumerate(left) for y,g in enumerate(right)]
        assert sorted(Counter(x for x,f in records).values())==[2]*5
        d=defect(r,records,mult)
        scores[d]+=1
        assert (d==0)==(len(set(left))==len(set(right))==1)
        # Outside the small error range these are extra diagnostics only.
        if d*100<=len(records)**2:
            assert 100*max(Counter(f for x,f in records).values())>=98*len(records)
    print('S3 normalized settings, exact, min positive defect /100',sum(scores.values()),scores[0],min(set(scores)-{0}))
    # Remove the torsion restriction and use C5. Addition composes perfectly.
    cyc=[[(x+y)%r for x in range(r)] for y in range(r)]
    assert defect(r,[(x,x) for x in range(r)],cyc)==0


def rare():
    r=503
    for holes in (0,1,4):
        for count in range(1,5):
            A=range(r-holes)
            records=[(x,int(x<count)) for x in A]
            d=defect(r,records,[[0,1],[1,0]])
            assert d==2*count*(len(A)-count)
            assert count*len(A)<=2*d
            if d*100<=len(A)**2:
                assert count*100<=2*len(A)
            print('rare size marked pair_errors pairs',len(A),count,d,len(A)**2)


def ambiguity():
    # Test all 5^4 input weights with fixed count and first moment.
    p=5
    stats=Counter()
    outcomes={}
    for weights in product(range(p),repeat=4):
        v=(sum(weights)%p,sum(i*w for i,w in enumerate(weights))%p)
        outcomes.setdefault(v,set()).add(weights[1])
        stats[v]+=1
    assert all(len(t)==p for t in outcomes.values()) and len(stats)==p*p
    # Three signature values, two ordinary positions. Now the address
    # moment distinguishes both ordinary positions.
    t={}
    for w in product(range(p),repeat=4):
        key=((w[0]+w[1])%p,w[1],w[2],w[3])
        assert t.setdefault(key,w)==w
    print('ambiguous outputs',len(outcomes),'full-rank escape',len(t))
    # Truncated t^3=0 with a formal dual digit in characteristic 13.
    def mul(x,y):
        i,a,b=x
        j,c,d=y
        return (i+j,a*c%13,(a*d+b*c)%13) if i+j<3 else (3,0,0)
    tags=[mul((1,1,i),(1,1,3*j)) for i,j in product(range(3),repeat=2)]
    assert len(set(tags))==9 and len({mul(x,y) for x,y in product(tags,repeat=2)})==1
    print('singular word tags and pair tags',len(tags),1)


def slices():
    r=7
    blocks=[(x,y,(3-x-y)%r) for x,y in product(range(r),repeat=2)]
    groups=[(0,1,2),(0,2,6)]
    families=[]
    for A,B in product(*[[s for j in range(1,4) for s in combinations(G,j)] for G in groups]):
        sums={(x+y)%r for x,y in product(A,B)}
        size=len(A)*len(B)
        mask=[sum(1<<i for i,z in enumerate(T) if (1-z)%r in sums) for T in blocks]
        # Any proper subprojection. Test the full slice too and record failures.
        for a in range(1,7):
            assert sum(v&a==a for v in mask)*r**a.bit_count()==len(mask)*len(sums)**a.bit_count()
        families.append((size,mask,len(sums)))
    bad=sum(sum(v==7 for v in mask)*r**3>len(mask)*s**3 for _,mask,s in families)
    assert bad
    chosen=[(size,mask) for size,mask,s in families if size<=2]
    # Batch selected subsets with two designated hits per block.
    wins=0
    for i,j in product(range(len(blocks)),repeat=2):
        wins+=any(mask[i]&3==3 and mask[j]&3==3 for size,mask in chosen)
    bound=sum(size**4 for size,mask in chosen)
    assert len(blocks)**2==r**4 and 0<wins<=bound
    print('families, dependent failures, adaptive hits, union upper, batches',len(families),bad,wins,bound,r**4)


if __name__=='__main__':
    noncommuting()
    rare()
    ambiguity()
    slices()
