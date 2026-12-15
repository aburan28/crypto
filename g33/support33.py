"""Independent finite checks for the full-match support argument."""
from fractions import Fraction as F
from itertools import product,permutations,combinations
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g30'))
from rank30 import rank


def ordering():
    # All one- and two-alternative coordinate-disjoint nonempty sets, two roles.
    raw=list(product(range(2),repeat=2))
    options=[(i,) for i in raw]+[(raw[0],raw[3]),(raw[1],raw[2])]
    good=0
    smallest=F(1)
    for active in product(options,repeat=4):
        cnt=Counter(cell for choices in active for word in choices for cell in enumerate(word))
        for bad in (set(),{(0,0),(1,0)}):
            if any(c==1 and ij not in bad for ij,c in cnt.items()):
                continue
            good+=1
            total=above=0
            for order in permutations(range(4)):
                seen=set(bad)
                score=0
                for j,i in enumerate(order):
                    if j<3:
                        score+=max(sum(a in seen for a in enumerate(I)) for I in active[i])
                    seen.update(a for I in active[i] for a in enumerate(I))
                total+=score
                above+=score*8>=4*2
            assert total*4>=24*8 and above*7>=24
            smallest=min(smallest,F(above,24))
    print('admissible configurations min order pass fraction',good,smallest)
    # If one endpoint repeats an address internally, raw repetitions
    # need not give it a single earlier neighbor in that role.
    assert len({x for x,y in [(0,0),(0,1)]})==1


def masks(h,control):
    # Three signed blocks. Exhaust the masks of endpoints allowed to supply
    # bundles. Check a full literal matrix against a second private elimination.
    m=3
    r=7
    T=(1,6,2)
    pools=[tuple(range(6)),tuple(range(6))] if h==1 else [(0,1,2),(0,2,4),(1,3,5),(2,4,5)]
    examples=[next(I for I in permutations(range(r),m) if sum(I)%r==t) for t in T]
    if not control:
        pools=[range(7)]*2 if h==1 else [(2,5,4),(6,0,5),(1,0,5),(6,2,0)]
        examples=[(5,3,0),(4,2,0),(6,1,2)] if h==1 else [(3,5,0),(0,4,2),(0,3,6)]
    assert all(len(set(X))==3 and sum(X)%r==t for X,t in zip(examples,T))
    def alternatives(x):
        for I in product(*pools):
            if h==1:
                if (x+sum(I))%r==1 and len(set(I+(x,)))==3:
                    yield I
            else:
                y,z=(1-sum(I[:2]))%r,(1-sum(I[2:]))%r
                if (x+y+z)%r==1 and all(len(set(L))==3 for L in (I[:2]+(y,),I[2:]+(z,),(x,y,z))):
                    yield I
    def gap(rows):
        keys=sorted({i for v in rows for i in v if type(i)!=str},key=str)
        mat=[[v[i]%r for i in keys+['a','b']] for v in rows]
        return rank(mat,r)-rank([row[:-2] for row in mat],r)
    result=Counter()
    joins=0
    for mask in range(512):
        rows=[]
        reduced=[]
        for j,X in enumerate(examples):
            ids=[('end',j,i) for i in range(m)]
            V=Counter(ids)
            V['aab'[j]]=(-1)**j
            rows.append(V)
            full=True
            for i,x in enumerate(X):
                e=ids[i]
                choices=list(alternatives(x)) if (mask>>(j*m+i))&1 else []
                if not choices:
                    full=False
                for a,I in enumerate(choices):
                    s=list(enumerate(I))
                    if h==1:
                        rows.append(Counter([e,'a']+s))
                    else:
                        y,z=('y',e,a),('z',e,a)
                        rows.extend([Counter([y,'a']+s[:2]),Counter([z,'a']+s[2:]),Counter([e,y,z,'a'])])
                        joins+=2
                    R=Counter([e])
                    R.update({k:3-2*h for k in s+['a']})
                    if a==0:
                        first=R
                        V.subtract(R)
                    else:
                        R.subtract(first)
                        reduced.append(R)
            if full:
                reduced.append(V)
        g=gap(rows)
        assert g==gap(reduced) and g in (0,1)
        if g:
            assert any((mask>>(m*i))&7==7 for i in range(3))
            result[mask.bit_count()]+=1
    assert bool(result)!=control
    print('h control masks joins projected_by_allowed_endpoints',h,control,512,joins,sorted(result.items()))


def marked():
    # The overlapping-pair estimate averaged over every affine pool and x.
    r,P,w=3,5,3
    code=(0,2,4)
    pools=[tuple(i for i,c in enumerate(code) if (a*c+b)%P<w)
           for a in range(1,P) for b in range(P)]
    ell=4
    total=bad=pairs=second=0
    for lists in product(pools,repeat=ell):
        sums=[[] for _ in range(r)]
        for I in product(*lists):
            sums[sum(I)%r].append(I)
        for cell in sums:
            t=sum(any(x==y for x,y in zip(i,j)) for i,j in combinations(cell,2))
            bad+=t>0
            pairs+=2*t
            second+=len(cell)**2
            total+=1
    N=F(w*r,P)
    mu=N**ell/r
    bound=mu**2*((1+1/N)**ell-1)
    assert F(bad,total)<=F(pairs,total)<=bound
    assert F(second,total)<=mu+mu**2+bound
    print('overlap cases marked pairs second',total,bad,pairs,second)


if __name__=='__main__':
    ordering()
    for args in product((1,2),(True,False)):
        masks(*args)
    marked()
