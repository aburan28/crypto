"""Unshifted fixed target panels on enumerated public toy curves."""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
from random import Random
import sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'g27'),str(root/'g22')]
from plane27 import plane
from panel27 import Rank,prime,nextprime
from incidence import Curve,key
sys.path.insert(0,str(root/'g25'))
from incidence25 import rank_pair
import numpy as np

FIELDS='anchors raw occupied multi spoiled repeat singleton_min slope_min attempts empty rejected duplicate submitted rank success support'.split()


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*19**3+27*c*c)%p:
            r=1+sum(roots[(x**3+19*x+c)%p] for x in range(p))
            if prime(r) and r not in (p,p+1):
                print('fixture p a c r seed',p,19,c,r,2900000+p)
                return Curve(p,19,c,r)
    raise AssertionError


def run(E,m,N,rng,build):
    _,lines,edges,ports=plane(m-1)
    h=m//2
    P,r=nextprime(2*E.p+1),E.r
    w=(P*N+r-1)//r
    k=(w-1).bit_length()
    # Toy Q=r/4, clipped when the nominal free count exceeds a slot.
    e=max(0,min(k,(r//(4*N**(h-1))).bit_length()-1))
    d=(h-1)*k+e
    coded={key(E,x):x for x in E.points}
    assert len(coded)==r
    pools=[[] for _ in edges]
    seeds=[(rng.randrange(1,P),rng.randrange(P)) for _ in edges]
    A=[]
    for i,(a,c) in enumerate(seeds):
        for image in range(w):
            code=(image-c)*pow(a,-1,P)%P
            if code in coded:
                pools[i].append(len(A))
                A.append((i,coded[code],image))
        assert len(pools[i])==sum((a*x+c)%P<w for x in coded)
    n=len(A)
    T=rng.sample(E.points[1:],3)

    def total(I):
        y=None
        for i in I:
            y=E.plus(y,A[i][1])
        return y

    def pack(I):
        y=0
        for i in I:
            y=(y<<k)+A[i][2]
        return y

    def separated(I):
        return len({A[i][1] for i in I})==m

    def pattern(v,tag,sign):
        slots=[pools[j] for j in ports[v]]
        goal=T[tag] if sign==1 else E.neg(T[tag])
        right=defaultdict(list)
        for I in product(*slots[h:]):
            right[total(I)].append(I)
        cells=defaultdict(list)
        for I in product(*slots[:h]):
            x=E.plus(goal,E.neg(total(I)))
            for J in right.get(x,()):
                y=pack(I+J)
                assert total(I+J)==goal and y>>d==((pack(I)<<(k-e))+(A[J[0]][2]>>e))
                cells[y>>d].append((y,I+J))
        for cell in cells.values():
            cell.sort()
        return slots[:h],cells,tag,sign

    base=[pattern(v,0,1) for v in range(1,len(ports)-1)]
    for q in (2,3):
        tests=[pattern(0,j,s) for j in range(q) for s in ((1,-1) if q==2 else (1,))]
        patterns=base+tests
        c=Counter(anchors=n)
        # Independently measure circular safe slopes for the same true words.
        mod=2**61-1
        assert 2**(m*k)<mod
        sample=Random(2900000+E.p+31*N+7*q+n)
        slopes=[sample.randrange(mod) for _ in range(48)]
        nmax=max(sum(map(len,cells.values())) for _,cells,_,_ in patterns)
        width=mod//(8*max(nmax,1))
        safe_min=48
        least=nmax
        for groups,cells,tag,sign in patterns:
            good=0
            words=[]
            c['occupied']+=len(cells)
            for cell in cells.values():
                c['raw']+=len(cell)
                if len(cell)>1:
                    c['multi']+=1
                    c['spoiled']+=len(cell)
                good+=int(len(cell)==1 and separated(cell[0][1]))
                for y,I in cell:
                    c['repeat']+=int(not separated(I))
                    words.append(y)
            least=min(least,good)
            safe=Counter()
            for a in slopes:
                seq=sorted((a*y%mod,y) for y in words)
                if len(seq)==1:
                    safe[seq[0][1]]+=1
                elif seq:
                    for j,(x,y) in enumerate(seq):
                        gaps=((x-seq[j-1][0])%mod,(seq[(j+1)%len(seq)][0]-x)%mod)
                        if min(gaps)>=width:
                            safe[y]+=1
            if words:
                safe_min=min(safe_min,min(safe[y] for y in words))
        c['singleton_min']=least
        c['slope_min']=safe_min

        def verify(expr,g):
            unmerged=Counter()
            physical=Counter()
            tagpart=Counter()
            for (I,s,j,sign),a in expr.items():
                assert s==(0,)*m and separated(I)
                ids=[A[i][0] for i in I]
                assert ids in ports[:-1] and (ids==ports[0] or (j,sign)==(0,1))
                assert j<q and sign in ((1,-1) if q==2 else (1,))
                assert total(I)==(T[j] if sign==1 else E.neg(T[j]))
                for i in I:
                    address,x,y=A[i]
                    alpha,beta=seeds[address]
                    assert (alpha*key(E,x)+beta)%P==y<w
                    unmerged[i]+=a
                    physical[x]+=a
                tagpart[j]+=sign*a
            assert not any(x%r for x in unmerged.values())
            assert not any(x%r for x in physical.values())
            assert {2*n+i:x%r for i,x in tagpart.items() if x%r}==g and g
            assert len(expr)<=n+1

        seen=set()
        R=Rank(n,r)
        if all(pools):
            for _ in range(64*n):
                groups,cells,j,sign=rng.choice(patterns)
                I=tuple(rng.choice(S) for S in groups)
                head=(pack(I)<<(k-e))+rng.randrange(1<<(k-e))
                c['attempts']+=1
                cell=cells.get(head)
                if not cell:
                    c['empty']+=1
                    continue
                # Query oracle for first suffix. Verify all yes/no branches.
                lo=head<<d
                for bit in reversed(range(d)):
                    if not any(lo<=y<lo+(1<<bit) for y,_ in cell):
                        lo+=1<<bit
                y,J=cell[0]
                assert lo==y and I==J[:h]
                if not separated(J):
                    c['rejected']+=1
                    continue
                row=(J,(0,)*m,j,sign)
                if row in seen:
                    c['duplicate']+=1
                    continue
                seen.add(row)
                c['submitted']+=1
                z=R.insert(row)
                if z is not None:
                    expr,g=z
                    verify(expr,g)
                    c['support']=len(expr)
                    c['success']=1
                    break
        c['rank']=len(R.basis)
        if not c['success']:
            def projected(which):
                rows=[]
                for _,cells,j,sgn in patterns:
                    for cell in cells.values():
                        for pos,(_,I) in enumerate(cell):
                            if (not separated(I) or (which=='first' and pos)
                                or (which=='seen' and (I,(0,)*m,j,sgn) not in seen)):
                                continue
                            row=np.zeros(n+q,dtype=np.int64)
                            row[list(I)]=1
                            row[n+j]=sgn%r
                            rows.append(row)
                matrix=np.array(rows,dtype=np.int64).reshape(-1,n+q)
                return rank_pair(matrix,n,r)
            assert projected('seen')==(c['rank'],0)
            print('miss m N build q first_rank first_g full_rank full_g',m,N,build,q,
                  *projected('first'),*projected('all'))
        yield q,e,c


if __name__=='__main__':
    for start in (19001,24593):
        E=fixture(start)
        print('m N build q e',*FIELDS)
        rng=Random(2900000+E.p)
        for m,N in ((4,16),(4,48),(6,7),(6,13)):
            for build in range(3):
                for q,e,c in run(E,m,N,rng,build):
                    print(m,N,build,q,e,*(c[f] for f in FIELDS))
                E.plus.cache_clear()
