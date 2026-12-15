"""Small public fixtures with literal point sums and a shared endpoint graph."""
from collections import Counter, defaultdict
from itertools import product
from random import Random
from forest31 import root, forest, literal
from panel30 import Curve, draw, key, nextprime, prime
import numpy as np
import sys

sys.path.insert(0,str(root/'g27'))
from panel27 import Rank


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*29**3+27*c*c)%p:
            r=1+sum(roots[(x**3+29*x+c)%p] for x in range(p))
            if prime(r) and r not in (p,p+1):
                print('fixture p a c r seed',p,29,c,r,3100000+p,flush=True)
                return Curve(p,29,c,r)
    raise AssertionError


def panel(E,rng,k,t):
    P,r=nextprime(2*E.p+1),E.r
    code={key(E,x):x for x in E.points}
    assert len(code)==r
    w=1
    while (w*r)**(k+1)<r*P**(k+1):
        w+=1
    R=-(-r*P**k//(t*(w*r)**k))
    group=B=2*R
    n=group*max(2,-(-(t+k)*w*r//(P*group)))
    J=-(-2*(n+B)*P//r)
    V=2*(n+B)
    entries=[]
    blanks=0
    for _ in range(2):
        raw=[next(draw(E,P,code,rng,1),()) for _ in range(J)]
        blanks+=raw.count(())
        ok=[v for v in raw if v]
        assert len(ok)>=n+B
        entries.extend(ok[:n+B])
    left,right=range(B,B+n),range(n+2*B,V)
    bridges=[range(B),range(n+B,n+2*B)]
    slots=[]
    origin={}
    for j in range(t+k-1):
        begin=len(entries)
        entries.extend(draw(E,P,code,rng,w))
        slots.append(list(range(begin,len(entries))))
        for idx in slots[-1]:
            origin[idx]=j
    D=len(entries)-V
    tab=defaultdict(list)
    bits=(w-1).bit_length()
    for start in range(t):
        for ids in product(slots[start],*slots[t:]):
            val=None
            y=start
            for j in ids:
                val=E.plus(val,entries[j][0])
                y=(y<<bits)+entries[j][1]
            tab[val].append((y,ids))
    keep={x for x,cell in tab.items() if len({entries[j][0] for j in cell[0][1]})==k}
    # Public cycle order only for the Fourier diagnostic.
    coeff=np.fft.fft([p in keep for p in E.points])
    bias=round(1000000*float(np.abs(coeff[1:]).max())/len(keep))
    T=rng.sample(E.points[1:],3)

    def signed(i,s):
        return T[i] if s==1 else E.neg(T[i])

    def test(x,y,i,s,counts):
        goal=signed(i,s)
        v=E.plus(goal,E.neg(E.plus(entries[x][0],entries[y][0])))
        cell=tab.get(v,())
        counts['pairs']+=1
        counts['empty']+=not cell
        counts['multi']+=len(cell)>1
        if cell:
            a=0
            for j in reversed(range((t-1).bit_length()+k*bits)):
                if not any(a<=word<a+(1<<j) for word,_ in cell):
                    a+=1<<j
            assert cell[0][0]==a
        allrows=[]
        first=None
        for pos,(_,I) in enumerate(cell):
            ids=(x,y)+I
            pts=[entries[j][0] for j in ids]
            if len(set(pts))<len(pts):
                counts['repeat']+=1
                counts['first_bad']+=pos==0
                continue
            z=None
            for point in pts:
                z=E.plus(z,point)
            assert z==goal
            row=(ids,i,s)
            allrows.append(row)
            if pos==0:
                first=row
        return first,allrows

    for q in (2,3):
        counts=Counter()
        picked=[]
        full=[]
        tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
        for side,X in enumerate((left,right)):
            for x in X:
                found=False
                for y in bridges[1-side]:
                    f,rows=test(*((y,x) if side else (x,y)),0,1,counts)
                    full.extend(rows)
                    if f and not found:
                        picked.append(f)
                        found=True
                counts['uncovered']+=not found
        matched=picked.copy()
        extra=[]
        for (u,x),(v,y) in product(enumerate(left),enumerate(right)):
            inside=u//group==v//group
            for i,s in tags:
                first,rows=test(x,y,i,s,counts if inside else Counter())
                if inside:
                    full.extend(rows)
                    if first:
                        picked.append(first)
                        if u==v:
                            matched.append(first)
                else:
                    extra.extend(rows)
        assert counts['pairs']==2*n*B+len(tags)*n*group
        results=[]
        for rows in (matched,picked,full,full+extra):
            h,g,chords,active=forest(rows,V,D,q,r)
            assert g<=1 and (not g or active)
            if rows is picked or len(rows)<600:
                assert literal(rows,V,D,q,r)==(h,g)
            results.extend((len(rows),h,g))
        assert results[2]<=results[5]<=results[8]<=results[11]
        assert results[1]<=results[4]<=results[7]<=results[10]
        # Independent factor tracking on the literal first rows.
        rank=Rank(len(entries),r)
        support=0
        for I,i,s in picked:
            cert=rank.insert((I,(0,)*len(I),i,s))
            if not cert:
                continue
            expr,vec=cert
            occ=Counter()
            phys=Counter()
            tag=Counter()
            for (I,_,i,s),mul in expr.items():
                x,y=I[:2]
                assert 0<=x<n+B<=y<V and i<q and (i,s) in tags
                if x in bridges[0] or y in bridges[1]:
                    assert (i,s)==(0,1) and (x in left or y in right)
                else:
                    assert (x-B)//group==(y-n-2*B)//group
                assert origin[I[2]]<t and [origin[j] for j in I[3:]]==list(range(t,t+k-1))
                assert len({entries[j][0] for j in I})==len(I)==k+2
                z=None
                for j in I:
                    p,img,a,b=entries[j]
                    assert (a*key(E,p)+b)%P==img<(1 if j<V else w)
                    z=E.plus(z,p)
                    occ[j]+=mul
                    phys[p]+=mul
                assert z==signed(i,s)
                tag[i]+=mul*s
            assert not any(v%r for v in (*occ.values(),*phys.values()))
            assert {2*len(entries)+i:v%r for i,v in tag.items() if v%r}==vec and vec
            support=len(expr)
            assert support<=len(entries)+1
            break
        assert bool(support)==bool(results[5])
        print(k,t,q,w,D,len(keep),bias,n,B,J,blanks,*(counts[i] for i in FIELDS),
              *results,support,flush=True)
        E.plus.cache_clear()


FIELDS='pairs empty multi repeat first_bad uncovered'.split()
if __name__=='__main__':
    print('k t q w shared sums ppm_bias n B J blanks',*FIELDS,
          *[mode+'_'+name for mode in ('match','picked','full','complete')
            for name in ('rows','rank','g')],'support',flush=True)
    for start in (2801,3803):
        E=fixture(start)
        rng=Random(3100000+E.p)
        for k,t in product((1,2),(1,3)):
            panel(E,rng,k,t)
