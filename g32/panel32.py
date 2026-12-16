"""Coupled validation on enumerated small prime-order public curves."""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
from random import Random
from sparse32 import randomized
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'g30'))
from panel30 import Curve,key,draw,nextprime,prime
from linear30 import echelon


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*31**3+27*c*c)%p:
            r=1+sum(roots[(x**3+31*x+c)%p] for x in range(p))
            if prime(r) and r not in (p,p+1):
                print('fixture p a c r seed',p,31,c,r,3200000+p,flush=True)
                return Curve(p,31,c,r)
    raise ValueError


def ranks(rows,n,q,r):
    M=np.zeros((len(rows),n+q),dtype=np.int64)
    for a,row in zip(M,rows):
        for j,v in row.items():
            a[j]=v%r
    return echelon(M,r,n)[0]


def trial(E,rng,m,h,mu2):
    r=E.r
    P=nextprime(2*E.p+1)
    codes={key(E,x):x for x in E.points}
    assert len(codes)==r
    l=h*(m-1)
    w=1
    while 2*(r*w)**l<mu2*r*P**l:
        w+=1
    bits=(w-1).bit_length()
    def total(points):
        v=None
        for x in points:
            v=E.plus(v,x)
        return v
    def fresh():
        while True:
            out=next(draw(E,P,codes,rng,1),())
            if out:
                return out
    def derived(x):
        a=rng.randrange(1,P)
        return x,0,a,(-a*key(E,x))%P
    shared=[]
    pools=[]
    for _ in range(l):
        start=len(shared)
        shared.extend(draw(E,P,codes,rng,w))
        pools.append(range(start,len(shared)))
    pad=tuple(range(len(shared),len(shared)+(m-3 if h==2 else 0)))
    for _ in pad:
        v=fresh()
        while v[0] in [x[0] for x in shared[pad[0]:]]:
            v=fresh()
        shared.append(v)
    n=len(shared)
    def value(ids):
        return total(shared[i][0] for i in ids)
    common=value(pad)
    table=defaultdict(list)
    for I in product(*pools):
        word=0
        for i in I:
            word=(word<<bits)+shared[i][1]
        table[value(I)].append((word,I))
    T=rng.sample(E.points[1:],3)
    def goal(i,s):
        return T[i] if s==1 else E.neg(T[i])

    for q in (2,3):
        tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
        counts=Counter()
        chosen=[]
        expanded=[]
        full=[]
        fullpriv=0
        retry=[]
        recipe=[]
        rpriv=visited=0
        cap=6*n
        early=(0,0)
        def inspect(endpoint):
            x=endpoint[0]
            if h==1:
                u=E.plus(T[0],E.neg(x))
            else:
                u=total((T[0],x,common))
            cell=table.get(u,())
            counts['queries']+=1
            counts['empty']+=not cell
            counts['multiple']+=len(cell)>1
            if cell:
                lo=0
                for j in reversed(range(l*bits)):
                    if not any(lo<=word<lo+(1<<j) for word,_ in cell):
                        lo+=1<<j
                assert lo==cell[0][0]
            first=None
            good=[]
            four=[]
            for pos,(_,I) in enumerate(cell):
                if h==1:
                    actual=[(x,)+tuple(shared[i][0] for i in I)]
                else:
                    a,b=I[:m-1],I[m-1:]
                    y=E.plus(T[0],E.neg(value(a)))
                    z=E.plus(T[0],E.neg(value(b)))
                    actual=[(y,)+tuple(shared[i][0] for i in a),(z,)+tuple(shared[i][0] for i in b),
                            (x,y,z)+tuple(shared[i][0] for i in pad)]
                assert all(len(row)==m and total(row)==T[0] for row in actual)
                if any(len(set(row))!=m for row in actual):
                    counts['reject']+=1
                    counts['first_bad']+=pos==0
                    continue
                good.append(I)
                if pos<4:
                    four.append(I)
                if pos==0:
                    first=I
            return first,good,four,min(len(cell),4)

        def reduced(witnesses,i,s):
            v=Counter()
            for I in witnesses:
                assert all(j in pool for j,pool in zip(I,pools,strict=True))
                for j in I:
                    v[j]+=1 if h==2 else -1
                for j in pad:
                    v[j]-=1
                v[n]+=1 if h==2 else -1
            v[n+i]+=s
            return {j:c%r for j,c in v.items() if c%r}

        for step in range(cap):
            i,s=rng.choice(tags)
            ends=[fresh() for _ in range(m-1)]
            ends.append(derived(E.plus(goal(i,s),E.neg(total(x[0] for x in ends)))))
            assert total(x[0] for x in ends)==goal(i,s)
            if len({x[0] for x in ends})<m:
                counts['slice_bad']+=1
            else:
                results=[inspect(x) for x in ends]
                first=[z[0] for z in results]
                choices=[z[1] for z in results]
                subs=[z[2] for z in results]
                visited+=sum(z[3] for z in results)
                cov=sum(bool(L) for L in subs)
                rpriv+=cov+int(cov<m)+2*(h-1)*sum(map(len,subs))
                for j,L in enumerate(subs):
                    for I in L[1:]:
                        diff=Counter(I)
                        diff.subtract(L[0])
                        retry.append({v:((3-2*h)*c)%r for v,c in diff.items() if c})
                        recipe.append((step,ends,i,s,False,[(j,I,1),(j,L[0],-1)]))
                if cov==m:
                    retry.append(reduced([L[0] for L in subs],i,s))
                    recipe.append((step,ends,i,s,True,[(j,L[0],-1) for j,L in enumerate(subs)]))
                # Exhaustive diagnostic includes incomplete blocks and every
                # eligible alternative, with its own two private joins in h=2.
                coverage=sum(bool(L) for L in choices)
                fullpriv+=coverage+int(coverage<m)+2*(h-1)*sum(map(len,choices))
                for L in choices:
                    for I in L[1:]:
                        d=Counter(I)
                        d.subtract(L[0])
                        full.append(d)
                if coverage==m:
                    full.append(reduced([L[0] for L in choices],i,s))
                if all(first):
                    chosen.append(reduced(first,i,s))
                    expanded.append((ends,first,i,s))
            if step+1==n//2:
                a,g=ranks(chosen,n,q,r)
                early=(a+m*(2*h-1)*len(chosen),g)

        a,g=ranks(chosen,n,q,r)
        a+=m*(2*h-1)*len(chosen)
        f,gf=ranks(full,n,q,r)
        f+=fullpriv
        assert early[1]<=g<=gf<=1 and a<=f
        cols=[{i:x for i,x in v.items() if i<=n} for v in chosen]
        sol,attempts=randomized(cols,[0]*n+[1],r,Random(3200000+r*11+n+q),3)
        assert (sol is not None)==bool(g)
        support=0
        if sol:
            # Independently rebuild every used equation on its literal columns.
            literal=Counter()
            physical=Counter()
            tagged=Counter()
            pts=dict(enumerate(shared))
            def check(ids,tag,sign,c):
                assert len(ids)==len({pts[j][0] for j in ids})==m
                assert total(pts[j][0] for j in ids)==goal(tag,sign)
                for j in ids:
                    point,image,alpha,beta=pts[j]
                    assert (alpha*key(E,point)+beta)%P==image<(w if type(j)==int and j not in pad else 1)
                    literal[j]+=c
                    physical[point]+=c
                tagged[tag]+=c*sign
            for e,(c,(ends,Ix,i,s)) in enumerate(zip(sol,expanded)):
                if not c:
                    continue
                for j,x in enumerate(ends):
                    pts[e,j]=x
                check([(e,j) for j in range(m)],i,s,c)
                support+=1
                for j,I in enumerate(Ix):
                    if h==1:
                        check([*I,(e,j)],0,1,-c)
                        support+=1
                    else:
                        for side,A in enumerate((I[:m-1],I[m-1:])):
                            pts[e,j,side]=derived(E.plus(T[0],E.neg(value(A))))
                            check([*A,(e,j,side)],0,1,c)
                        check([(e,j),(e,j,0),(e,j,1),*pad],0,1,-c)
                        support+=3
            assert not any(v%r for v in (*literal.values(),*physical.values()))
            assert tagged[0]%r==1
            assert all(tagged[j]%r==sum(v.get(n+j,0)*c for v,c in zip(chosen,sol))%r for j in range(q))
        ar,gr=ranks(retry,n,q,r)
        ar+=rpriv
        assert a<=ar<=f and g<=gr<=gf
        # Additional post hoc diagnostic. Keep the first certificate if
        # already found. Otherwise verify the new terms on literal rows.
        extra=0
        if gr and not g:
            rs,_=randomized([{i:x for i,x in v.items() if i<=n} for v in retry],
                            [0]*n+[1],r,Random(3300000+r*13+n+q),4)
            assert rs is not None
            occ,pts_check,tag=Counter(),Counter(),Counter()
            words={i:a[0] for i,a in enumerate(shared)}
            def submit(ids,i,s,c):
                nonlocal extra
                assert len(ids)==len({words[v] for v in ids})==m
                assert total(words[v] for v in ids)==goal(i,s)
                for v in ids:
                    occ[v]+=c
                    pts_check[words[v]]+=c
                tag[i]+=s*c
                extra+=1
            for c,(b,ends,i,s,main,terms) in zip(rs,recipe,strict=True):
                if not c:
                    continue
                for j,x in enumerate(ends):
                    words[b,j]=x[0]
                if main:
                    submit([(b,j) for j in range(m)],i,s,c)
                for j,I,eps in terms:
                    assert all(v in pool for v,pool in zip(I,pools,strict=True))
                    if h==1:
                        submit([*I,(b,j)],0,1,eps*c)
                    else:
                        for side,half in enumerate((I[:m-1],I[m-1:])):
                            words[b,j,I,side]=E.plus(T[0],E.neg(value(half)))
                            submit([*half,(b,j,I,side)],0,1,-eps*c)
                        submit([(b,j),(b,j,I,0),(b,j,I,1),*pad],0,1,eps*c)
            assert not any(v%r for v in (*occ.values(),*pts_check.values()))
            assert tag[0]%r==1
        print(m,h,q,mu2,w,n,len(table),cap,*(counts[x] for x in STATS),
              *early,len(chosen),a,g,len(full),f,gf,attempts,support,visited,ar,gr,extra,flush=True)
        E.plus.cache_clear()


STATS='slice_bad queries empty multiple reject first_bad'.split()
if __name__=='__main__':
    print('m h q twice_mu w n covered cap',*STATS,'early_rank early_g blocks picked_rank picked_g',
          'full_reduced full_rank full_g solver_tries support four_visited four_rank four_g extra_terms')
    for start in (1301,1901):
        E=fixture(start)
        rng=Random(3200000+E.p)
        for m,h,mu2 in product((3,4),(1,2),(1,8)):
            trial(E,rng,m,h,mu2)
