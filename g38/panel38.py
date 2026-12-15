"""Small public curves only. Compare explicit unit equations with their reduction."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from random import Random
import sys
import numpy as np

root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/d) for d in ('g34','g30','g32')]
from product34 import fixture
from panel30 import key,draw,nextprime
from linear30 import echelon
from sparse32 import randomized


def literal_rank(rows,n,q,r):
    # Generic sparse elimination. Pivot every auxiliary ID before common points, tags last.
    basis={}
    for ids,i,s in rows.values():
        v=dict.fromkeys(ids,1)
        v[n+i]=s%r
        while v:
            j=min(v,key=lambda k: k if isinstance(k,int) else -1)
            if j not in basis:
                a=pow(v[j],-1,r)
                basis[j]={k:a*x%r for k,x in v.items()}
                break
            a=v[j]
            for k,x in basis[j].items():
                y=(v.get(k,0)-a*x)%r
                if y:
                    v[k]=y
                else:
                    v.pop(k,None)
    private=sum(type(k)!=int for k in basis)
    g=sum(type(k)==int and k>=n for k in basis)
    return private,len(basis)-private-g,g


def run(E,rng,m,q,mode,d):
    P=nextprime(2*E.p+1)
    r=E.r
    code={key(E,x):x for x in E.points}
    counts=Counter()
    j=m-1
    data=[]
    pools=[]
    for i in range(2*j):
        while True:
            counts['draws']+=1
            tmp=list(draw(E,P,code,rng,4))
            if len(tmp)==1+(i%j<d):
                break
        pools.append(range(len(data),len(data)+len(tmp)))
        data.extend(tmp)
    pts={i:x[0] for i,x in enumerate(data)}
    T=rng.sample(sorted(E.points[1:]),q)
    tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]

    def add(seq):
        t=None
        for a in seq:
            t=E.plus(t,a)
        return t

    def total(I):
        return add(pts[a] for a in I)

    def diff(a,b):
        return E.plus(a,E.neg(b))

    def raw():
        return tuple(rng.choice(A) for A in pools)

    def halves(w):
        return w[:j],w[j:]

    def uniform():
        while True:
            counts['singleton']+=1
            a=next(draw(E,P,code,rng,1),())
            if a:
                return a[0]

    def common(x):
        i=len(pts)
        pts[i]=x
        return i

    pad=[]
    while len(pad)<m-3:
        x=uniform()
        if x not in [pts[v] for v in pad]:
            pad.append(common(x))
    C=total(pad)
    fixed=[]
    h={'control':m,'anchor':6,'pair':10}[mode]
    if mode!='control':
        for _ in range(1000):
            U=raw()[:j]
            y=diff(T[0],total(U))
            if len({y,*(pts[i] for i in U)})==m and y not in [pts[i] for i in pad]:
                break
        else:
            raise ValueError('no anchor')
        Y=common(y)
        def good(I):
            v=total(I)
            x,z=diff(v,E.plus(y,C)),diff(T[0],v)
            if (len({z,*(pts[a] for a in I)})==m and
                len({x,y,z,*(pts[a] for a in pad)})==m and x not in [pts[a] for a in fixed]):
                return (x,)
            return ()
        for _ in range(m-h):
            for attempt in range(1000):
                pick=good(raw()[j:])
                if pick:
                    fixed.append(common(pick[0]))
                    break
            else:
                raise ValueError('no fixed filler')
    n=len(pts)
    L=6*n
    table=defaultdict(list)
    for I in product(*pools):
        table[total(I)].append(I)
    right=defaultdict(list)
    for I in product(*pools[j:]):
        right[total(I)].append(I)
    left=[(I,total(I)) for I in product(*pools[:j])]
    R=[]
    literal={}
    literals_by_block=[]
    full=[]
    guest=None

    def check(row):
        ids,i,s=row
        assert len(ids)==m and total(ids)==(T[i] if s>0 else E.neg(T[i]))
        return len({pts[k] for k in ids})==m

    for b in range(L):
        if mode=='pair' and b%2==0:
            for _ in range(1000):
                guest=raw()
                a,c=map(good,halves(guest))
                if a and c and a!=c:
                    break
            else:
                raise ValueError('no guest')
        W=([guest] if mode=='pair' else [])+[raw() for _ in range(
            {'control':m-1,'anchor':2,'pair':3}[mode])]
        i,s=rng.choice(tags)
        target=T[i] if s==1 else E.neg(T[i])
        base=T[0] if mode=='control' else y
        u=diff(add([target]+[base,C]*h),add([total(w) for w in W]+[total(fixed)]))
        matches=[A+B for A,v in left for B in right.get(diff(u,v),())]
        assert matches==table.get(u,[])
        counts['raw']+=len(matches)
        counts['hit']+=bool(matches)
        for pos,I in enumerate(matches):
            entries=W+[I]
            for w in entries:
                for k,A in zip(w,pools,strict=True):
                    z,img,slope,offset=data[k]
                    assert k in A and (slope*key(E,z)+offset)%P==img<4
            expansion={}
            v=Counter(fixed)
            v[n+i]+=s
            for w in entries:
                v.update(w)
            ends=list(fixed)
            def put(col,p):
                assert pts.setdefault(col,p)==p
                return col
            def emit(name,ids,coeff):
                expansion[name]=((tuple(ids),0,1),coeff)
            valid=True
            if mode=='control':
                v[n]+=m
                for a,w in enumerate(entries):
                    U1,V1=halves(w)
                    label=(b,a,w)
                    x=put(('x',b,a),diff(total(w),E.plus(T[0],C)))
                    c1=put(('y',label),diff(T[0],total(U1)))
                    c2=put(('z',label),diff(T[0],total(V1)))
                    ends.append(x)
                    emit(('cent',label),[x,c1,c2,*pad],-1)
                    emit(('A',label),[c1,*U1],1)
                    emit(('B',label),[c2,*V1],1)
            else:
                v[Y]-=h
                for w in entries:
                    for H in halves(w):
                        label=(b//2 if mode=='pair' else b,H)
                        x=put(('x',label),diff(total(H),E.plus(y,C)))
                        z=put(('z',label),diff(T[0],total(H)))
                        ends.append(x)
                        emit(('cent',label),[x,Y,z,*pad],-1)
                        emit(('leaf',label),[z,*H],1)
            for k in pad:
                v[k]-=h
            expansion['val',b,I if mode!='control' else ()]=((tuple(ends),i,s),1)
            valid=all([check(row) for row,c in expansion.values()])
            if not valid:
                counts['reject']+=1
                counts['badfirst']+=pos==0
                continue
            v={a:c%r for a,c in v.items() if c%r}
            full.append((v,expansion))
            if pos:
                continue
            if mode=='pair' and b%2==0:
                guest=I
                counts['fed']+=1
            R.append((v,expansion))
            literals_by_block.append(set(expansion))
            for key0,(row,c) in expansion.items():
                counts['reuse']+=key0 in literal
                assert literal.setdefault(key0,row)==row

    def rank(rows):
        M=np.zeros((len(rows),n+q),dtype=np.int64)
        for vec,a in zip(M,rows,strict=True):
            for k,v in a.items():
                vec[k]=v
        return echelon(M,r,n)
    (a,g),indices=rank([v for v,_ in R])
    (ar,gr),alt_indices=rank([v for v,_ in full])
    t,h0,g0=literal_rank(literal,n,q,r)
    assert (a,g)==(h0,g0) and g<=gr<=1 and a<=ar and t==len(literal)-len(R)
    union_rows={}
    for _,e in full:
        for name,(row,c) in e.items():
            assert union_rows.setdefault(name,row)==row
    ta,aa,ga=literal_rank(union_rows,n,q,r)
    assert (aa,ga)==(ar,gr) and ta==len(union_rows)-len(full)
    counts['private']=t
    counts['kept']=len(R)
    counts['valid']=len(full)
    counts['literal']=len(literal)
    if R:
        keys=Counter(k for A in literals_by_block for k in A)
        victim=max(keys,key=keys.get)
        counts['lost']=keys[victim]
        assert keys[victim]<=2
        survivors={k:v for k,v in literal.items() if k!=victim}
        _,_,after=literal_rank(survivors,n,q,r)
        counts['after']=after
        assert rank([v for v,e in R if victim not in e])[0][1]<=after<=g
    if mode!='control':
        assert check(((Y,*U),0,1))
        t1,a1,g1=literal_rank({**literal,'optional':((Y,*U),0,1)},n,q,r)
        assert g1==g and a1==a+1 and t1==t
    def lift(group,selected,prefix):
        basis=[group[k] for k in selected]
        rows={}
        for v,e in basis:
            for k,(row,_) in e.items():
                assert rows.setdefault(k,row)==row
        cols=[{k:c for k,c in v.items() if k<=n} for v,e in basis]
        sol,_=randomized(cols,[0]*n+[1],r,Random(38000000+E.p+n+q+L),10)
        assert sol
        out=Counter()
        for weight,(_,e) in zip(sol,basis,strict=True):
            counts[prefix+'active']+=bool(weight)
            for k,(_,c) in e.items():
                out[k]+=weight*c
        occ,phys,tags0=Counter(),Counter(),Counter()
        for k,c in out.items():
            if c%r:
                counts[prefix+'lift']+=1
                ids,i,s=rows[k]
                assert check(rows[k])
                for z in ids:
                    occ[z]+=c
                    phys[pts[z]]+=c
                tags0[i]+=s*c
        assert not any(v%r for v in (*occ.values(),*phys.values()))
        assert tags0[0]%r==1 and add(E.mult(T[k],v%r) for k,v in tags0.items()) is None
    if g:
        lift(R,indices,'')
    if gr:
        lift(full,alt_indices,'union_')
    print(E.p,mode,m,d,q,n,L,sum(map(len,table.values())),*(counts[k] for k in fields),
          a,g,ar,gr,flush=True)
    E.plus.cache_clear()


fields='draws singleton raw hit reject badfirst valid kept fed reuse literal private lost after active lift union_active union_lift'.split()
if __name__=='__main__':
    print('p mode m d q n L volume',*fields,'rank g union_rank union_g')
    for start in (659,983):
        E=fixture(start,a=61)
        print('fixture p a c r seed',E.p,E.a,E.c,E.r,3800000+E.p,flush=True)
        rng=Random(3800000+E.p)
        for mode,sizes in [('control',(4,6)),('anchor',(6,7)),('pair',(10,11))]:
            for m,d,q in product(sizes,(4,6),(2,3)):
                run(E,rng,m,q,mode,d)
