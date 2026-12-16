"""Held-out toy checks. Literal construction and sparse certificate audit adapted from G34."""
from collections import Counter,defaultdict
from itertools import product
from random import Random
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'g34'),str(root/'g30'),str(root/'g32')]
from product34 import fixture
from panel30 import key,draw,nextprime
from linear30 import echelon
from sparse32 import randomized


def experiment(E,rng,m,h,twice):
    r=E.r
    P=nextprime(2*E.p+1)
    codes={key(E,x):x for x in E.points}
    l=h*(m-1)
    d=l-l//2
    w=1
    while 2*(r*w)**l<twice*r*P**l:
        w+=1

    def add(pts):
        v=None
        for x in pts:
            v=E.plus(v,x)
        return v

    def fresh():
        while True:
            item=next(draw(E,P,codes,rng,1),())
            if item:
                return item[0]

    pts=[]
    pools=[]
    for _ in range(l):
        first=len(pts)
        pts.extend(draw(E,P,codes,rng,w))
        pools.append(range(first,len(pts)))
    common={j:v[0] for j,v in enumerate(pts)}
    padding=[]
    while len(padding)<(h-1)*(m-3):
        z=fresh()
        if z not in [common[a] for a in padding]:
            padding.append(len(common))
            common[len(common)]=z
    n=len(common)
    C=add(common[j] for j in padding)
    T=rng.sample(E.points[1:],3)

    def total(I):
        return add(common[i] for i in I)

    def target(j,s):
        return T[j] if s==1 else E.neg(T[j])

    def bundle(b,j,x,I):
        e=(b,j)
        if h==1:
            return {},[[e,*I]]
        y,z=(e,I,0),(e,I,1)
        A,B=I[:m-1],I[m-1:]
        private={y:E.plus(T[0],E.neg(total(A))),z:E.plus(T[0],E.neg(total(B)))}
        return private,[[e,y,z,*padding],[y,*A],[z,*B]]

    table=defaultdict(list)
    for I in product(*pools):
        table[total(I)].append(I)
    outer=[(I,total(I)) for I in product(*pools[:-d])]
    right=[(I,total(I)) for I in product(*pools[-d:])]
    # Test two independent paths. Only the reference reads the full Cartesian table.
    assert w<E.p
    images=[v[1] for v in pts]
    inverse=[{images[i]:i for i in A} for A in pools]
    index=defaultdict(list)
    for I,v in right:
        index[v].append(tuple(images[i] for i in I))
    cut=P*r//(4*max(r,len(outer)*len(right)))
    assert cut>0
    def new_mask():
        return rng.randrange(1,P),rng.randrange(P)
    def passes(img,mask):
        return (mask[0]*img+mask[1])%P<cut
    bank=[new_mask() for _ in range(32)]

    compact={v:(len(H),)+tuple(map(sum,zip(*H))) for v,H in index.items()}

    def find_all(u,raw,fresh_mask,stats):
        # Each slot gets one base-field digit in the toy. Compute the
        # dual-number product by matching a left sum with a right bucket.
        buckets={}
        for A,v in outer:
            for digits in index.get(E.plus(u,E.neg(v)),()):
                word=tuple(images[i] for i in A)+digits
                values=buckets.setdefault(word[0],[0]*(l+1))
                for j,c in enumerate((1,)+word):
                    values[j]+=c
        grouped={}
        for A,v in outer:
            item=compact.get(E.plus(u,E.neg(v)))
            if item:
                ct,*tail=item
                vals=grouped.setdefault(images[A[0]],[0]*(l+1))
                for j,c in enumerate([ct]+[ct*images[i] for i in A]+tail):
                    vals[j]+=c
        assert grouped==buckets
        picks=[]
        sums=[]
        for mask in bank+[fresh_mask]:
            total_vec=[0]*(l+1)
            for d0,vec in buckets.items():
                if passes(d0,mask):
                    for i,t in enumerate(vec):
                        total_vec[i]=(total_vec[i]+t)%E.p
            ref=[I for I in raw if passes(images[I[0]],mask)]
            assert total_vec==[len(ref)%E.p]+[sum(images[I[i]] for I in ref)%E.p for i in range(l)]
            stats['coeff']+=1
            stats['empty']+=not ref
            stats['many']+=len(ref)>1
            candidate=tuple(A.get(digit) for A,digit in zip(inverse,total_vec[1:],strict=True))
            if None in candidate or not passes(images[candidate[0]],mask) or total(candidate)!=u:
                candidate=None
            assert candidate is None or candidate in ref
            sums.append(candidate)
            stats['extra']+=len(ref)>1 and candidate is not None
            pick=candidate if total_vec[0]==1 else None
            assert len(ref)<E.p and pick==(ref[0] if len(ref)==1 else None)
            stats['decoded']+=pick is not None
            picks.append(pick)
        chosen=next((x for x in picks[:-1] if x is not None),None)
        stats['bank']+=chosen is not None
        stats['changed']+=chosen is not None and chosen!=raw[0]
        stats['single']+=picks[-1] is not None
        relaxed=next((x for x in sums[:-1] if x is not None),None)
        assert not chosen or relaxed
        stats['relaxed']+=relaxed is not None
        stats['diff']+=relaxed!=chosen
        return chosen,picks[-1],relaxed

    for q in (2,3):
        choices={}
        stats=Counter()
        tags=[(j,s) for j in range(q) for s in ((1,-1) if q==2 else (1,))]
        rows=[[] for _ in range(5)]
        records={}
        seen=set()
        cap=6*n
        for b in range(cap):
            a,s=rng.choice(tags)
            X=[fresh() for _ in range(m-1)]
            X.append(E.plus(target(a,s),E.neg(add(X))))
            assert add(X)==target(a,s)
            if len(set(X))!=m:
                stats['repeat']+=1
                continue
            records[b]=X,a,s
            options=[[] for _ in range(5)]
            for j,x in enumerate(X):
                u=E.plus(T[0],E.neg(x)) if h==1 else add((T[0],x,C))
                raw=table.get(u,[])
                seen.add(u)
                stats['tasks']+=1
                stats['hit']+=bool(raw)
                stats['multi']+=len(raw)>1
                selected,single,relaxed=find_all(u,raw,new_mask(),stats)
                assert choices.setdefault(u,(selected,relaxed))==(selected,relaxed)
                stats['mark']+=len({I[0] for I in raw})<len(raw)
                valid=[]
                for pos,I in enumerate(raw):
                    extra,support=bundle(b,j,x,I)
                    extra[b,j]=x
                    def val(v):
                        return common[v] if type(v)==int else extra[v]
                    assert all(len(ids)==m and add(map(val,ids))==T[0] for ids in support)
                    if all(len(set(map(val,ids)))==m for ids in support):
                        valid.append(I)
                    else:
                        stats['invalid']+=1
                        stats['badfirst']+=pos==0
                stats['badbank']+=selected is not None and selected not in valid
                options[0].append([selected] if selected in valid else [])
                options[1].append([single] if single in valid else [])
                options[2].append([raw[0]] if raw and raw[0] in valid else [])
                options[3].append(valid)
                options[4].append([relaxed] if relaxed in valid else [])
            for mode,L in enumerate(options):
                if mode==3:
                    for j,A in enumerate(L):
                        for I in A[1:]:
                            diff=Counter(I)
                            diff.subtract(A[0])
                            rows[mode].append(({v:(3-2*h)*c%r for v,c in diff.items() if c},
                                               b,False,[(j,I,1),(j,A[0],-1)]))
                if all(L):
                    stats['complete'+str(mode)]+=1
                    v=Counter()
                    v[n+a]=s
                    for A in L:
                        for i in A[0]:
                            v[i]+=2*h-3
                        for i in padding:
                            v[i]-=1
                        v[n]+=2*h-3
                    rows[mode].append(({j:c%r for j,c in v.items() if c},
                                       b,True,[(j,A[0],-1) for j,A in enumerate(L)]))

        def verify(mode):
            R=rows[mode]
            A=np.zeros((len(R),n+q),dtype=np.int64)
            for out,(row,*_) in zip(A,R):
                for j,y in row.items():
                    out[j]=y
            (rank,g),chosen=echelon(A,r,n)
            if not g:
                return rank,g,0,0
            assert g==1
            basis=[R[i] for i in chosen]
            cols=[{a:y for a,y in col.items() if a<=n} for col,*_ in basis]
            sol,_=randomized(cols,[0]*n+[1],r,Random(35000000+r+q+n+mode),6)
            assert sol
            weights=Counter()
            for c,(_,b,main,terms) in zip(sol,basis,strict=True):
                if main:
                    weights[b,-1,()]+=c
                for j,I,sign in terms:
                    weights[b,j,I]+=sign*c
            literal=Counter()
            physical=Counter()
            tag=Counter()
            active=set()
            count=0

            def check(ids,coef,i,sign):
                nonlocal count
                count+=1
                assert len(ids)==len({points[v] for v in ids})==m
                assert add(points[v] for v in ids)==target(i,sign)
                for v in ids:
                    literal[v]+=coef
                    physical[points[v]]+=coef
                tag[i]+=coef*sign
            for (b,j,I),c in weights.items():
                if c%r==0:
                    continue
                X,i,sign=records[b]
                points=dict(common)
                points.update({(b,t):x for t,x in enumerate(X)})
                if j==-1:
                    check([(b,t) for t in range(m)],c,i,sign)
                else:
                    active.add((b,j))
                    for v,pool in zip(I,pools,strict=True):
                        assert v in pool
                        point,img,a,t=pts[v]
                        assert (a*key(E,point)+t)%P==img<w
                    joins,literal_rows=bundle(b,j,X[j],I)
                    points.update(joins)
                    for t,ids in enumerate(literal_rows):
                        check(ids,-c if t else c,0,1)
            assert not any(y%r for y in (*literal.values(),*physical.values()))
            assert tag[0]%r==1 and active
            return rank,g,len(active),count
        scores=[verify(i) for i in range(5)]
        assert all(t[0]<=scores[3][0] and t[1]<=scores[3][1] for t in scores)
        assert stats['coeff']==stats['tasks']*33==stats['empty']+stats['many']+stats['decoded']
        print(m,h,q,twice,n,len(outer),len(right),len(seen),cap,cut,
              *(stats[k] for k in FIELDS),*(x for t in scores for x in t),flush=True)
        E.plus.cache_clear()


FIELDS=('repeat tasks hit multi mark coeff empty many decoded bank changed single invalid badfirst badbank '
        'complete0 complete1 complete2 complete3 extra relaxed diff complete4').split()
if __name__=='__main__':
    print('m h q twice_mu n outer inner unique cap cut',*FIELDS,
          *(s+'_'+t for s in ('bank','single','first','full','relaxed') for t in ('rank','g','active','rows')))
    for start in (503,809):
        E=fixture(start,a=47)
        print('fixture p a c r seed',E.p,E.a,E.c,E.r,3500000+E.p,flush=True)
        rng=Random(3500000+E.p)
        for m,h,twice in product((3,4),(1,2),(1,8)):
            experiment(E,rng,m,h,twice)
