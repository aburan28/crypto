"""Alternating tag directions, uniform output laws and all small erasures."""
from collections import Counter
from itertools import product
import numpy as np
from forest31 import forest
from rank30 import rank


def signed(q):
    return [(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]


def cycles():
    r=5
    for q in (2,3):
        for size in (2,4,6):
            n=size//2
            # Edges (L_j,R_j),(L_{j+1},R_j) around a simple cycle.
            coords=np.indices((r,)*(size+q)).reshape(size+q,-1) if size<=4 else None
            neutral=active=0
            for tags in product(signed(q),repeat=size):
                M=[]
                alt=Counter()
                for a,(i,s) in enumerate(tags):
                    row=[0]*(size+q)
                    row[((a+1)//2)%n]=-1
                    row[n+a//2]=-1
                    row[size+i]=s
                    M.append([x%r for x in row])
                    alt[i]+=s*(-1)**a
                good=any(v%r for v in alt.values())
                assert rank(M,r)==size-1+good
                if coords is not None:
                    image=np.array(M)@coords%r
                    code=(r**np.arange(size))@image
                    counts=np.bincount(code,minlength=r**size)
                    if good:
                        assert (counts==r**q).all()
                    else:
                        assert set(counts.tolist())=={0,r**(q+1)}
                active+=good
                neutral+=not good
            print('cycle q size neutral active direct_frequency',q,size,neutral,active,coords is not None)


def literal(rows,v,h,q,r):
    A=[]
    for ids,i,s in rows:
        x=[0]*(v+h+q)
        for j in ids:
            x[j]=1
        x[v+h+i]=s%r
        A.append(x)
    d=rank([x[:v+h] for x in A],r)
    return d,rank(A,r)-d


def find(q):
    # Search for a compact nonzero example, not a random success estimate.
    r=11
    targets=(2,3,7)
    S=(0,1,3,5,8)
    # Left and right validation vertices 0,1 and 2,3. Bridges 4,5.
    sides=((0,5),(1,5),(4,2),(4,3))
    for endpoints in product(range(r),repeat=6):
        if endpoints[0]==endpoints[1] or endpoints[2]==endpoints[3]:
            continue
        def edge(a,b,t,s):
            x,y=endpoints[a],endpoints[b]
            u=(s*targets[t]-x-y)%r
            if u in S and len({u,x,y})==3:
                return ((a,b,6+S.index(u)),t,s)
        refs=[edge(i,j,0,1) for i,j in sides]
        if not all(refs):
            continue
        tests=[edge(a,b,t,s) for a,b in product((0,1),(2,3)) for t,s in signed(q)]
        rows=refs+[x for x in tests if x]
        if 9<=len(rows)<=11 and literal(rows,6,len(S),q,r)[1]:
            return r,endpoints,S,rows
    raise AssertionError


def erasures(q):
    r,pts,S,rows=find(q)
    for vert in (0,1):
        total=win=active_fail=0
        minimum=len(rows)
        length=4 if vert else len(rows)
        for delete in range(1<<length):
            if vert:
                left=[row for row in rows if all(i>=4 or not (delete>>i&1) for i in row[0][:2])]
            else:
                left=[v for i,v in enumerate(rows) if not (delete>>i&1)]
            d,g=literal(left,6,len(S),q,r)
            f,h,chords,active=forest(left,6,len(S),q,r)
            assert (d,g)==(f,h) and h<=1 and (not h or active)
            total+=1
            win+=h
            active_fail+=int(bool(active) and not h)
            if not h:
                minimum=min(minimum,delete.bit_count())
        print('q endpoint_points rows vertex_erasure masks wins active_miss min_loss',q,pts,len(rows),vert,total,win,active_fail,minimum)


if __name__=='__main__':
    cycles()
    for q in (2,3):
        erasures(q)
