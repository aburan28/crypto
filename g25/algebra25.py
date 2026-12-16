"""Independent small enumeration of rank changes and separated rows."""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from pathlib import Path
import sys
from incidence25 import digits,words,stream,measure,matrices
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import rank


def exhaustive():
    r=7
    hist=Counter()
    examples={}
    for S in ((-1,0,1),(0,1,3)):
        for A in combinations_with_replacement(range(r),3):
            W=words(list(enumerate(A)),[S]*3,r)
            for q in (2,3):
                for T in combinations(range(1,r),q):
                    R=list(stream(W,T,r))
                    direct=set()
                    for J in product(range(3),range(3,6),range(6,9)):
                        vals=[W[j][-1] for j in J]
                        if len(set(vals))<3:
                            continue
                        for sign in ((1,-1) if q==2 else (1,)):
                            y=sign*sum(vals)%r
                            if y in T:
                                direct.add((J,T.index(y),sign))
                    assert direct==set(R) and len(R)==len(direct)
                    a,b,c,d=measure(W,R,q,r,rank)
                    hist['cases']+=1
                    hist['physical_hit']+=d[1]
                    assert d[1]<=1
                    for tag,event in [('anchor_false',a[1]>b[1]),('slope_false',b[1]>c[1]),
                                      ('merge_gain',d[1]>c[1])]:
                        if event:
                            hist[tag]+=1
                            examples.setdefault(tag,(S,A,T,len(R),a,b,c,d))
                    # Add zero-tag word equality rows and check projection
                    # against the independent physical-point matrix.
                    E,n=matrices(W,R,q,r,'words')
                    E=E.tolist()
                    seen={}
                    for i,w in enumerate(W):
                        y=w[-1]
                        if y in seen:
                            row=[0]*(n+q)
                            row[i]=1
                            row[seen[y]]=r-1
                            E.append(row)
                        else:
                            seen[y]=i
                    assert rank(E,r)-rank([row[:n] for row in E],r)==d[1]
    print('exhaustive',sorted(hist.items()))
    for k in sorted(examples):
        print(k,examples[k])
    assert len(examples)==3


def separated():
    r=101
    A=(1,34,67)
    S=digits(3,2)
    W=words(list(enumerate(A)),[S]*3,r)
    assert len(set(z[-1] for z in W))==len(W)
    for T in ((1,2),(1,2,3)):
        R=list(stream(W,T,r))
        z=measure(W,R,len(T),r,rank)
        assert z[1][1]==z[2][1]==z[3][1]==1
        a=[row for row in R if row[1:]==(0,1)]
        # Unshifted positive slice. Affine functions with one common
        # slope and three constants subject to one sum equation.
        B,n=matrices(W,a,len(T),r,'words')
        assert n-rank(B[:,:n].tolist(),r)==3
        print('separated tags raw rows base rows rank pairs',len(T),len(R),len(a),z)


if __name__=='__main__':
    exhaustive()
    separated()
