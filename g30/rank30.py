"""Compare private-column elimination with literal matrices and all block subsets."""
from itertools import product
from linear30 import Stream,reduce_block
from collections import Counter


def rank(rows,r):
    # Scalar column operations choosing the *last* pivot.
    basis={}
    for y in rows:
        x=list(y)
        while any(x):
            j=max(i for i,v in enumerate(x) if v)
            if j not in basis:
                basis[j]=[u*pow(x[j],-1,r)%r for u in x]
                break
            x=[(a-x[j]*b)%r for a,b in zip(x,basis[j])]
    return len(basis)


def literal(blocks,n,q,r,l):
    out=[]
    p=n+len(blocks)*l
    for j,rows in enumerate(blocks):
        for I,a,coeff,t,s in rows:
            x=[0]*(p+q)
            for i in I:
                x[i]=a%r
            x[n+j*l:n+(j+1)*l]=[w%r for w in coeff]
            x[p+t]=s%r
            out.append(x)
    h=rank([x[:p] for x in out],r)
    return h,rank(out,r)-h,out


def data(law,q):
    r=11
    shared=(0,1,3,7,2,4,5,9)
    l=2 if law=='U' else 1
    C=10
    n=len(shared)+(l==2)
    m=2+l
    tags=[(t,s) for t in range(q) for s in ((1,-1) if q==2 else (1,))]
    T=[3,5,8]
    for ends in product(range(r),repeat=l):
        if l==2:
            pars=[(1,(1,0),True,0,1),(1,(0,1),True,0,1)]
            pars.extend((1,(1,1),False,t,s) for t,s in tags)
        else:
            pars=[(m+1,(m+1,),False,t,s) for t,s in tags]
            pars.append((m,(2*m,),False,0,1))
        selected=[]
        full=[]
        for w,coeff,ref,t,s in pars:
            raw=0
            for i,j in product(range(4),range(4,8)):
                z=shared[i]+shared[j]+C*ref
                if (w*z+sum(a*x for a,x in zip(coeff,ends))-s*T[t])%r:
                    continue
                pts=[shared[i],shared[j]]+[C]*ref+[x for a,x in zip(coeff,ends) if a]
                ids=(i,j,8) if ref else (i,j)
                if len(set(pts))==m:
                    row=(ids,w,coeff,t,s)
                    full.append(row)
                    if not raw:
                        selected.append(row)
                raw+=1
        yield (n,l,r),selected,full


def checks(law,q):
    checks=0
    blocks=[]
    for (n,l,r),sel,allrows in data(law,q):
        for subset in range(1<<len(sel)):
            s=[v for i,v in enumerate(sel) if (subset>>i)&1]
            a,b=reduce_block(s,n,r,l)
            h,g,rows=literal([s],n,q,r,l)
            vectors=[]
            for v,expr in b:
                z=[sum(expr[i]*rows[i][j] for i in expr)%r for j in range(n+l+q)]
                assert not any(z[n:n+l])
                z=z[:n]+z[n+l:]
                assert z==[v.get(i,0) for i in range(n+q)]
                vectors.append(z)
            assert h==a+rank([x[:n] for x in vectors],r)
            assert h+g==a+rank(vectors,r)
            checks+=1
        blocks.append((sel,allrows))
    # Deterministic ten-block challenge, all deletions of any size.
    B=sorted(blocks,key=lambda z:(-len(z[0]),-len(z[1])))[:10]
    for mode in range(2):
        hist=Counter()
        for mask in range(1<<len(B)):
            keep=[z[mode] for i,z in enumerate(B) if mask>>i&1]
            h,g,rows=literal(keep,n,q,r,l)
            s=Stream(n,q,r,2,True)
            for j,b in enumerate(keep):
                s.insert(b,j,l)
            assert s.flush()==(h,g)
            if g:
                u=s.certificate
                assert u
                offset=[sum(map(len,keep[:i])) for i in range(len(keep))]
                out=[sum(w*rows[offset[i]+v][j] for (i,v),w in u.items())%r
                     for j in range(len(rows[0]))]
                assert not any(out[:-q]) and any(out[-q:])
            hist[mask.bit_count(),g]+=1
        wins=sum(v for (k,g),v in hist.items() if g)
        lose=max(k for k,g in hist if not g)
        print('law q full local_subsets masks wins min_deletions_to_lose',law,q,mode,checks,1<<len(B),wins,len(B)-lose)


if __name__=='__main__':
    for law,q in product('UW',(2,3)):
        checks(law,q)
