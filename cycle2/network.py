"""Toy semantic BTN verifier: all tensor ports are bits. Addition is one macro here."""
from itertools import product
from functools import lru_cache
from math import isqrt, prod
from collections import Counter


class Curve:
    def __init__(self,p,a,b,r):
        self.p,self.a,self.r=p,a,r
        assert all(all(x%d for d in range(2,isqrt(x)+1)) for x in (p,r))
        assert a*b*(4*a**3+27*b*b)%p and p!=r
        roots={y*y%p:y for y in range(p)}
        points={None}
        for x in range(p):
            v=(x**3+a*x+b)%p
            if v in roots:
                points.update(((x,roots[v]),(x,-roots[v]%p)))
        assert len(points)==r
        self.bits=p.bit_length()
        self.H=2*self.bits+1
        self.points=[None]
        generator=min(points-{None})
        for i in range(1,r):
            self.points.append(self.plus(self.points[-1],generator))
        assert set(self.points)==points and self.plus(self.points[-1],generator) is None
        self.enc=[self.code(P) for P in self.points]
        self.dec=dict(zip(self.enc,self.points))

    def code(self,P):
        return 1<<(self.H-1) if P is None else (P[0]<<self.bits)|P[1]

    @lru_cache(None)
    def plus(self,P,Q):
        if P is None or Q is None:
            return Q if P is None else P
        x,y=P
        u,v=Q
        p=self.p
        if x==u and (y+v)%p==0:
            return None
        k=((3*x*x+self.a)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
        X=(k*k-x-u)%p
        return X,(k*(x-X)-y)%p

    def neg(self,P):
        return None if P is None else (P[0],-P[1]%self.p)

    def mult(self,P,j):
        out=None
        while j:
            if j&1:
                out=self.plus(out,P)
            j//=2
            P=self.plus(P,P)
        return out

    def add_gate(self,u,v,w):
        return (u in self.dec and v in self.dec and
                self.code(self.plus(self.dec[u],self.dec[v]))==w)


def layout(sizes):
    # The high bit of each later block is its sign.
    return [(n,(n-1).bit_length(),int(i!=0)) for i,n in enumerate(sizes)]


def read(blk,word):
    n,k,s=blk
    j=word%2**k
    if word<0 or word>=1<<(k+s) or j>=n:
        return None
    return j,(-1 if word>>k else 1)


def block(E,seed,blk,word,mode):
    data=read(blk,word)
    if data is None:
        return ()
    j,sign=data
    U,V=seed
    if mode=='expanded':
        terms=[U]
        for i in range(blk[1]):
            terms.append(V if (j>>i)&1 else None)
            V=E.plus(V,V)
    else:
        terms=[E.plus(U,E.mult(V,j))]
    return tuple(E.code(P if sign==1 else E.neg(P)) for P in terms)


def slice_ok(E,seed,blk,word,out,lo,width):
    # A single predicate incident to the address and only this output slice.
    value=block(E,seed,blk,word,'sliced')
    return bool(value) and (value[0]>>lo)%(1<<width)==out


def accepts(E,seeds,blocks,words,mode,width):
    terms=[]
    for seed,blk,word in zip(seeds,blocks,words):
        codes=block(E,seed,blk,word,mode)
        if not codes:
            return False
        if mode=='sliced':
            for i in range(0,E.H,width):
                w=min(width,E.H-i)
                assert slice_ok(E,seed,blk,word,(codes[0]>>i)%(1<<w),i,w)
        terms.extend(codes)
    cur=terms[0]
    for v in terms[1:]:
        w=E.code(E.plus(E.dec[cur],E.dec[v]))
        assert E.add_gate(cur,v,w)
        cur=w
    return cur==E.code(None)


def prefix_search(hits,widths):
    # Exact contraction support, ordered by block, most significant bit first.
    if not hits:
        return None
    for i,k in enumerate(widths):
        for j in reversed(range(k)):
            left=[w for w in hits if not (w[i]>>j)&1]
            if left:
                hits=left
    assert len(hits)==1
    return next(iter(hits))


def check(E,sizes):
    blocks=layout(sizes)
    widths=[k+s for n,k,s in blocks]
    words=list(product(*(range(1<<w) for w in widths)))
    M=prod(sizes)*2**(len(sizes)-1)
    stats=Counter()
    for flat in product(range(E.r),repeat=2*len(blocks)):
        seeds=[(E.points[u],E.points[v]) for u,v in zip(flat[::2],flat[1::2])]
        oracle=set()
        for js in product(*(range(n) for n in sizes)):
            for tail in product((1,-1),repeat=len(sizes)-1):
                row=list(zip(js,(1,)+tail))
                if sum(e*(flat[2*i]+j*flat[2*i+1]) for i,(j,e) in enumerate(row))%E.r==0:
                    oracle.add(tuple(j+(e<0)*2**blk[1] for (j,e),blk in zip(row,blocks)))
        for mode in ('expanded','sliced'):
            found={w for w in words if accepts(E,seeds,blocks,w,mode,3)}
            assert found==oracle
            assert prefix_search(found,widths)==min(oracle,default=None)
        stats[len(oracle)]+=1
    assert sum(z*n for z,n in stats.items())*E.r==M*sum(stats.values())
    assert sum(z*(z-1)*n for z,n in stats.items())*E.r**2==M*(M-1)*sum(stats.values())
    print('curve',E.p,'order',E.r,'sizes',sizes,'seeds',sum(stats.values()),
          'words per seed',len(words),'valid',M,'no match',stats[0])


def mutations(E):
    # Do not trust the output constructors. Check every possible output word.
    full=range(1<<E.H)
    blk=(3,2,1)
    for seed in product(E.points,repeat=2):
        for word in range(8):
            ok=[w for w in full if all(slice_ok(E,seed,blk,word,(w>>i)%(1<<min(3,E.H-i)),i,min(3,E.H-i))
                                      for i in range(0,E.H,3))]
            assert tuple(ok)==block(E,seed,blk,word,'sliced')
    for u,v in product(full,repeat=2):
        count=sum(E.add_gate(u,v,w) for w in full)
        assert count==int(u in E.dec and v in E.dec)
    print('all addition triples',len(full)**3,'all slice assignments',E.r**2*8*len(full))


if __name__=='__main__':
    tiny=Curve(7,1,1,5)
    mutations(tiny)
    check(tiny,(2,3))
    check(tiny,(1,2,1))
    check(Curve(5,2,1,7),(3,2))
