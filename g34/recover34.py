"""F_p quadratic key products and binary search for the first right word.
Toy code uses schoolbook polynomials. Key of infinity is (0,0)."""
from product34 import nu,engine,slow
from collections import Counter
import numpy as np


class Selector:
    def __init__(self,E,outer,right,halves):
        self.E=E
        self.p=E.p
        self.v=nu(E.p)
        self.A=outer
        self.B=right
        self.halves=halves
        self.counts=Counter()
        self.keys=[z or (0,0) for _,z in right]
        self.table={}
        for j,(I,z) in enumerate(right):
            self.table.setdefault(z,j)
        self.root=self.make(0,len(right))
        self.implicit=engine(E)

    def mul(self,u,v):
        a,b=u
        c,d=v
        return ((a*c+self.v*b*d)%self.p,(a*d+b*c)%self.p)

    def make(self,l,r):
        coeff=[(1,0)]
        for a,b in self.keys[l:r]:
            nxt=[(0,0)]+coeff
            for j,v in enumerate(coeff):
                x,y=self.mul((-a,-b),v)
                nxt[j]=((x+nxt[j][0])%self.p,(y+nxt[j][1])%self.p)
            coeff=nxt
        self.counts['coeff']+=len(coeff)
        if r-l<2:
            return (coeff,l,r,None,None)
        k=(l+r)//2
        return (coeff,l,r,self.make(l,k),self.make(k,r))

    def at(self,coeff,key):
        z=(0,0)
        for a,b in reversed(coeff):
            c,d=self.mul(z,key)
            z=(int((a+c)%self.p),int((b+d)%self.p))
        return z

    def find(self,u):
        self.counts['decisions']+=1
        terms=[self.E.plus(u,self.E.neg(z)) for _,z in self.A]
        if not terms:
            return None
        X,Y=np.array([z or (0,0) for z in terms],dtype=np.int64).T
        c,d=0,0
        for a,b in reversed(self.root[0]):
            c,d=(a+c*X+self.v*d*Y)%self.p,(b+c*Y+d*X)%self.p
        hit=np.flatnonzero((c==0)&(d==0))
        xlookup={x for x,y in self.keys}
        self.counts['x_false']+=not len(hit) and any(x in xlookup for x in X)
        if self.counts['decisions']<=4:
            i=(self.counts['decisions']-1)%len(terms)
            logs=Counter()
            val=self.implicit(*self.halves,terms[i],logs)
            assert val==slow(self.E,*self.halves,terms[i])==(int(c[i])**2-self.v*int(d[i])**2)%self.p
            self.counts['implicit']+=1
        if not len(hit):
            assert not any(t in self.table for t in terms)
            return None
        i=int(hit[0])
        node=self.root
        while node[2]-node[1]>1:
            self.counts['prefix']+=1
            node=node[3] if self.at(node[3][0],terms[i] or (0,0))==(0,0) else node[4]
        j=node[1]
        assert (i,j)==next((k,self.table[t]) for k,t in enumerate(terms) if t in self.table)
        return self.A[i][0]+self.B[j][0]
