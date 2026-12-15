"""Integer checks of the short movements, cosets and hyperplane identities."""
from itertools import product, combinations
from math import comb
from random import Random
from functools import lru_cache
from collections import Counter
from sympy import Matrix, isprime


def add(a,b,k=1):
    return tuple(x+k*y for x,y in zip(a,b,strict=True))


def rank(rows,r):
    piv={}
    for a in rows:
        u=[x%r for x in a]
        while any(u):
            i=next(i for i,x in enumerate(u) if x)
            if i not in piv:
                piv[i]=[x*pow(u[i],-1,r)%r for x in u]
                break
            u=[(x-u[i]*y)%r for x,y in zip(u,piv[i])]
    return len(piv)


class Lattice:
    def __init__(self,m,b,y):
        r=(1<<b)-1
        assert isprime(r)
        self.m,self.r,self.L=m,r,1<<y
        self.rng=Random(2400+b+m)
        self.I=tuple(range(m))
        self.a=[self.rng.randrange(1,r) for _ in self.I]
        self.off=[self.rng.randrange(r) for _ in self.I]
        self.center=(r//(2*m),self.L//2)
        self.origin=[self.near((i,),None)[0] for i in self.I]
        self.d=(r-m)//2

    @lru_cache(None)
    def basis(self,I):
        r,m,L=self.r,self.m,self.L
        h=len(I)
        # In the multi-slot case omit the last u. Recover it by the sum.
        cols=2*h-int(h>1)
        scales=([m*L]*(cols-h)+[r]*h)
        A=[]
        for j in range(cols-h):
            u=[int(i==j) for i in range(h)]
            if h>1:
                u[-1]=-1
            A.append(u[:cols-h]+[m*self.a[i]*x%r for i,x in zip(I,u)])
        for j in range(h):
            A.append([0]*(cols-h)+[r*int(i==j) for i in range(h)])
        D=Matrix.diag(*scales)
        R=(Matrix(A)*D).lll()*D.inv()
        assert all(x.is_Integer for x in R) and abs(R.det())==r**h
        vec=[]
        for row in R.tolist():
            v=list(map(int,row))
            u=v[:cols-h]
            if h>1:
                u.append(-sum(u))
            z=tuple(zip(u,v[cols-h:]))
            assert all((m*self.a[i]*s-t)%r==0 for i,(s,t) in zip(I,z))
            vec.append(z)
        return vec,R.inv()

    def near(self,I,d,movement=False):
        h=len(I)
        r,m=self.r,self.m
        u=[0]*h
        if h>1:
            u[-1]=d
        v=[(self.a[i]*(m*x+(0 if movement else i))+(0 if movement else self.off[i]))%r
           for i,x in zip(I,u)]
        raw=list(zip(u,v))
        tgt=(d//h,0) if movement else self.center
        if h>1 and not movement:
            tgt=(d//h,self.center[1])
        delta=[tgt[0]-x for x in u[:h-int(h>1)]]+[tgt[1]-t for t in v]
        vec,inv=self.basis(I)
        c=Matrix([delta])*inv
        for coeff,g in zip(c,vec):
            k=int((2*coeff.p+coeff.q)//(2*coeff.q))
            raw=[add(x,y,k) for x,y in zip(raw,g)]
        assert h==1 or sum(x for x,y in raw)==d
        return raw

    def labelcoords(self,i,x):
        delta=add(x,self.origin[i],-1)
        z=Matrix([delta])*self.basis((i,))[1]
        assert all(c.is_Integer for c in z)
        return tuple(map(int,z))

    def check(self,row,D):
        total=0
        for i,(u,v) in enumerate(row):
            c=i+self.m*u
            assert 0<=c<self.r and 0<=v<self.L
            assert (self.a[i]*c+self.off[i])%self.r==v
            total+=c-(self.r-1)//2
        assert total==self.m*D+self.m*(self.m-self.r)//2
        return total%self.r

    def cube(self,i,step):
        S=[j for j in self.I if i!=j]
        x=self.origin[i]
        row=self.near(tuple(S),self.d-x[0])
        row.insert(i,x)
        moves=[]
        for j in S:
            I=tuple(k for k in S if k!=j)
            g=[(0,0)]*self.m
            g[i]=step
            for k,v in zip(I,self.near(I,-step[0],True)):
                g[k]=v
            moves.append(g)
        tally=Counter()
        for bits in product((0,1),repeat=self.m-1):
            p=row.copy()
            for g,bit in zip(moves,bits):
                p=[add(a,b,bit) for a,b in zip(p,g)]
            self.check(p,self.d)
            for j,c in enumerate(p):
                tally[j,c]+=(-1)**sum(bits)
        want=Counter()
        for j in range(self.m):
            want[i,add(x,step,j)]+=(-1)**j*comb(self.m-1,j)
        assert {k:v for k,v in tally.items() if v}==dict(want)

    def run(self):
        m,r=self.m,self.r
        tests=0
        for i in self.I:
            for j in self.I:
                if i==j:
                    continue
                G=self.basis(tuple(k for k in self.I if k!=j))[0]
                P=[g[i-int(i>j)] for g in G]
                # The gcd of the 2-minors is the ambient index.
                from math import gcd
                assert gcd(*(a*d-b*c for (a,b),(c,d) in combinations(P,2)))==r
                tests+=1
        # Independent rank via a set of actual nearby rows evaluated on
        # monomials in abstract slot coordinates, with separate constants.
        base=self.near(self.I,self.d)
        G=self.basis(self.I)[0]
        h=m-1
        exps=list(product(range(h),repeat=2))
        cols=m*len(exps)
        A=[]
        for _ in range(2*cols+5):
            row=base.copy()
            for g in G:
                k=self.rng.randint(-h,h)
                row=[add(x,y,k) for x,y in zip(row,g)]
            self.check(row,self.d)
            coord=[self.labelcoords(i,x) for i,x in enumerate(row)]
            A.append([pow(x,a,r)*pow(y,b,r)%r for x,y in coord for a,b in exps])
        # Constant evaluations on ONE slice leave m constants and one slope.
        R=rank([add(x,A[0],-1) for x in A[1:]],r)
        assert cols-R==m+1
        cubes=0
        if m>=4:
            for i in self.I:
                e1,e2=self.basis((i,))[0]
                for j in (1,7,31):
                    self.cube(i,add((j*e1[0][0],j*e1[0][1]),e2[0],-3))
                    cubes+=1
        print('m bits logL projections slice_rows polynomial_columns rank cubes',
              m,r.bit_length(),self.L.bit_length()-1,tests,len(A),cols,R,cubes)


if __name__=='__main__':
    for args in ((3,31,21),(4,61,49),(5,127,50)):
        Lattice(*args).run()
