from sage.all import GF, PolynomialRing, EllipticCurve, matrix, ZZ
from itertools import product
from random import Random
import math

def run(p, L, deg, seed=5, tries=2):
    F=GF(p); A,B=-3,1; E=EllipticCurve(F,[A,B]); rng=Random(int(seed))
    R=PolynomialRing(F,names=("X","Y","Z","W","T")); X,Y,Z,W,T=R.gens()
    S3=((X-Y)**2*Z**2-2*((X+Y)*(X*Y+A)+2*B)*Z+(X*Y-A)**2-4*B*(X+Y))
    S4=S3(X=X,Y=Y,Z=T).resultant(S3(X=Z,Y=W,Z=T),T)
    FB=[]
    for x in range(1,L+1):
        rhs=(x**3+A*x+B)%p
        if rhs==0: FB.append(E((x,0)))
        elif pow(rhs,(p-1)//2,p)==1:
            y=int(F(rhs).sqrt()); FB.append(E((x,y))); FB.append(E((x,p-y)))
    for _ in range(tries):
        A1,A2,A3=(FB[rng.randrange(len(FB))] for _ in range(3)); Rp=A1+A2+A3
        x1,x2,x3,xR=int(A1[0]),int(A2[0]),int(A3[0]),int(Rp[0])
        S4x=S4(W=xR)
        Rz=PolynomialRing(F,names=("x","y","z")); xx,yy,zz=Rz.gens()
        f=Rz(0)
        for mon,coef in S4x.dict().items():
            e=tuple(mon); cv=int(coef)
            if cv>p//2: cv-=p
            f+=cv*xx**e[0]*yy**e[1]*zz**e[2]
        mons=[t for t in product(range(deg+1),repeat=3)]
        cols=[t for t in product(range(deg+5),repeat=3)]
        ci={t:i for i,t in enumerate(cols)}
        rows=[]
        for (a,b,c) in mons:
            row=[0]*len(cols)
            for mon,coef in f.dict().items():
                e=tuple(mon); tgt=(e[0]+a,e[1]+b,e[2]+c)
                if tgt in ci:
                    cv=int(coef)
                    if cv>p//2: cv-=p
                    row[ci[tgt]]+=cv*(L**(a+b+c))
            if any(row): rows.append(row)
        for (a,b,c) in mons:
            if (a,b,c) in ci:
                row=[0]*len(cols); row[ci[(a,b,c)]]=p*(L**(a+b+c)); rows.append(row)
        M=matrix(ZZ,rows); Lr=M.LLL()
        N=len(cols); hg=float(p)/math.sqrt(N)
        best_norm=None; hits=0; genuine=0
        for i in range(Lr.nrows()):
            row=Lr[i]
            if all(v==0 for v in row): continue
            num=0
            for (a,b,c) in cols:
                v=row[ci[(a,b,c)]]
                if v: num+=v*(x1**a)*(x2**b)*(x3**c)
            nrm=float(sum(int(v)*int(v) for v in row))**0.5
            if num==0:
                hits+=1
                if best_norm is None or nrm<best_norm: best_norm=nrm
                if nrm<hg: genuine+=1
        print("p=%d L=%d deg=%d box=%s vanishing(nonzero)=%d best_norm=%.3g HG=%.3g genuine=%d" %
              (p,L,deg,(x1,x2,x3),hits,best_norm or -1,hg,genuine), flush=True)

run(65537, 5, 2)
run(65537, 40, 2)
run(1048573, 15, 4)
run(1048573, 101, 4)
