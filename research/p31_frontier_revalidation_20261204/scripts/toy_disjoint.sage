"""End-to-end index calculus with disjoint per-slot interval bases."""
import json, random, sys
from math import gcd
from sage.all import EllipticCurve, GF, ZZ, QQ, matrix

def pick_curve(p, a=-3):
    for b in range(1,500):
        if (4*a**3+27*b**2)%p==0: continue
        E=EllipticCurve(GF(p),[a,b])
        if E.order().is_prime(): return E

def base(E,p,lo,B):
    out=[]; a,b=int(E.a4()),int(E.a6())
    for x in range(lo,lo+B):
        rhs=(x*x*x+a*x+b)%p
        if rhs==0: out.append(E((x,0))); continue
        if not GF(p)(rhs).is_square(): continue
        y=int(GF(p)(rhs).sqrt())
        out.append(E((x,y))); out.append(E((x,p-y)))
    return out

def enc(A): return -1 if A.is_zero() else (int(A[0])<<1)|(int(A[1])&1)

def main(p,m,B,samples_seed):
    rng=random.Random(int(samples_seed))
    E=pick_curve(p); n=int(E.order())
    lo=[1, p//3, 2*p//3][:m]
    bases=[base(E,p,l,B) for l in lo]
    K=int(10*m*max(len(F) for F in bases))+1
    pairs={}
    for A in bases[0]:
        for C in bases[1]: pairs[A+C]=(A,C)
    P=E.random_point()
    xi=rng.randrange(1,n); Q=xi*P
    rels=[]; trials=0
    while len(rels)<K and trials<20*K:
        trials+=1
        u=rng.randrange(n); v=rng.randrange(n)
        R=u*P+v*Q
        for A3 in bases[-1]:
            pr=pairs.get(R-A3)
            if pr is not None:
                rels.append((u,v,pr[0],pr[1],A3))
    cols={}; rows=[]
    for u,v,A1,A2,A3 in rels:
        idx=[]
        for slot,A in enumerate((A1,A2,A3)):
            idx.append(cols.setdefault((slot,enc(A)),len(cols)))
        rows.append(idx)
    M=matrix(ZZ,len(rels),len(cols))
    for i,idx in enumerate(rows):
        for j in idx: M[i,j]=1
    ker=M.change_ring(QQ).left_kernel()
    lam=ker.basis()[0]
    den=1
    for z in lam: den=den*z.denominator()//gcd(den,z.denominator())
    lam=[int(z*den) for z in lam]
    g=0
    for z in lam: g=gcd(g,abs(z))
    lam=[z//g for z in lam] if g else lam
    U=sum(lam[i]*rels[i][0] for i in range(len(rels)))
    V=sum(lam[i]*rels[i][1] for i in range(len(rels)))
    if gcd(V%n,n)!=1: return {"ok":False,"reason":"gcd","trials":trials}
    x=(-U*pow(V,-1,n))%n
    return {"p":p,"n":n,"m":m,"B":B,"sizes":[len(F) for F in bases],"K":K,
            "relations":len(rels),"cols":len(cols),"trials":trials,
            "trials_per_rel":round(trials/len(rels),3),"xi":xi,"x":x,
            "ok":bool(x*P==Q)}

print(json.dumps(main(65537,3,40,int('7')), default=int))
print(json.dumps(main(1009,3,8,int('7')), default=int))
