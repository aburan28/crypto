# q=7, F_2401: Q_5 collocation on the 32-term support (same engine as f_q5fit.sage).
FK=GF(7); F=GF(2401,'h'); h=F.gen()
lam=4*h^3+h^2+6; aa=sqrt(lam); bb=sqrt(1-lam); t=bb/(1+aa); k=1/t; Mv=1+lam
set_random_seed(7)
print('FIELD F_2401 modulus',h.minpoly())
print('lam',lam,'a',aa,'b',bb,'t',t,'k',k)
RR=PolynomialRing(F,names=('Y','X')); Y,X=RR.gens()
def S3(x1,x2,U):
    S=x1+x2; P=x1*x2; D2=(x1-x2)^2
    y1s=x1^3-Mv*x1^2+lam*x1; y2s=x2^3-Mv*x2^2+lam*x2
    cc=Mv-S; Q=S^2-P-Mv*S+lam
    return D2*U^2-(2*(y1s+y2s)+2*cc*D2)*U+(Q^2+2*cc*(y1s+y2s)+cc^2*D2)
def uni(p): return p.polynomial(X)
def S4poly(x3,x4,x5): return uni(S3(x3,x4,Y).resultant(S3(x5,X,Y),Y))
def S5val(x1,x2,x3,x4,x5): return uni(S3(x1,x2,X)).resultant(S4poly(x3,x4,x5))
def phiinv(u): return aa*(k+u)/(k-u)
def invs(Xs):
    n=len(Xs); T.<TT>=PolynomialRing(F)
    P=prod(TT-(x^2+1/x^2) for x in Xs)
    sig=[(-1)^j*P[n-j] for j in range(1,n-1)]
    e=[F(1)]
    for v in [x^2 for x in Xs]:
        e=[F(1)]+[e[i]+v*e[i-1] for i in range(1,len(e))]+[v*e[-1]]
    En=prod(Xs)
    return sig+[sum(e[j] for j in range(0,n+1,2))/En, sum(e[j] for j in range(1,n+1,2))/En]
def zs(Xs): return [x^2+1/x^2 for x in Xs]
def Q5num(Xs):
    xs=[phiinv(u) for u in Xs]
    return prod(k-u for u in Xs)^8*S5val(*xs)/prod(Xs)^4
def rnd(n):
    while True:
        Xs=[F.random_element() for _ in range(n)]
        if any(u==0 or u==k for u in Xs) or len(set(Xs))<n: continue
        if len(set(zs(Xs)))<n: continue
        # permutation-invariance filter (the q=3 lesson)
        import itertools
        perm=[Xs[1],Xs[0],Xs[4],Xs[3],Xs[2]]
        if Q5num(perm)!=Q5num(Xs): continue
        return Xs
sup=[(0,0,0,0,0),(0,0,0,0,1),(0,0,0,0,2),(0,0,0,0,3),(0,0,0,0,4),(0,0,0,1,0),
     (0,0,0,1,1),(0,0,0,1,2),(0,0,0,1,3),(0,0,0,2,0),(0,0,0,2,1),(0,0,0,2,2),
     (0,0,0,3,0),(0,0,0,3,1),(0,0,0,4,0),(0,0,1,0,0),(0,0,1,0,1),(0,0,1,1,0),
     (0,1,0,0,0),(0,1,0,0,1),(0,1,0,0,2),(0,1,0,1,0),(0,1,0,1,1),(0,1,0,2,0),
     (0,2,0,0,0),(1,0,0,0,1),(1,0,0,0,2),(1,0,0,1,0),(1,0,0,1,1),(1,0,0,2,0),
     (1,0,1,0,0),(2,0,0,0,0)]
def mono(s,v):
    r=F(1)
    for e,u in zip(s,v): r*=u^e
    return r
S=[rnd(5) for _ in range(46)]
A=matrix(F,[[mono(s,invs(Xs)) for s in sup] for Xs in S[:32]])
bvec=vector(F,[Q5num(Xs) for Xs in S[:32]])
print('rank 32x32',A.rank())
co=A.solve_right(bvec)
res=[sum(co[i]*mono(sup[i],invs(Xs)) for i in range(32))-Q5num(Xs) for Xs in S[32:]]
print('held-out residuals (14):',res)
res2=[sum(co[i]*mono(sup[i],invs(Xs)) for i in range(32))-Q5num(Xs) for Xs in [rnd(5) for _ in range(10)]]
print('fresh residuals (10):',res2)
print('nonzero coefficients',len([c for c in co if c!=0]))
for s,c in zip(sup,co): print('   %-18s %s'%(s,c))
with open('q7coef.sage','w') as fh:
    fh.write('q7sup=%s\n'%sup); fh.write('q7co=%s\n'%list(co)); fh.write('q7t=%s\n'%t)
print('wrote q7coef.sage')
