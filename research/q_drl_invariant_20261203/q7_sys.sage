# q=7, F_2401, n=4: standard P_5 system and invariant Q_5 system, both with field equations.
FK=GF(7); F=GF(2401,'h'); h=F.gen()
lam=4*h^3+h^2+6; aa=sqrt(lam); bb=sqrt(1-lam); t=bb/(1+aa); k=1/t; Mv=1+lam
EE=EllipticCurve(F,[0,-(1+lam),0,lam,0])
print('FIELD F_2401 modulus',h.minpoly())
print('lam',lam,'a',aa,'b',bb,'t',t,'k',k,'j',256*(lam^2-lam+1)^3/(lam^2*(lam-1)^2),'#E',EE.cardinality())
def phiinv(u): return aa*(k+u)/(k-u)
def phi(P): return (aa+1)/bb*(P[0]-aa)/(P[0]+aa)
# ---------- target: comb (1,2,3,4), first usable sign pattern ----------
import itertools
base={}
for ai in range(1,7):
    x=phiinv(F(ai)); ys=[y for y in F if y^2==x^3-Mv*x^2+lam*x]
    base[ai]=(x,ys[0],EE([x,ys[0]]))
TGT=None
for comb in [(1,2,3,4),(1,1,2,3),(2,2,3,4),(1,2,2,3),(2,3,4,5)]:
    for sg in itertools.product([1,-1],repeat=4):
        Qs=[EE([base[c][0], sg[i]*base[c][1]]) for i,c in enumerate(comb)]
        Rs=-(Qs[0]+Qs[1]+Qs[2]+Qs[3]); xr=Rs[0]
        if xr in (0,1,lam) or xr==-aa: continue
        u=phi(Rs)
        if u in (0,k,-k): continue
        TGT=(comb,sg,u,xr); break
    if TGT: break
comb,sg,uR,xR=TGT
print('TARGET comb',comb,'signs',sg,'u_R',uR,'x(R)',xR,'  phiinv ok',phiinv(uR)==xR)
# ---------- invariant dictionary (same as the q=3 cell) ----------
def invs(Xs):
    n=len(Xs); T.<TT>=PolynomialRing(F)
    P=prod(TT-(x^2+1/x^2) for x in Xs)
    sig=[(-1)^j*P[n-j] for j in range(1,n-1)]
    e=[F(1)]
    for v in [x^2 for x in Xs]:
        e=[F(1)]+[e[i]+v*e[i-1] for i in range(1,len(e))]+[v*e[-1]]
    En=prod(Xs)
    return sig+[sum(e[j] for j in range(0,n+1,2))/En, sum(e[j] for j in range(1,n+1,2))/En]
# ---------- standard system: P_5 on F_7^4 ----------
RR=PolynomialRing(F,names=('Y','X')); Y,X=RR.gens()
def S3(x1,x2,U):
    S=x1+x2; P=x1*x2; D2=(x1-x2)^2
    y1s=x1^3-Mv*x1^2+lam*x1; y2s=x2^3-Mv*x2^2+lam*x2
    cc=Mv-S; Q=S^2-P-Mv*S+lam
    return D2*U^2-(2*(y1s+y2s)+2*cc*D2)*U+(Q^2+2*cc*(y1s+y2s)+cc^2*D2)
def uni(p): return p.polynomial(X)
def S4poly(x3,x4,x5): return uni(S3(x3,x4,Y).resultant(S3(x5,X,Y),Y))
def S5val(x1,x2,x3,x4,x5): return uni(S3(x1,x2,X)).resultant(S4poly(x3,x4,x5))
TT=[phiinv(uR)]
def P5val(v):
    xs=[phiinv(F(z)) for z in v]+TT
    return prod(k-x for x in xs)^8*S5val(*xs)/prod(xs)^4
t0=cputime()
vals={}
for i in range(7):
    for j in range(7):
        for l in range(7):
            for m in range(7):
                vals[(i,j,l,m)]=P5val((i,j,l,m))
print('P5 evaluated on F_7^4 in %.1fs; zeros %d'%(cputime()-t0,len([v for v in vals.values() if v==0])))
print('value at constructed quadruple',vals[comb])
# ---------- interpolate mod field equations ----------
Sv=PolynomialRing(FK,names=('v1','v2','v3','v4')); v1,v2,v3,v4=Sv.gens()
def L(c,tt):
    num=Sv(1); den=FK(1)
    for d in range(7):
        if d==c: continue
        num=num*(tt-d); den=den*(FK(c)-d)
    return num/den
COORD={}
for c0 in range(7):
    for c1 in range(7):
        for c2 in range(7):
            for c3 in range(7):
                COORD[F(c0)+F(c1)*h+F(c2)*h**2+F(c3)*h**3]=(c0,c1,c2,c3)
JV=Sv.ideal([v1^7-v1,v2^7-v2,v3^7-v3,v4^7-v4])
eqs_src=[]
for kk in range(4):
    Pk=Sv(0)
    for v,val in vals.items():
        vec=COORD[val]
        Pk=Pk+Sv(FK(vec[kk]))*L(v[0],v1)*L(v[1],v2)*L(v[2],v3)*L(v[3],v4)
    eqs_src.append(JV.reduce(Pk))
print('standard scalar components: degrees',[e.degree() for e in eqs_src],'terms',[len(e.dict()) for e in eqs_src])
t1=cputime()
Istd=Sv.ideal(eqs_src+[v1^7-v1,v2^7-v2,v3^7-v3,v4^7-v4])
gb=Istd.groebner_basis()
print('STD dim',Istd.dimension(),'gb len',len(gb),'degs',sorted([q.degree() for q in gb]),'time %.1fs'%(cputime()-t1))
sols=[v for v in vals if vals[v]==0]
print('STD F_7 solutions',len(sols),' nonzero',[s for s in sols if all(x!=0 for x in s)][:20],'count nz',len([s for s in sols if all(x!=0 for x in s)]))
# ---------- invariant system ----------
Rr=PolynomialRing(F,names=('S1','S2','W0','W1','E')); S1,S2,W0,W1,E=Rr.gens()
FR=Rr.fraction_field()
s3=(W1*E-S1)*E**2/(E**2-1); s1=W1*E-s3; s2=W0*E-1-E**2
sig1=s1+s3/E**2; sig2=s2+(s1*s3+s2)/E**2-4; sig3=s3+(s1+s2*s3)/E**2-3*s1
z=uR**2+1/uR**2
Sig1=sig1+z; Sig2=sig2+z*sig1; Sig3=sig3+z*sig2
W05=(W0+uR**2*W1)/uR; W15=(W1+uR**2*W0)/uR
load('q7coef.sage'); sup=q7sup; co=q7co
Q=FR(0)
for exps,c in zip(sup,co):
    Q=Q+FR(c)*Sig1**exps[0]*Sig2**exps[1]*Sig3**exps[2]*W05**exps[3]*W15**exps[4]
num=Q.numerator(); rel=(S2-(s2+(s1*s3+s2)/E**2-4)).numerator()
print('Q_5 numerator E-deg %d, %d terms; octic E-deg %d, %d terms'%(num.degree(E),len(num.dict()),rel.degree(E),len(rel.dict())))
def spec(p,vals4): return Rr(p)(S1=vals4[0],S2=vals4[1],W0=vals4[2],W1=vals4[3])
Sset=[]; defin=0
for a1 in range(7):
    for a2 in range(7):
        for a3v in range(7):
            for a4v in range(7):
                vv=tuple(FK(z2) for z2 in (a1,a2,a3v,a4v))
                n1=spec(num,vv); r1=spec(rel,vv)
                if n1==0 or r1==0: Sset.append(vv); continue
                if n1.degree()<0 or r1.degree()<0: continue
                if n1.gcd(r1).degree()>0: Sset.append(vv)
                else: defin+=1
print('INV F_7 solutions',len(Sset),'(definite non-solutions %d of %d)'%(defin,7**4))
# ---------- valid vs extraneous ----------
imgs=set()
for s in sols:
    if any(x==0 for x in s): continue
    q=invs([F(x) for x in s]); imgs.add(tuple(int(x) for x in q))
Sset_int=set(tuple(int(x) for x in v) for v in Sset)
print('STD nonzero solutions: %d, distinct invariant images: %d -> %s'%(len([s for s in sols if all(x!=0 for x in s)]),len(imgs),sorted(imgs)))
print('all images inside INV set:',all(q in Sset_int for q in imgs))
print('INV valid',len(Sset_int & imgs),'extraneous',len(Sset_int-imgs))
# ---------- invariant GB from the point set ----------
def Lf(c,tt):
    num2=Sv(1); den=FK(1)
    for d in range(7):
        if d==c: continue
        num2=num2*(tt-d); den=den*(FK(c)-d)
    return num2/den
ind=Sv(0)
for i in range(7):
    for j in range(7):
        for l in range(7):
            for m in range(7):
                if (i,j,l,m) in Sset_int: continue
                ind=ind+Lf(i,v1)*Lf(j,v2)*Lf(l,v3)*Lf(m,v4)
t2=cputime()
Ii=Sv.ideal([ind]+[v1^7-v1,v2^7-v2,v3^7-v3,v4^7-v4])
gbi=Ii.groebner_basis()
print('INV dim',Ii.dimension(),'gb len',len(gbi),'degs',sorted([q.degree() for q in gbi]),'time %.1fs'%(cputime()-t2))
