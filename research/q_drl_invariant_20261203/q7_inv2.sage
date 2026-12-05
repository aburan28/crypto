# q=7, F_2401, n=4: invariant system with the corrected split (Newton identities, no hand algebra).
FK=GF(7); F=GF(2401,'h'); h=F.gen()
lam=4*h^3+h^2+6; aa=sqrt(lam); bb=sqrt(1-lam); t=bb/(1+aa); k=1/t; Mv=1+lam
EE=EllipticCurve(F,[0,-(1+lam),0,lam,0])
def phiinv(u): return aa*(k+u)/(k-u)
def phi(P): return (aa+1)/bb*(P[0]-aa)/(P[0]+aa)
base={}
for ai in range(1,7):
    x=phiinv(F(ai)); ys=[y for y in F if y^2==x^3-Mv*x^2+lam*x]
    base[ai]=(x,ys[0],EE([x,ys[0]]))
import itertools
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
print('TARGET comb',comb,'u_R',uR,'x(R)',xR)
load('q7coef.sage'); sup=q7sup; co=q7co
Rr=PolynomialRing(F,names=('S1','S2','W0','W1','E')); S1,S2,W0,W1,E=Rr.gens()
FR=Rr.fraction_field()
s3=(W1*E-S1)*E**2/(E**2-1); s1=W1*E-s3; s2=W0*E-1-E**2
e4=E**2
def newton(e,kmax):
    n=len(e)-1; p=[FR(0)]*(kmax+1)
    for kk in range(1,kmax+1):
        tot=FR(0)
        for i in range(1,min(kk,n)+1):
            if kk-i==0:
                tot+=(-1)**(i-1)*e[i]*kk
            else:
                tot+=(-1)**(i-1)*e[i]*p[kk-i]
        p[kk]=tot
    return p
def sigmas(s,ee):
    # s=[1,s1,...,s5], ee=product of the y's; returns (sigma1,sigma2,sigma3) of z_i=y_i+1/y_i
    # p_k(z) = sum_j binom(k,j) P_{k-2j},  P_m = sum y_i^m  (P_m = P_{-m} for m<0 via 1/ee)
    n=len(s)-1
    py=newton(s,3)
    einf=[s[n-j]/ee for j in range(0,n+1)]
    pinv=newton(einf,3)
    P={0:FR(n)}
    for kk in range(1,4):
        P[kk]=py[kk]; P[-kk]=pinv[kk]
    def pk(kk):
        return sum(binomial(kk,j)*P[kk-2*j] for j in range(0,kk+1) if (kk-2*j) in P)
    p=[0]+[pk(kk) for kk in range(1,4)]
    return (p[1],(p[1]**2-p[2])/2,(p[1]**3-3*p[1]*p[2]+2*p[3])/6)
# 4-point consistency
s4=[FR(1),s1,s2,s3,e4]
s1c,s2c,s3c=sigmas(s4,e4)
print('consistency of the 4-point dictionary: s1-ok',s1c-S1,'s2-ok',s2c-S2)
# 5-point ring
u2=uR**2
sp=[FR(1),s1+u2,s2+u2*s1,s3+u2*s2,e4+u2*s3,u2*e4]
E5=E*uR
S1p,S2p,S3p=sigmas(sp,u2*e4)
W0p=(sp[0]+sp[2]+sp[4])/E5; W1p=(sp[1]+sp[3]+sp[5])/E5
Q=FR(0)
for exps,c in zip(sup,co):
    Q=Q+FR(c)*S1p**exps[0]*S2p**exps[1]*S3p**exps[2]*W0p**exps[3]*W1p**exps[4]
num=Q.numerator(); rel=(S2-s2c).numerator()
print('Q_5 numerator E-deg %d, %d terms; octic E-deg %d, %d terms'%(num.degree(E),len(num.dict()),rel.degree(E),len(rel.dict())))
def spec(p,v4): return Rr(p)(S1=v4[0],S2=v4[1],W0=v4[2],W1=v4[3])
Sset=[]
for a1 in range(7):
    for a2 in range(7):
        for a3v in range(7):
            for a4v in range(7):
                vv=tuple(FK(z2) for z2 in (a1,a2,a3v,a4v))
                n1=spec(num,vv); r1=spec(rel,vv)
                if n1==0 or r1==0: Sset.append(vv); continue
                if n1.degree()<0 or r1.degree()<0: continue
                if n1.gcd(r1).degree()>0: Sset.append(vv)
print('INV F_7 solutions',len(Sset))
# standard solutions (same target) and their images
RR=PolynomialRing(F,names=('Y','X')); Y,X=RR.gens()
def S3(x1,x2,U):
    S=x1+x2; P=x1*x2; D2=(x1-x2)^2
    y1s=x1^3-Mv*x1^2+lam*x1; y2s=x2^3-Mv*x2^2+lam*x2
    cc=Mv-S; Q=S^2-P-Mv*S+lam
    return D2*U^2-(2*(y1s+y2s)+2*cc*D2)*U+(Q^2+2*cc*(y1s+y2s)+cc^2*D2)
def uni(p): return p.polynomial(X)
def S5val(x1,x2,x3,x4,x5): return uni(S3(x1,x2,X)).resultant(uni(S3(x3,x4,Y).resultant(S3(x5,X,Y),Y)))
TT=[phiinv(uR)]
def P5val(v):
    xs=[phiinv(F(z)) for z in v]+TT
    return prod(k-x for x in xs)^8*S5val(*xs)/prod(xs)**4
sols=[(i,j,l,m) for i in range(7) for j in range(7) for l in range(7) for m in range(7) if P5val((i,j,l,m))==0]
print('STD zeros',len(sols),'nonzero',len([s for s in sols if all(x!=0 for x in s)]))
def invs5(Xs):
    T.<TT2>=PolynomialRing(F); P=prod(TT2-(x^2+1/x^2) for x in Xs)
    sig=[(-1)**j*P[len(Xs)-j] for j in range(1,len(Xs)-1)]
    e=[F(1)]
    for v in [x^2 for x in Xs]:
        e=[F(1)]+[e[i]+v*e[i-1] for i in range(1,len(e))]+[v*e[-1]]
    En=prod(Xs); n=len(Xs)
    return sig+[sum(e[j] for j in range(0,n+1,2))/En,sum(e[j] for j in range(1,n+1,2))/En]
imgs=set()
for s in sols:
    if any(x==0 for x in s): continue
    imgs.add(tuple(int(x) for x in invs5([F(x) for x in s])))
Sset_int=set(tuple(int(x) for x in v) for v in Sset)
print('STD nonzero invariant images (%d):'%len(imgs),sorted(imgs))
print('images inside INV set:',all(q in Sset_int for q in imgs),' missing:',sorted(imgs-Sset_int))
print('INV valid',len(Sset_int&imgs),'extraneous',len(Sset_int-imgs))
Sv=PolynomialRing(FK,names=('v1','v2','v3','v4')); v1,v2,v3,v4=Sv.gens()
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
Ii=Sv.ideal([ind,v1^7-v1,v2^7-v2,v3^7-v3,v4^7-v4])
gbi=Ii.groebner_basis()
print('INV dim',Ii.dimension(),'gb len',len(gbi),'degs',sorted([q.degree() for q in gbi]),'time %.1fs'%(cputime()-t2))
