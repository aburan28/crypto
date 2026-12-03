# q=7, F_2401, n=4: setup, lambda, target with a known decomposition.
FK=GF(7); F=GF(2401,'h'); h=F.gen()
print('F_2401 modulus',h.minpoly())
lam=4*h^3+h^2+6
aa=sqrt(lam); bb=sqrt(1-lam); t=bb/(1+aa); k=1/t; Mv=1+lam
j=256*(lam^2-lam+1)^3/(lam^2*(lam-1)^2)
EE=EllipticCurve(F,[0,-(1+lam),0,lam,0])
print('CHOSEN lam',lam,'a',aa,'b',bb,'j',j,'t',t,'k',k,'#E',EE.cardinality())
def phiinv(u): return aa*(k+u)/(k-u)
def phi(P): return (aa+1)/bb*(P[0]-aa)/(P[0]+aa)
Rr=PolynomialRing(F,names=('X',)); X=Rr.gen()
def S3(x1,x2,U):
    S=x1+x2; P=x1*x2; D2=(x1-x2)^2
    y1s=x1^3-Mv*x1^2+lam*x1; y2s=x2^3-Mv*x2^2+lam*x2
    cc=Mv-S; Q=S^2-P-Mv*S+lam
    return D2*U^2-(2*(y1s+y2s)+2*cc*D2)*U+(Q^2+2*cc*(y1s+y2s)+cc^2*D2)
ok=True
pts=[P for P in EE.points() if P[2]==1]
for i in range(1,6):
    P1=pts[5*i]; P2=pts[5*i+11]
    D2=(P1[0]-P2[0])^2
    if S3(P1[0],P2[0],X)!=D2*(X-(P1+P2)[0])*(X-(P1-P2)[0]): ok=False
print('S3 validated',ok,'  #rational points',len(pts))
print('Z(a)=a^2+1/a^2:',[(int(a),F(1)*a^2+1/a^2) for a in [FK(i) for i in range(1,7)]])
base={}
for ai in range(1,7):
    x=phiinv(F(ai)); ys=[y for y in F if y^2==x^3-Mv*x^2+lam*x]
    if len(ys)==0: print('  a=%d not on curve'%ai); continue
    base[ai]=(x,ys[0],EE([x,ys[0]]))
print('orders',[(ai,base[ai][2].order()) for ai in sorted(base)])
import itertools
cands=[]
for comb in itertools.combinations_with_replacement(sorted(base),4):
    for sg in itertools.product([1,-1],repeat=4):
        Qs=[EE([base[c][0], sg[i]*base[c][1]]) for i,c in enumerate(comb)]
        Rs=-(Qs[0]+Qs[1]+Qs[2]+Qs[3]); xr=Rs[0]
        if xr in (0,1,lam) or xr==-aa: continue
        u=phi(Rs)
        if u in (0,k,-k): continue
        cands.append((comb,sg,xr,u))
print('usable targets',len(cands))
for c in cands[:6]: print('  ',c)
TGT=cands[0]
print('TARGET comb',TGT[0],'signs',TGT[1],'u_R',TGT[3],'x(R)',TGT[2])
