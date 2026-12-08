# q=5, F_625, n=4: field/lambda/target setup + S_3 validation.
FK=GF(5); F=F=GF(625,'g'); g=F.gen()
print('F_625 modulus',g.minpoly())
M=None
# --- lambda search: lam and 1-lam squares, 1+a != 0, generic j
best=[]
for lam in F:
    if lam==0 or lam==1: continue
    if not (lam.is_square() and (1-lam).is_square()): continue
    aa=sqrt(lam)
    if 1+aa==0: continue
    j=256*(lam^2-lam+1)^3/(lam^2*(lam-1)^2)
    if j==0 or j==1728: continue
    best.append((lam,aa,sqrt(1-lam),j))
print('lambda candidates',len(best))
lam,aa,bb,j=best[0]
t=bb/(1+aa); k=1/t
print('CHOSEN lam',lam,'a',aa,'b',bb,'j',j,'t',t,'k',k)
EE=EllipticCurve(F,[0,-(1+lam),0,lam,0]); print('#E',EE.cardinality())
Mv=1+lam
def S3(x1,x2,U):
    S=x1+x2; P=x1*x2; D2=(x1-x2)^2
    y1s=x1^3-Mv*x1^2+lam*x1; y2s=x2^3-Mv*x2^2+lam*x2
    cc=Mv-S; Q=S^2-P-Mv*S+lam
    return D2*U^2-(2*(y1s+y2s)+2*cc*D2)*U+(Q^2+2*cc*(y1s+y2s)+cc^2*D2)
Rr=PolynomialRing(F,names=('X',)); X=Rr.gen()
ok=True
pts=[P for P in EE.points() if P[2]==1]
for i in range(1,7):
    P1=pts[3*i]; P2=pts[3*i+7]
    D2=(P1[0]-P2[0])^2
    if S3(P1[0],P2[0],X)!=D2*(X-(P1+P2)[0])*(X-(P1-P2)[0]): ok=False
print('S3 validated',ok)
def phiinv(u): return aa*(k+u)/(k-u)
def phi(P): return (aa+1)/bb*(P[0]-aa)/(P[0]+aa)
# --- Z values on the factor base
print('Z(a)=a^2+1/a^2 for a in F_5^*:',[(int(a),F(1)*a^2+1/a^2) for a in [FK(1),FK(2),FK(3),FK(4)]])
# --- target search over multisets of 4 nonzero a's
import itertools
seen=set(); good=[]
for comb in itertools.combinations_with_replacement([1,2,3,4],4):
    if comb in seen: continue
    seen.add(comb)
    Qs=[]
    for ai in comb:
        x=phiinv(F(ai)); ys=[y for y in F if y^2==x^3-Mv*x^2+lam*x]
        Qs.append(EE([x,ys[0]]))
    Rs=-(Qs[0]+Qs[1]+Qs[2]+Qs[3])
    two_tors = Rs[0] in (0,1,lam)
    atphi_pole = (Rs[0]==-aa)
    u=phi(Rs) if (not two_tors and not atphi_pole) else None
    pole = (u in (k,-k)) if u is not None else None
    good.append((comb,Rs[0],u,two_tors,atphi_pole,pole))
print('multisets',len(good),' non-2-torsion non-pole targets:',len([r for r in good if (not r[3]) and (not r[4]) and r[5]==False]))
for r in good[:12]: print('  ',r)
