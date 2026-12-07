F3=GF(3); F27=GF(27,'a'); g=F27.gen()
lam=2*g^2+2; a=sqrt(lam); b=sqrt(1-lam); t=b/(1+a)
E=EllipticCurve(F27,[0,-(1+lam),0,lam,0])
def phi(P): return (a+1)/b*(P[0]-a)/(P[0]+a)
def comps(poly,gens,F):
    eqs=[F3(0)]*F.degree()
    for mono,coef in poly.dict().items():
        vec=coef.polynomial().list()+[0]*(F.degree()-len(coef.polynomial().list()))
        for k in range(F.degree()):
            m=F3(1)
            for gg,e in zip(gens,mono): m*=gg^e
            eqs[k]+=F3(vec[k])*m
    return eqs
S.<v1,v2,v3>=PolynomialRing(F3)
u4=F27(2)
s1=v1^2+v2^2+v3^2+u4^2
s2=v1^2*v2^2+v1^2*v3^2+v2^2*v3^2+u4^2*(v1^2+v2^2+v3^2)
s3=v1^2*v2^2*v3^2+u4^2*(v1^2*v2^2+v1^2*v3^2+v2^2*v3^2)
e4=v1*v2*v3*u4
P4=t^2*(s1^2-2*s1*s3-4*s2*e4^2+8*s2*e4-4*s2+s3^2+8*e4^3-16*e4^2+8*e4)+4*(t^4+1)*(s1*e4^2-s1*e4-s3*e4+s3)
eqs=comps(P4,(v1,v2,v3),F27)
std=[(i,j,k) for i in range(3) for j in range(3) for k in range(3) if all(e(v1=i,v2=j,v3=k)==0 for e in eqs)]
print('std sols',len(std),std)
# invariants of each std solution (skip zeros)
import itertools
def inv_tuple(triple):
    us=[F3(x) for x in triple]
    if any(u==0 for u in us): return None
    Z=[u^2+1/u^2 for u in us]
    sig1=sum(Z)
    e=us[0]*us[1]*us[2]
    ss=[u^2 for u in us]
    s1v=sum(ss); s2v=ss[0]*ss[1]+ss[0]*ss[2]+ss[1]*ss[2]
    w0=(1+s2v)/e; w1=(s1v+e^2)/e
    return (sig1,w0,w1)
imgs=set()
for tr in std:
    it=inv_tuple(tr)
    if it: imgs.add(it)
print('std invariant images',len(imgs),sorted(imgs))
# invariant system
Rr.<S1,W0,W1,E>=PolynomialRing(F27); K=Rr.fraction_field()
s1e=E*W1-E^2; s2e=E*W0-1
Sig2=(S1^2-(s1e^2-2*s2e+6+(s2e^2-2*s1e*E^2)/E^4))/2
Z4=u4^2+1/u4^2
w04=(1+(s2e+u4^2*s1e)+u4^2*E^2)/(E*u4)
w14=(s1e+u4^2+E^2+u4^2*s2e)/(E*u4)
Q4=4*(t^4+1)*(S1+Z4)-4*t^2*(Sig2+Z4*S1)+t^2*w14^2-4*(t^4+1)*w14+8*t^2*w04-32*t^2
num=K(Q4).numerator(); quartic=E^4-W1*E^3+S1*E^2-W0*E+1
res=num.resultant(quartic,E)
T.<s1v,w0v,w1v>=PolynomialRing(F3)
eqi=comps(res,(s1v,w0v,w1v),F27)
inv=[(i,j,k) for i in range(3) for j in range(3) for k in range(3) if all(e(s1v=i,w0v=j,w1v=k)==0 for e in eqi)]
print('inv sols',len(inv),inv)
print('inv set equals images:', set(inv)==imgs, 'extra', set(inv)-imgs, 'missing', imgs-set(inv))
