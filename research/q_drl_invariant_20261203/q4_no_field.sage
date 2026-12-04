F3=GF(3); F27=GF(27,'a'); g=F27.gen()
lam=2*g^2+2; a=sqrt(lam); b=sqrt(1-lam); t=b/(1+a)
u4=F27(2)
Rr.<S1,W0,W1,E>=PolynomialRing(F27); K=Rr.fraction_field()
s1e=E*W1-E^2; s2e=E*W0-1
Sig2=(S1^2-(s1e^2-2*s2e+6+(s2e^2-2*s1e*E^2)/E^4))/2
Z4=u4^2+1/u4^2
w04=(1+(s2e+u4^2*s1e)+u4^2*E^2)/(E*u4)
w14=(s1e+u4^2+E^2+u4^2*s2e)/(E*u4)
Q4=4*(t^4+1)*(S1+Z4)-4*t^2*(Sig2+Z4*S1)+t^2*w14^2-4*(t^4+1)*w14+8*t^2*w04-32*t^2
num=K(Q4).numerator(); quartic=E^4-W1*E^3+S1*E^2-W0*E+1
res=num.resultant(quartic,E)
def comps(poly,gens,F):
    eqs=[F3(0)]*F.degree()
    for mono,coef in poly.dict().items():
        vec=coef.polynomial().list()+[0]*(F.degree()-len(coef.polynomial().list()))
        for k in range(F.degree()):
            m=F3(1)
            for gg,e in zip(gens,mono): m*=gg^e
            eqs[k]+=F3(vec[k])*m
    return eqs
T.<s1v,w0v,w1v>=PolynomialRing(F3)
eqi=comps(res,(s1v,w0v,w1v),F27)
I=T.ideal(eqi); gb=I.groebner_basis()
print('nofield inv dim',I.dimension(),'len',len(gb),'maxdeg',max(q.degree() for q in gb),'degs',sorted([q.degree() for q in gb]))
sols=[(p,q,r) for p in range(3) for q in range(3) for r in range(3) if all(e(s1v=p,w0v=q,w1v=r)==0 for e in eqi)]
print('sols',len(sols),sols)
