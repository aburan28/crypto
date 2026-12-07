F3=GF(3); F27=GF(27,'a'); g=F27.gen()
lam=2*g^2+2; a=sqrt(lam); b=sqrt(1-lam); t=b/(1+a)
E27=EllipticCurve(F27,[0,-(1+lam),0,lam,0])
def phi(P): return (a+1)/b*(P[0]-a)/(P[0]+a)
R0=list(E27.points())[1]; u4=phi(R0)
print('u4',u4)
R.<S1,W0,W1,E> = PolynomialRing(F27)
K=R.fraction_field()
s1=E*W1-E^2; s2=E*W0-1
Sig2=(S1^2-(s1^2-2*s2+6+(s2^2-2*s1*E^2)/E^4))/2
Z4=u4^2+1/u4^2
S14=S1+Z4
S24=Sig2+Z4*S1
w04=(1+(s2+u4^2*s1)+u4^2*E^2)/(E*u4)
w14=(s1+u4^2+E^2+u4^2*s2)/(E*u4)
Q4=4*(t^4+1)*S14-4*t^2*S24+t^2*w14^2-4*(t^4+1)*w14+8*t^2*w04-32*t^2
num=K(Q4).numerator()
quartic=E^4-W1*E^3+S1*E^2-W0*E+1
print('num deg E', num.degree(E), 'total', num.total_degree())
res=num.resultant(quartic,E)
print('res deg', res.degree(), 'terms', len(res.dict()))
# scalar restrict to F3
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
eqs=comps(res,(s1v,w0v,w1v),F27)
print('eq degrees',[e.degree() for e in eqs])
I=T.ideal(eqs)
gb=I.groebner_basis()
print('dim',I.dimension(),'gb len',len(gb),'degs',sorted([q.degree() for q in gb]))
