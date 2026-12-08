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
def std_sys(u4):
    s1=v1^2+v2^2+v3^2+u4^2
    s2=v1^2*v2^2+v1^2*v3^2+v2^2*v3^2+u4^2*(v1^2+v2^2+v3^2)
    s3=v1^2*v2^2*v3^2+u4^2*(v1^2*v2^2+v1^2*v3^2+v2^2*v3^2)
    e4=v1*v2*v3*u4
    return t^2*(s1^2-2*s1*s3-4*s2*e4^2+8*s2*e4-4*s2+s3^2+8*e4^3-16*e4^2+8*e4)+4*(t**4+1)*(s1*e4^2-s1*e4-s3*e4+s3)
FIELD=[v1^3-v1, v2^3-v2, v3^3-v3]
for tag,u4 in [('random',2*a^2+1),('constructed',F27(2))]:
    eqs=comps(std_sys(u4),(v1,v2,v3),F27)
    I=S.ideal(eqs+FIELD)
    gb=I.groebner_basis()
    print('std',tag,'dim',I.dimension(),'len',len(gb),'maxdeg',max(q.degree() for q in gb),'degs',sorted([q.degree() for q in gb]))
    Rr.<S1,W0,W1,E> = PolynomialRing(F27); K=Rr.fraction_field()
    s1=E*W1-E^2; s2=E*W0-1
    Sig2=(S1^2-(s1^2-2*s2+6+(s2^2-2*s1*E^2)/E^4))/2
    Z4=u4^2+1/u4^2
    w04=(1+(s2+u4^2*s1)+u4^2*E^2)/(E*u4)
    w14=(s1+u4^2+E^2+u4^2*s2)/(E*u4)
    Q4=4*(t^4+1)*(S1+Z4)-4*t^2*(Sig2+Z4*S1)+t^2*w14^2-4*(t^4+1)*w14+8*t^2*w04-32*t^2
    num=K(Q4).numerator(); quartic=E^4-W1*E^3+S1*E^2-W0*E+1
    res=num.resultant(quartic,E)
    T.<s1v,w0v,w1v>=PolynomialRing(F3)
    eqi=comps(res,(s1v,w0v,w1v),F27)
    FIELD2=[s1v^3-s1v, w0v^3-w0v, w1v^3-w1v]
    Ii=T.ideal(eqi+FIELD2)
    gbi=Ii.groebner_basis()
    print('inv',tag,'dim',Ii.dimension(),'len',len(gbi),'maxdeg',max(q.degree() for q in gbi),'degs',sorted([q.degree() for q in gbi]))
