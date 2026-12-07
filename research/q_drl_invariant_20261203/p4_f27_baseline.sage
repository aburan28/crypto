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
R=list(E.points())[1]; u4=phi(R)
s1=v1^2+v2^2+v3^2+u4^2
s2=v1^2*v2^2+v1^2*v3^2+v2^2*v3^2+u4^2*(v1^2+v2^2+v3^2)
s3=v1^2*v2^2*v3^2+u4^2*(v1^2*v2^2+v1^2*v3^2+v2^2*v3^2)
e4=v1*v2*v3*u4
P4=t^2*(s1^2-2*s1*s3-4*s2*e4^2+8*s2*e4-4*s2+s3^2+8*e4^3-16*e4^2+8*e4)+4*(t^4+1)*(s1*e4^2-s1*e4-s3*e4+s3)
eqs=comps(P4,(v1,v2,v3),F27)
I=S.ideal(eqs); gb=I.groebner_basis()
print('u4',u4,'dim',I.dimension(),'gb len',len(gb))
print('gb degrees',sorted([q.degree() for q in gb]))
print('max deg',max(q.degree() for q in gb))
