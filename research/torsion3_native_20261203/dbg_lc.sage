import itertools
p=2147483629; F=GF(p)
R.<X>=PolynomialRing(F)
S.<u,v>=PolynomialRing(F)
# P3 in invariants at p (support from README); coefficients from earlier run at p=1009 not valid here.
# Recompute P3 at this prime by collocation (F_p only).
a0=F(1); s=F(3).sqrt(); i=F(-1).sqrt()
EF=EllipticCurve(F,[0,1,0,2*a0,a0**2])
def phiF(P):
    x,y=F(P[0]),F(P[1]); return (s*y+i*(x+3*a0))/(-s*y+i*(x+3*a0))
def rndF():
    while True:
        P=EF.random_point()
        if not P.is_zero() and P[1]!=0: return P
def sample3F():
    while True:
        P1=rndF(); P2=rndF(); P3p=-(P1+P2)
        if P3p.is_zero() or P3p[1]==0: continue
        a=(phiF(P1),phiF(P2),phiF(P3p))
        if 0 in a: continue
        return a
def invs3(a1,a2,a3):
    c=[a1**3,a2**3,a3**3]
    return sum(c), c[0]*c[1]+c[0]*c[2]+c[1]*c[2], a1*a2*a3
mons=[(al,be,ga) for al in range(0,8) for be in range(0,5) for ga in range(0,8) if 3*al+6*be+3*ga<=18]
rows=[]
while len(rows)<100:
    a1,a2,a3=sample3F(); s1,s2,e3=invs3(a1,a2,a3)
    rows.append([s1**al*s2**be*e3**ga for (al,be,ga) in mons])
M=Matrix(F,rows); vv=M.right_kernel().basis()[0]
P3c={m:F(vv[k]) for k,m in enumerate(mons) if vv[k]!=0}
print("terms",len(P3c))
def P3X(a1,a2):
    return sum(c*(a1**3+a2**3+X**3)**al*((a1*a2)**3+(a1**3+a2**3)*X**3)**be*(a1*a2*X)**ga
               for (al,be,ga),c in P3c.items())
# leading coefficient in X
for _ in range(3):
    a1,a2=F.random_element(),F.random_element()
    f=P3X(a1,a2); lc=f[9]
    print("a=(%d,%d) lc(X^9)=%d  is 1? %s"%(a1,a2,lc,lc==1))
# symbolic lc in u=a1^3, v=a2^3: contributions
# print the coefficient polynomial by evaluating on a grid and interpolating in (u,v)
pts=[(F(k),F(l)) for k in range(4) for l in range(4)]
vals=[]
for uu,vv2 in pts:
    a1=uu; a2=vv2
    vals.append(P3X(a1,a2)[9])
Luv=S.lagrange_polynomial(pts) if False else None
# bivariate interpolation via Vandermonde
import itertools as it
V=Matrix(F,[[pts[j][0]**k*pts[j][1]**l for j in range(16)] for k in range(4) for l in range(4)])
coef=V.solve_right(vector(F,vals))
print("lc as poly in (u,v), coeffs (k,l):", [( (k,l), coef[4*k+l]) for k in range(4) for l in range(4) if coef[4*k+l]!=0])
