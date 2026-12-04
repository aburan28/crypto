import itertools
p=2**31-1; F=GF(p); K.<w>=GF(p**6)
E=EllipticCurve(F,[0,1,0,2,1]); T=E(0,1)
s3=F(-3).sqrt(); om=(-1+s3)/2
def basis(P):
    x,y=P[0],P[1]; return vector(F,[F(1),1/x,y/x])
pts=[]
while len(pts)<3:
    P=E.random_point()
    if P.is_zero() or P[0]==0 or (P+T)[0]==0: continue
    pts.append(P)
B=Matrix(F,[basis(P) for P in pts]); N=Matrix(F,3,3)
for k,f in enumerate([lambda P:F(1),lambda P:1/P[0],lambda P:P[1]/P[0]]):
    col=B.solve_right(vector(F,[f(P+T) for P in pts]))
    for j in range(3): N[j,k]=col[j]
v=(N-om*Matrix.identity(F,3)).right_kernel().basis()[0]; v=v/v[2]
vK=[K(t) for t in v]
EK=EllipticCurve(K,[0,1,0,2*K(1),K(1)**2])
Rx.<x>=PolynomialRing(K)
def preimages(A):
    A=K(A); a_lin=(A-vK[0])/vK[2]; b_lin=-vK[1]/vK[2]
    cub=(a_lin*x+b_lin)**2-(x**3+x**2+2*K(1)*x+K(1)**2)
    rr=cub.roots()
    return [EK(r,a_lin*r+b_lin) for r,m in rr] if len(rr)==3 else None
def phiK(P):
    if P.is_zero(): return None
    x,y=P[0],P[1]
    if x==0: return None
    return (vK[0]*x+vK[1]+vK[2]*y)/x
X1,X2,a3,a4=F(2),F(3),F(5),F(7)
pre=[preimages(X1),preimages(X2),preimages(a3),preimages(a4)]
print("all fibres 3:", all(q is not None and len(q)==3 for q in pre))
vals=[]
for tup in itertools.product(*pre):
    S=EK(0)
    for P in tup: S=S+P
    vals.append(phiK(-S))
print("distinct values among 81:", len(set(vals)), " none-infinite:", None not in vals)
# also at a random point
pre=[preimages(F.random_element()) for _ in range(4)]
print("random fibres 3:", all(q is not None and len(q)==3 for q in pre))
