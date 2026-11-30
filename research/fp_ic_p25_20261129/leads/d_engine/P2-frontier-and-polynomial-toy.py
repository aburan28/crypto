import random, sys
from fractions import Fraction as F
# ---- frontier table (exact rationals): m-sum one-sided join with residual stream
print("generic one-sided join: e(i)=i/(2i-1), beta=1/(2i-1), LA 2beta")
for i in range(2,8):
    b=F(1,2*i-1); print(i, "beta",b,"time e",F(i,2*i-1),"LA",2*b, float(F(i,2*i-1)))
# ---- toy: is the pair-spectrum vanishing polynomial structured?
p=1000003
random.seed(20261129)
def inv(a): return pow(a,p-2,p)
def sqrt(n):
    n%=p
    if n==0: return 0
    if pow(n,(p-1)//2,p)!=1: return None
    # p%4==3 ?
    assert p%4==3
    return pow(n,(p+1)//4,p)
a,b=-3%p,40
def add(P,Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        l=(3*x1*x1+a)*inv(2*y1)%p
    else: l=(y2-y1)*inv(x2-x1)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def polymul_lin(P,r):  # multiply by (z - r)
    out=[0]*(len(P)+1)
    for i,c in enumerate(P):
        out[i+1]=(out[i+1]+c)%p
        out[i]=(out[i]-c*r)%p
    return out
def bm(s):
    # Berlekamp-Massey over F_p, returns linear complexity
    C=[1];B=[1];L=0;m=1;bb=1
    for n in range(len(s)):
        d=s[n]
        for i in range(1,L+1): d=(d+C[i]*s[n-i])%p
        if d==0: m+=1; continue
        T=C[:]
        coef=d*inv(bb)%p
        C=C+[0]*(len(B)+m-len(C))
        for i,c in enumerate(B): C[i+m]=(C[i+m]-coef*c)%p
        if 2*L<=n: L=n+1-L;B=T;bb=d;m=1
        else: m+=1
    return L
def test(B):
    V=[]
    for x in range(1,B+1):
        y=sqrt(x**3+a*x+b)
        if y is not None: V.append((x,y))
    xs=set()
    for i in range(len(V)):
        for j in range(i+1,len(V)):
            s=add(V[i],V[j])
            if s: xs.add(s[0])
            s=add(V[i],(V[j][0],(-V[j][1])%p))
            if s: xs.add(s[0])
    xs=sorted(xs); D=len(xs)
    P=[1]
    for r in xs: P=polymul_lin(P,r)
    nz=sum(1 for c in P if c)
    L=bm(P)  # coefficient sequence
    # control: random set same size
    R=random.sample(range(p),D); Q=[1]
    for r in R: Q=polymul_lin(Q,r)
    Lc=bm(Q)
    # interval-structured control: x in [1,D]
    I=list(range(1,D+1)); W=[1]
    for r in I: W=polymul_lin(W,r)
    Li=bm(W)
    print(f"B={B} |V|={len(V)} D={D} nonzero={nz}/{D+1} BM(P)={L} BM(random set)={Lc} BM(interval set)={Li} D/2={D/2}")
for B in (30,45,60):
    test(B)
