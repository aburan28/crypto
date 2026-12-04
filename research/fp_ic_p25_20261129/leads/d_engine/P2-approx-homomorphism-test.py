import random, math
p=100003; a,b=-3%p,40
random.seed(20261129)
def inv(x): return pow(x,p-2,p)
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
# find a point
while True:
    x=random.randrange(p); n=(x**3+a*x+b)%p
    if pow(n,(p-1)//2,p)==1:
        y=pow(n,(p+1)//4,p); G=(x,y); break
tab=[None]; P=None
while True:
    P=add(P,G)
    if P is None: break
    tab.append(P)
n=len(tab)   # order of G
print("p",p,"order of G",n)
X=[None]+[t[0] for t in tab[1:]]
def chi(h,M,samples=300000,kind="coord"):
    cnt=[0]*M
    for _ in range(samples):
        s=random.randrange(1,n); t=random.randrange(1,n)
        if (s+t)%n==0: continue
        u=(s+t)%n
        if kind=="coord": hs,ht,hu=h(X[s]),h(X[t]),h(X[u])
        else: hs,ht,hu=h(s),h(t),h(u)
        cnt[(hu-hs-ht)%M]+=1
    N=sum(cnt); e=N/M
    c2=sum((c-e)**2/e for c in cnt)
    z=(c2-(M-1))/math.sqrt(2*(M-1))
    return c2,z,max(cnt)/N
print("positive control: h(P)=floor(M*dlog/n)  (needs dlog)")
for M in (2,4,16):
    print(M, chi(lambda t,M=M:(M*t)//n,M,kind="dlog"))
print("coordinate hashes h(x)=floor(M*(c*x mod p)/p), z = chi2 standardized (|z|<4 consistent with uniform)")
worst=0
for M in (2,4,16,64):
    zs=[]
    for c in [1]+[random.randrange(2,p) for _ in range(7)]:
        c2,z,mx=chi(lambda x,c=c,M=M:(M*((c*x)%p))//p,M)
        zs.append(round(z,2))
    print("M",M,"z over 8 multipliers",zs)
