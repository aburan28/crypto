"""C19 small-prime control: m=3 at p=1000003, generic (negation) vs j=0 (orbit)."""
import random, time
from operator import xor
p = 1000003
def add(P,Q,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        lam=(3*x1*x1+a)*pow(2*y1,p-2,p)%p
    else: lam=(y2-y1)*pow(x2-x1,p-2,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,a):
    R=None
    while k:
        if k&1: R=add(R,P,a)
        P=add(P,P,a); k>>=1
    return R
def lift(x,a,b):
    rr=(x*x*x+a*x+b)%p
    if rr==0: return (x,0)
    if pow(rr,(p-1)//2,p)!=1: return None
    y=pow(rr,(p+1)//4,p); return (x,min(y,p-y))
def neg(P): return None if P is None else (P[0],(-P[1])%p)
def rank_add(piv,m):
    while m:
        b=m.bit_length()-1; q=piv.get(b)
        if q is None: piv[b]=m; return True
        m^=q
    return False
def to_full(decs,cols,imgs,ncols):
    piv={}; rk=0
    for k,t in enumerate(decs):
        for im in imgs:
            m=0
            for A in t: m|=1<<cols[im(A)]
            if rank_add(piv,m): rk+=1
        if rk>=ncols: return k+1
    return None
def run(a,b,reps,orbit6,label,limit):
    z=next(pow(h,(p-1)//3,p) for h in range(2,50) if pow(h,(p-1)//3,p)!=1)
    phi=lambda P: None if P is None else (z*P[0]%p,P[1])
    imgs=([lambda P:P,phi,lambda P:phi(phi(P)),neg,lambda P:neg(phi(P)),lambda P:neg(phi(phi(P)))]
          if orbit6 else [lambda P:P,neg])
    base=[];seen=set()
    for x in range(1,reps+1):
        Q=lift(x,a,b)
        if Q is None: continue
        for Q0 in ([Q] if Q[1]==0 else [Q,neg(Q)]):
            for g in imgs:
                W=g(Q0)
                if W not in seen: seen.add(W); base.append(W)
    cols={A:i for i,A in enumerate(base)}
    t0=time.time(); table={}
    for A in base:
        for C in base: table.setdefault(add(A,C,a),(A,C))
    print(f"[{label}] base {len(base)} table {len(table)} build {time.time()-t0:.1f}s",flush=True)
    rnd=random.Random(7)
    while True:
        Q=lift(rnd.randrange(2,p),a,b)
        if Q is not None: P=Q; break
    decs=[];tries=0
    while len(decs)<limit and tries<4*limit:
        tries+=1
        R=add(mul(rnd.randrange(1,p-1),P,a),mul(rnd.randrange(1,p-1),P,a),a)
        for A3 in base:
            pr=table.get(add(R,neg(A3),a))
            if pr is not None: decs.append((pr[0],pr[1],A3)); break
    d1=to_full(decs,cols,[imgs[0]],len(base)); dk=to_full(decs,cols,imgs,len(base))
    print(f"[{label}] decs {len(decs)}/{tries} tries; full rank 1row={d1} {len(imgs)}rows={dk}"
          f" gain={None if not(d1 and dk) else round(d1/dk,2)}",flush=True)
run(-3,1,1001,False,"generic-m3",6000)
run(0,5,331,True,"j0-m3",6000)
