"""C20: x-only column model (Z/n coefficients) - does the negation image add rank?"""
import random, time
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
    return (x,pow(rr,(p+1)//4,p))
def neg(P): return None if P is None else (P[0],(-P[1])%p)

def add_row(piv, r, n):
    r = {c: v % n for c, v in r.items() if v % n}
    while r:
        c = min(r)
        if c not in piv:
            inv = pow(r[c], n-2, n)
            piv[c] = {k: (v*inv) % n for k, v in r.items()}
            return True
        q = piv[c]; f = r[c]
        for k, v in q.items():
            nv = (r.get(k, 0) - f*v) % n
            if nv: r[k] = nv
            elif k in r: del r[k]
        if c in r: del r[c]
    return False

def run(a, b, n, reps, orbit6, label, m, limit):
    z = next(pow(h,(p-1)//3,p) for h in range(2,50) if pow(h,(p-1)//3,p)!=1)
    assert pow(z,3,p)==1 and z!=1
    phi = lambda P: None if P is None else (z*P[0]%p, P[1])
    imgs = ([lambda P:P, phi, lambda P:phi(phi(P)), neg, lambda P:neg(phi(P)),
             lambda P:neg(phi(phi(P)))] if orbit6 else [lambda P:P, neg])

    pts = []; seen = set()
    for x in range(1, reps+1):
        Q = lift(x,a,b)
        if Q is None: continue
        for Q0 in ([Q] if Q[1]==0 else [Q, neg(Q)]):
            for g in imgs:
                W = g(Q0)
                if W not in seen: seen.add(W); pts.append(W)
    # x-only columns, one reference point per x (the one with the smaller y)
    ref = {}
    for P in pts:
        x = P[0]
        if x not in ref or P[1] < ref[x][1]: ref[x] = P
    cols = {x: i for i, x in enumerate(sorted(ref))}
    def coef(P):
        R = ref[P[0]]
        return 1 if P[1] == R[1] else -1

    table = {}
    for A in pts:
        for C in pts: table.setdefault(add(A,C,a), (A,C))
    print(f"[{label}] points {len(pts)} x-columns {len(cols)}", flush=True)

    rnd = random.Random(5)
    while True:
        Q = lift(rnd.randrange(2,p),a,b)
        if Q is not None: P = Q; break
    decs = []; tries = 0
    while len(decs) < limit and tries < 6*limit:
        tries += 1
        R = add(mul(rnd.randrange(1,n),P,a), mul(rnd.randrange(1,n),P,a), a)
        if m == 3:
            for A3 in pts:
                pr = table.get(add(R, neg(A3), a))
                if pr is not None: decs.append((pr[0],pr[1],A3)); break
        else:
            pr = table.get(R)
            if pr is not None: decs.append((pr[0],pr[1]))
    print(f"[{label}] decs {len(decs)} from {tries} tries", flush=True)

    def decompositions(t):
        return list(t)

    def to_full(mode):
        piv = {}; rk = 0
        if mode == "id": arm = [imgs[0]]
        elif mode == "neg2": arm = [imgs[0], imgs[-1]]
        elif mode == "phi3": arm = imgs[:3]
        else: arm = imgs
        for k, t in enumerate(decs):
            for g in arm:
                r = {}
                for A in t:
                    G = g(A)
                    r[cols[G[0]]] = r.get(cols[G[0]], 0) + coef(G)
                if add_row(piv, r, n): rk += 1
            if rk >= len(cols): return k+1
        return None
    out = {}
    for mode in (["id","neg2"] if not orbit6 else ["id","phi3","all6"]):
        out[mode] = to_full(mode)
    # sanity: row(-R) == -row(R) in this model
    if decs:
        t = decs[0]
        r1 = {}
        for A in t: r1[cols[A[0]]] = r1.get(cols[A[0]],0) + coef(A)
        r2 = {}
        for A in t:
            A2 = neg(A); r2[cols[A2[0]]] = r2.get(cols[A2[0]],0) + coef(A2)
        same = all((r1.get(c,0) + r2.get(c,0)) % n == 0 for c in set(r1)|set(r2))
        print(f"[{label}] negation row = -original row: {same}", flush=True)
    print(f"[{label}] x-only decs to full rank:", out, flush=True)
    print("RESULT", label, len(cols), out, flush=True)
    return out

t0=time.time()
run(-3, 1, 999979, 1001, False, "generic-m2-xonly", 2, 5000)
run(-3, 1, 999979, 1001, False, "generic-m3-xonly", 3, 6000)
print("elapsed", round(time.time()-t0,1), flush=True)
