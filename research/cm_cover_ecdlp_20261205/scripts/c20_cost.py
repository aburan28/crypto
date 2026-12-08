"""C20b: cost to full rank over Z/n, counting DECOMPOSITION ATTEMPTS.

A: x-only base (one point per x, standard columns), 1 row per decomposition
B: doubled base (both signs as columns), 2 rows per decomposition (negation image)
C: doubled base, 1 row per decomposition (control)
"""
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

def run(a, b, n, reps, label, m):
    pts = []; 
    for x in range(1, reps+1):
        Q = lift(x,a,b)
        if Q is None: continue
        pts.extend([Q] if Q[1]==0 else [Q, neg(Q)])
    xonly = []
    seen = set()
    for P in pts:
        if P[0] not in seen: seen.add(P[0]); xonly.append(P)
    table = {}
    for A in pts:
        for C in pts: table.setdefault(add(A,C,a), (A,C))
    rnd = random.Random(9)
    while True:
        Q = lift(rnd.randrange(2,p),a,b)
        if Q is not None: P = Q; break

    def cost(cols_of, arms, limit):
        piv = {}; rk = 0; tries = 0
        while tries < limit:
            tries += 1
            R = add(mul(rnd.randrange(1,n),P,a), mul(rnd.randrange(1,n),P,a), a)
            pr = None
            if m == 3:
                for A3 in pts:
                    pr = table.get(add(R, neg(A3), a))
                    if pr is not None: pr = (pr[0], pr[1], A3); break
            else:
                q = table.get(R)
                pr = q
            if pr is None: continue
            for arm in arms:
                r = {}
                for A in arm(pr):
                    c = cols_of(A); r[c] = r.get(c,0) + 1
                if add_row(piv, r, n): rk += 1
            if rk >= len(set(cols_of(P) for P in pts) if cols_of is None else cols_of_ids): pass
            if rk >= ncols: return tries
        return None

    # A: x-only columns, one row
    xcols = {P[0]: i for i, P in enumerate(xonly)}
    ncols_a = len(xcols)
    # B/C: point columns
    pcols = {P: i for i, P in enumerate(pts)}
    ncols_b = len(pts)

    def go_A(limit):
        piv={}; rk=0; tries=0
        while tries < limit:
            tries += 1
            R = add(mul(rnd.randrange(1,n),P,a), mul(rnd.randrange(1,n),P,a), a)
            if m == 3:
                pr = None
                for A3 in pts:
                    q = table.get(add(R, neg(A3), a))
                    if q is not None: pr = (q[0],q[1],A3); break
            else:
                pr = table.get(R)
            if pr is None: continue
            r = {}
            for A in pr: r[xcols[A[0]]] = r.get(xcols[A[0]],0) + 1
            if add_row(piv, r, n): rk += 1
            if rk >= ncols_a: return tries
        return None

    def go_B(limit, rows_per_dec):
        piv={}; rk=0; tries=0
        while tries < limit:
            tries += 1
            R = add(mul(rnd.randrange(1,n),P,a), mul(rnd.randrange(1,n),P,a), a)
            if m == 3:
                pr = None
                for A3 in pts:
                    q = table.get(add(R, neg(A3), a))
                    if q is not None: pr = (q[0],q[1],A3); break
            else:
                pr = table.get(R)
            if pr is None: continue
            arms = [pr, tuple(neg(A) for A in pr)] if rows_per_dec == 2 else [pr]
            for t in arms:
                r = {}
                for A in t: r[pcols[A]] = r.get(pcols[A],0) + 1
                if add_row(piv, r, n): rk += 1
            if rk >= ncols_b: return tries
        return None

    print(f"[{label}] m={m} points {len(pts)} x-cols {ncols_a}", flush=True)
    print(f"[{label}] A x-only 1 row : tries {go_A(40000)}", flush=True)
    print(f"[{label}] C double base 1 row : tries {go_B(40000,1)}", flush=True)
    print(f"[{label}] B double base 2 rows: tries {go_B(40000,2)}", flush=True)

t0=time.time()
run(-3, 1, 999979, 1001, "generic", 2)
run(-3, 1, 999979, 1001, "generic", 3)
print("elapsed", round(time.time()-t0,1), flush=True)
