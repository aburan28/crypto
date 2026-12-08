p = 1000003
F = GF(p)
a = 0; b = 7
E = EllipticCurve(F, [a, b])
g2 = F(-4*a); g3 = F(-4*b)

# Polynomials in x,y as dict {(i,j): coeff}; y^2 = 4x^3 - g2 x - g3.
def pmul(A, B):
    C = {}
    for (i,j), c in A.items():
        for (k,l), d in B.items():
            C[(i+k,j+l)] = (C.get((i+k,j+l), F(0)) + c*d)
    return {k:v for k,v in C.items() if v}
def padd(A, B):
    C = dict(A)
    for k,v in B.items():
        C[k] = C.get(k, F(0)) + v
    return {k:v for k,v in C.items() if v}
def pscale(A, c):
    return {k:v*c for k,v in A.items() if v*c}

X = {(1,0): F(1)}; Y = {(0,1): F(1)}
ONE = {(0,0): F(1)}
# x' = 2y ; y' = (6x^2 - g2/2)/2 = 3x^2 - g2/4
XP = pscale(Y, F(2))
YP = padd(pscale(pmul(X,X), F(3)), {(0,0): -g2/F(4)})

def dz(A):
    # f_x * x' + f_y * y'
    fx = {(i-1,j): c*i for (i,j),c in A.items() if i>0}
    fy = {(i,j-1): c*j for (i,j),c in A.items() if j>0}
    return padd(pmul(fx, XP), pmul(fy, YP))

def ev(A, P):
    if P.is_zero(): return None
    x = F(P[0]); y = F(P[1])
    return sum(c * x**i * y**j for (i,j),c in A.items())

def jets(m):
    js = [ONE, X, pscale(Y, F(2))]
    while len(js) < m:
        js.append(dz(js[-1]))
    return js[:m]

for m in (3,4,5):
    js = jets(m)
    ok_zero = ok_non = 0
    for _ in range(20):
        Ps = [E.random_point() for _ in range(m-1)]
        S = E(0)
        for P in Ps: S += P
        Ps.append(-S)
        if any(P.is_zero() for P in Ps): continue
        rows = [[ev(j, P) for j in js] for P in Ps]
        if any(any(v is None for v in r) for r in rows): continue
        det = matrix(F, rows).det()
        ok_zero += (det == 0)
        ok_non += (det != 0)
    print(f"m={m} sum=O det=0: {ok_zero}/20 ; sum!=O det!=0: {ok_non}/20")
