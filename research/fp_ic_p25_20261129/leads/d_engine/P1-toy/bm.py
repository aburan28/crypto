import random, importlib.util, sys
spec = importlib.util.spec_from_file_location("toy", "toy.py")
src = open("toy.py").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "toy", "exec"), ns)
find_p, lucas_prod, S3_coeffs_x1 = ns["find_p"], ns["lucas_prod"], ns["S3_coeffs_x1"]

def bm(s, p):
    # Berlekamp-Massey over F_p: linear complexity
    C=[1]; Bp=[1]; L=0; m=1; b=1
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L+1):
            d = (d + C[i]*s[n-i]) % p
        if d == 0:
            m += 1
        elif 2*L <= n:
            T = C[:]
            coef = d*pow(b, -1, p) % p
            C += [0]*(len(Bp)+m-len(C))
            for i in range(len(Bp)): C[i+m] = (C[i+m]-coef*Bp[i]) % p
            L = n+1-L; Bp = T; b = d; m = 1
        else:
            coef = d*pow(b, -1, p) % p
            C += [0]*(len(Bp)+m-len(C))
            for i in range(len(Bp)): C[i+m] = (C[i+m]-coef*Bp[i]) % p
            m += 1
    return L

random.seed(1129)
for B in (256, 512, 1024):
    p = find_p(B, 600000)
    g=None
    fac=[q for q in (2,) ]
    for h in range(2,p):
        z=pow(h,(p-1)//B,p)
        if pow(z,B//2,p)!=1: g=z;break
    Ls=[]
    for trial in range(3):
        y=random.randrange(p)
        seq=[lucas_prod(B, pow(g,i,p), y, 3, 7, p) for i in range(B)]
        Ls.append(bm(seq,p))
    print("B",B,"p",p,"linear complexity of (G_y(g^i))_i, 3 trials:",Ls,"  random expectation ~",B//2)
