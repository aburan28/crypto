# check: x(P - psi P)^3 = -(X+4b)^3/(27 X^2), X = x^3, on y^2=x^3+b, psi(x,y)=(zeta x, y)   [pcc:unverified]
import random, sys
sys.path.insert(0,'.')
from q1_toy import EC, sqrt_mod, find_prime
p = find_prime(20); rng = random.Random(5)
zeta = next(pow(g,(p-1)//3,p) for g in range(2,p) if pow(g,(p-1)//3,p)!=1)
bad = 0; n = 0
for _ in range(300):
    b = rng.randrange(1,p); E = EC(p,0,b)
    x = rng.randrange(1,p); y = sqrt_mod((x**3+b)%p,p)
    if y is None: continue
    P=(x,y); Q=E.neg((zeta*x%p,y))      # -psi P
    S=E.add(P,Q); n+=1
    X=pow(x,3,p); lhs=pow(S[0],3,p); rhs=(-(X+4*b)**3*pow(27*X*X,-1,p))%p
    bad += lhs!=rhs
print("checked",n,"mismatches",bad)
