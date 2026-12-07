"""C11: orbit-identification speedup in a rho walk on Z_n, j=0 automorphism (order 3)."""
from sage.all import ZZ, set_random_seed, GF
import statistics

n = 999007
Fn = GF(n)
d = Fn(-3).sqrt()
lam = int((Fn(-1) + d) / 2)
assert (lam*lam + lam + 1) % n == 0

M64 = (1 << 64) - 1
from operator import xor
def mix(x):
    x = (int(x) + 0x9E3779B97F4A7C15) & M64
    x = (xor(x, x >> 30) * 0xBF58476D1CE4E5B9) & M64
    x = (xor(x, x >> 27) * 0x94D049BB133111EB) & M64
    return xor(x, x >> 31)

def canonical(y, orbit):
    if not orbit:
        return y
    return min(y, (lam*y) % n, (lam*lam*y) % n)

def steps_to_collision(orbit, K=32, seed=1):
    set_random_seed(seed)
    s = [int(ZZ.random_element(n)) for _ in range(K)]
    x = int(ZZ.random_element(n))
    seen = {}
    steps = 0
    while True:
        x = canonical((x + s[mix(x) % K]) % n, orbit)
        steps += 1
        if x in seen:
            return steps
        seen[x] = True

plain = [steps_to_collision(False, seed=s) for s in range(25)]
orb = [steps_to_collision(True, seed=s) for s in range(25)]
pm = float(sum(int(v) for v in plain))/len(plain)
om = float(sum(int(v) for v in orb))/len(orb)
print("n", n, "lambda", lam)
print("plain  mean steps", round(pm,1), "values", [int(v) for v in plain])
print("orbit  mean steps", round(om,1), "values", [int(v) for v in orb])
print("speedup (plain/orbit)", round(pm/om,3), " sqrt(3) =", round(3**0.5,3))
