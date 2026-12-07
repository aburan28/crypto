# Emit "bits p a b r gx gy k" lines for prime-order curves.
import random
random.seed(int(20261202))
for bits in [20, 24, 26, 28]:
    p = next_prime(2**bits)
    while p % 4 != 3: p = next_prime(p)
    F = GF(p)
    while True:
        a = F.random_element(); b = F.random_element()
        if 4*a**3 + 27*b**2 == 0: continue
        E = EllipticCurve(F, [a, b]); r = int(E.order())
        if is_prime(r): break
    G = E.gens()[0]
    while G.order() != r: G = E.random_point()
    k = random.randrange(1, r-1)
    print(bits, int(p), int(a), int(b), r, int(G[0]), int(G[1]), k, flush=True)
