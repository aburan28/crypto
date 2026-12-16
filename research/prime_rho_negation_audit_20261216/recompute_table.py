"""Recompute the RESEARCH_PRIME_FAST_ECDLP.md section-2 table against its own
step counts, for both the undiscounted sqrt(pi n/4) and the negation-map
discounted sqrt(pi n/8) expectation.

Writes RESULTS/table_recompute.txt. No network, no build, pure arithmetic.

  python3 -I recompute_table.py
"""
import math

def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):   # deterministic < 3.3e24
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def largest_p(bits):
    """Doc policy: p = largest prime below 2^bits with p = 3 mod 4."""
    x = (1 << bits) - 1
    while True:
        if x % 4 == 3 and isprime(x): return x
        x -= 1

# "fast steps" column, verbatim from RESEARCH_PRIME_FAST_ECDLP.md lines 80-92.
STEPS = {16:192, 20:864, 24:5096, 28:1.23e4, 32:2.6e4, 36:4.6e5,
         40:9.4e5, 44:4.7e6, 48:2.5e7, 52:9.7e7, 56:2.6e8}

C4 = math.sqrt(math.pi/4)   # undiscounted
C8 = math.sqrt(math.pi/8)   # negation-map discounted
geo = lambda v: math.exp(sum(math.log(x) for x in v)/len(v))

def main():
    out = []
    out.append(f"sqrt(pi/4)={C4:.4f}  sqrt(pi/8)={C8:.4f}  ratio={C4/C8:.4f}\n")
    hdr = (f"{'bits':>4} {'p':>20} {'steps':>10} {'undisc':>11} {'disc':>11}"
           f" {'/undisc':>8} {'/disc':>7}")
    out.append(hdr); out.append('-'*len(hdr))
    r4s, r8s, bits_order = [], [], sorted(STEPS)
    for b in bits_order:
        p = largest_p(b); s = STEPS[b]
        u = C4*math.sqrt(p); d = C8*math.sqrt(p)
        r4, r8 = s/u, s/d
        r4s.append(r4); r8s.append(r8)
        out.append(f"{b:>4} {p:>20} {s:>10.3g} {u:>11.3g} {d:>11.3g}"
                   f" {r4:>8.3f} {r8:>7.3f}")
    out.append("")
    out.append(f"geo mean vs undiscounted: {geo(r4s):.4f}")
    out.append(f"geo mean vs discounted:   {geo(r8s):.4f}")
    out.append(f"rows above discounted:    {sum(1 for x in r8s if x>1)}/{len(r8s)}")
    out.append(f"rows above undiscounted:  {sum(1 for x in r4s if x>1)}/{len(r4s)}")
    out.append("")
    out.append("walk-dominated rows only (>=36 bits, per the doc's set-up caveat):")
    w = [b for b in bits_order if b >= 36]
    w4 = [r4s[bits_order.index(b)] for b in w]
    w8 = [r8s[bits_order.index(b)] for b in w]
    out.append(f"  geo mean vs undiscounted: {geo(w4):.4f}")
    out.append(f"  geo mean vs discounted:   {geo(w8):.4f}")
    text = '\n'.join(out) + '\n'
    print(text, end='')
    import os
    os.makedirs('RESULTS', exist_ok=True)
    with open('RESULTS/table_recompute.txt', 'w') as f:
        f.write(text)

main()
