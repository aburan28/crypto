#!/usr/bin/env python3
"""Independent closure-solution count for the [2,1] chain, by resultant.

The Macaulay routine converges to the number of solutions over the algebraic
closure with multiplicity, while the driver's enumerator scans the auxiliary
over F_p only, so it can undercount.  This script shares no code with either:
it writes each link as a quadratic in the auxiliary and counts the summand
triples whose two quadratics have a common root, by the resultant of two
quadratics.  Reimplementing S_3 from its closed form is the point: the count
is an independent certificate of what the profile's limit can be.

    python3 closure_count.py --p 1009 --a 3 --b 5 --fb 441,289,732 --target 732

Every number it prints is [pcc:unverified].
"""
import argparse

def s3_in_u(A, B, a, b, p):
    """S_3(A, B, U) = a2 U^2 + a1 U + a0 (symmetric, so any pair may be fixed)."""
    return ((A - B) ** 2 % p,
            (-2 * ((A + B) * (A * B + a) + 2 * b)) % p,
            ((A * B - a) ** 2 - 4 * b * (A + B)) % p)

def resultant_quadratics(q, r, p):
    (a2, a1, a0), (b2, b1, b0) = q, r
    return ((a2 * b0 - b2 * a0) ** 2 - (a2 * b1 - b2 * a1) * (a1 * b0 - b1 * a0)) % p

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=1009)
    ap.add_argument("--a", type=int, default=3)
    ap.add_argument("--b", type=int, default=5)
    ap.add_argument("--fb", required=True)
    ap.add_argument("--target", type=int, required=True)
    g = ap.parse_args()
    fb = [int(x) for x in g.fb.split(",")]
    hits = [(x1, x2, x3) for x1 in fb for x2 in fb for x3 in fb
            if resultant_quadratics(s3_in_u(x1, x2, g.a, g.b, g.p),
                                    s3_in_u(x3, g.target, g.a, g.b, g.p), g.p) == 0]
    print(f"p={g.p} a={g.a} b={g.b} fb={fb} target={g.target}")
    print(f"summand triples with a common auxiliary over the closure: {len(hits)} of {len(fb) ** 3}")
    print("a solution point count over the closure is at least this and at most twice it")
    for t in hits:
        print("   ", t)

if __name__ == "__main__":
    main()
