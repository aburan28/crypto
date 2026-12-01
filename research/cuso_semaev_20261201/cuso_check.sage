# External-tool driver: cuso's asymptotic Coppersmith bound on Semaev S3 and S4.
# This is glue around the published library (github.com/keeganryan/cuso), not research code.
# Run with: sage cuso_check.sage [s3|s4]
import sys
from sage.all import PolynomialRing, QQ
from cuso.symbolic import SymbolicCoppersmithProblem, get_asymptotic_bounds

A, B, Z = 3, 5, 7  # generic short-Weierstrass coefficients and target

def s3_poly(x1, x2, u):
    return (x1 * x2 + u * (x1 + x2) - A) ** 2 - 4 * (x1 + x2 + u) * (x1 * x2 * u + B)

def run(which):
    if which == "s3":
        R = PolynomialRing(QQ, "x1,x2")
        x1, x2 = R.gens()
        poly = s3_poly(x1, x2, Z)
        verts = [R(1), x1**2, x2**2, x1**2 * x2**2]
        guess = [0.1, 0.1]
        mult = 1
    else:
        R = PolynomialRing(QQ, "x1,x2,x3,u")
        x1, x2, x3, u = R.gens()
        s4 = s3_poly(x1, x2, u).resultant(s3_poly(x3, R(Z), u), u)
        R3 = PolynomialRing(QQ, "x1,x2,x3")
        y1, y2, y3 = R3.gens()
        poly = R3(s4)
        verts = [R3(1), y1**4, y2**4, y3**4,
                 (y1*y2)**4, (y1*y3)**4, (y2*y3)**4, (y1*y2*y3)**4]
        guess = [0.05, 0.05, 0.05]
        mult = 1
    print("support monomials:", len(poly.monomials()), "total degree:", poly.total_degree())
    prob = SymbolicCoppersmithProblem([poly], [1] * len(R.gens()) if which == "s3" else [1, 1, 1], modulus_name="p")
    delta, tau, coprime = get_asymptotic_bounds(
        prob, guess, verts, precompute_multiplicity=mult, tshifts_to_include=[False] * len(guess)
    )
    print(which, "delta*:", delta, "tau:", tau, "coprime_cond:", coprime)

if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "s3")
