"""Sage worker for the split-domain backend of ic_semaev_msolve."""
import json
import sys
from sage.all import GF, PolynomialRing, prod
from candidates import solve_grid
from fixtures import decode, encode


def main():
    request = json.load(sys.stdin)
    domains = request["roots"]
    ring = PolynomialRing(GF(request["prime"]),
                          [f"x{i}" for i in range(1, len(domains) + 1)], order="lex")
    polynomial = decode(ring, request["terms"])
    domain_polynomials = [prod(x - value for value in roots)
                          for x, roots in zip(ring.gens(), domains, strict=True)]
    equations = [polynomial, *domain_polynomials]
    case = {"prime": request["prime"], "roots": domains,
            "generators": [encode(f) for f in equations]}
    basis, info = solve_grid("grid-shape", case, equations)
    print(json.dumps({"basis": [encode(f) for f in basis], "points": info["points"]}))


if __name__ == "__main__":
    main()
