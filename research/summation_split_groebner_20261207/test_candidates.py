"""Check split-domain bases against independent Singular computations."""
from itertools import product
from sage.all import GF, PolynomialRing, prod
from candidates import solve_grid
from fixtures import encode


def check(prime, domains, polynomial):
    ring = polynomial.parent()
    equations = [polynomial] + [prod(x - a for a in roots)
                                 for x, roots in zip(ring.gens(), domains)]
    case = {"prime": prime, "roots": domains,
            "generators": [encode(f) for f in equations]}
    expected = set(ring.ideal(equations).groebner_basis("libsingular:std"))
    for method in ("grid-tensor", "grid-shape", "grid-broadcast"):
        actual, info = solve_grid(method, case, equations)
        assert set(actual) == expected, (method, polynomial, domains)
        assert info["points"] == sum(not polynomial(*point) for point in product(*domains))


def main():
    for prime in (7, 101):
        ring = PolynomialRing(GF(prime), ["x", "y", "z"], order="lex")
        x, y, z = ring.gens()
        domains = [[0, 1, 2], [0, 1, 2], [0, 1]]
        for polynomial in (ring(0), ring(1), x - y, x*y + z - 1,
                           (x-y)**2*z*z - 2*((x+y)*(x*y+2)+6)*z
                           +(x*y-2)**2-12*(x+y)):
            check(prime, domains, polynomial)
    print("30 exact basis and exhaustive point-count comparisons passed")


if __name__ == "__main__":
    main()
