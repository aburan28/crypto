"""Check the existing Semaev runner's split-domain backend end to end."""
import sys
from pathlib import Path

from sage.all import GF, PolynomialRing

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import ic_semaev_msolve as experiment
from fixtures import decode


def main():
    result = experiment.run(4, backend="split-grid", timeout=30, force_xq=0)
    assert result["rc"] == 0, result
    roots = sorted({x for x, _ in experiment.curve_affine()})[:4]
    assert result["point_count"] == experiment.xspace_count(roots, 0)
    ring = PolynomialRing(GF(experiment.P), ["x1", "x2", "x3"], order="lex")
    terms = experiment.s4(experiment.var(0), experiment.var(1), experiment.var(2),
                          experiment.const(0))
    polynomial = decode(ring, [[list(e), c] for e, c in terms.items()])
    domain = [ring(experiment.render(experiment.membership(roots, i))) for i in range(3)]
    expected = set(ring.ideal([polynomial, *domain]).groebner_basis("libsingular:std"))
    assert {decode(ring, f) for f in result["basis"]} == expected
    print("Semaev runner agrees with Singular and exhaustive grid enumeration")


if __name__ == "__main__":
    main()
