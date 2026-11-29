"""Coordinate-only inverse of elliptic doubling via a quartic Frobenius gcd."""
from m61_orbit_gap_locator import ec
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_gcd, gf_pow_mod, gf_sub


def half_coordinate(q):
    """Input only Q coordinates; return unique [1/2]Q in odd-order E(Fp)."""
    if q is None:
        return None, 0, 0
    p = ec.P; xq = q[0]
    # Numerator of x([2]P)-x(Q): X^4−4xQ X^3+6X^2+(12xQ−320)X+9−160xQ.
    quartic = [1, (-4*xq) % p, 6, (12*xq-320) % p, (9-160*xq) % p]
    frobenius = gf_pow_mod([1, 0], p, quartic, p, ZZ)
    common = gf_gcd(quartic, gf_sub(frobenius, [1, 0], p, ZZ), p, ZZ)
    assert len(common) == 2, (q, common)
    xhalf = -common[1] * pow(common[0], -1, p) % p
    point = ec.lift(xhalf)
    assert point is not None
    curve = ec.Curve()
    for candidate in (point, ec.neg(point)):
        if curve.add(candidate, candidate) == q:
            return candidate, curve.adds, len(common)-1
    raise AssertionError("quartic root did not produce a half")


def main():
    curve = ec.Curve()
    g = curve.mul(ec.lift(3), ec.COFACTOR)
    assert g is not None and curve.mul(g, ec.R) is None
    inv2 = (ec.R+1)//2
    total_verify_adds = calls = 0
    for d in (1,17,257,2026,3540):
        current = curve.mul(g, d)
        first_x = None
        for i in range(8):
            half, adds, gcd_degree = half_coordinate(current)
            assert gcd_degree == 1
            assert half == curve.mul(current, inv2)
            if first_x is None: first_x = half[0]
            calls += 1; total_verify_adds += adds
            current = half
        print(f"target_scalar_fixture={d} first_half_x={first_x} eight_coordinate_halves_verified=True")
    print(f"coordinate_halvings={calls} quartic_frobenius_gcd_calls={calls} "
          f"curve_doubling_verification_adds={total_verify_adds}")


if __name__ == "__main__": main()
