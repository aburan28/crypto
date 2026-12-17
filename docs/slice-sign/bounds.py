"""Exact margins for the fixed-mass switch. Only the standard library is needed."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

h = F(1, 10000)
assert F(".13") * F("3.55") * h > 9 * 4 * h**2
assert F(".42") / F("1.3") > F(".32")
assert F(".52") / F("1.2") < F(".434")
lower, upper = F("4.5"), F(13)
lo = F(".1") / upper
hi = F(5) / lower
assert lo / (F("1.9") + F(".434") * lo) > F(".004")
assert hi / (F("1.6") + F(".32") * hi) < F(".57")
assert F("1.6") * F(".8")**2 > 1
assert F("3.2") - upper * hi * F(".8") * h > F("3.19")
assert 6 * 2 + 2 * upper * hi < 41
assert F(".434") * 41 - 2 * lower * F("3.19") < 0
print("Tie interval and strict crossing margins verified")
