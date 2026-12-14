"""Exact scalar deductions for the joint region. Run with Python 3."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

h = F(1, 10000)
t = F("3.55") * h
r = 4*h*h
low = F("1.2")
high = F("1.3")
kmin, kmax = F(".42"), F(".52")

# Fixed share continuation
den = low - 25*t
assert (kmax + 7*F(".04")**2 + 500*t)/den < F(".60")
assert kmin > t*5*(100 + 5*F(".6"))
assert F("3.55")/F("3.6") + 8*r/(F(".26")*h) < 1
assert F(".21")*t*t/(2*high) > h*h
assert F(".24")*t*t/(2*low) + F(".6")*r < 16*h*h
assert F(".30")*low/den < F(".31")
assert F(".17") - 25*t*F(".31")/low > F(".16")
assert (3000*low + 25*F(".56"))/den < 3100

# Optimizing the share
assert 10 - 5200*3100*r > 9
assert 5200*F(".31") < 9*180 and 5200*8 < 9*4700
assert F(".13") < F(".16") - 3100*r*180
assert F(".31") + 3100*r*180 < F(".34")
assert 8 + 3100*r*4700 < 9
assert kmin - t*9 > high*F(".32")

# Comparison and curvature
assert 6760000*r < F(".271")
assert (800000+6760000*r)*2*r < F(".065")
assert 3200000*r < F(".129")
speed = F(".00030")
assert t*F(".34")/(kmin-9*t) < speed
assert F(".13") - 9*speed > F(".12")
assert F(".34") + 9*speed < F(".35")
assert 180 + 4700*speed < 182
assert speed + 2*r*182 < F(".35")
assert (1300+240)*F(".35") == 539
assert (kmin-t*539)/(kmax**2*F(".35")) > 2
assert (kmax+t*539)/(kmin**2*F(".12")) < 34
print("Continuation, comparison and curvature margins verified")
