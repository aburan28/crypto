"""Rational checks of the scalar deductions after the interval replay."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

h = F("0.0001")
mass = 4*h*h
# Center displacement and share correction.
assert 9*mass == F(".0036")*h
assert 900*8 == 9*800
loss = 3100*mass*800
assert F("2.15")-loss > F("2.05")
assert F(".26")-2*loss > F(".06")
assert 2*F(".20")*F("1.2") > F(".69")**2

# The dual slack, normalization and omission terms.
assert 2*620*h*h < F(".000013")
assert F(5, 1)/F(".008") * (310*h*h + h*h + 160*mass) < F(".02")
assert (8*5 + 2*30*F(1,40))/2 < 21
assert 21*2*h*h < F(".001")
penalty = 21*2*160**2*mass
assert penalty < F(".044")
assert 900**2 * 2 / F(6) == 270000
assert 270000*mass < F(".011")
assert 4*270000*mass**2 < F(".001")
assert F(".17")-F(".044")-F(".001") > F(".12")
assert 3-F(".044") > F("2.95")

# Convert the energy to coordinate bounds by weighted Cauchy.
def coefficient(diag, row):
    return (2*diag + 36*F(".000013")/F(".97")
            + (160*row)**2*mass/F(".12"))

assert coefficient(F(".24"), F("2.4")) < F(".53")
assert F("1.01")*F(".53") < F(".54")
assert 101*F("2.4")**2*h*h < F(".00001")
assert (F("1.301")+F(".011")*F(".00001"))/(1-F(".011")*F(".54")) < F("1.31")
assert coefficient(F(".165"), F("1.1")) < F(".341")
assert F(".341")*F("1.31") < (F(".67")-F("1.1")*h)**2
print("Center, dual slack, energy and separation margins verified")
