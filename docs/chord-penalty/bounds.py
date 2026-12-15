"""Optional rational cross-check of scalar margins in README.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

h=F(1,10000)
a=h*h
assert 19+22000*h<22
assert 2*160*620*a<F(25,100)*F(8,1000)

# Penalty costs, radial prices and the two omission caps.
for R,T,x,y,b,m in [(16,18,1,38,300,5),(5,160,2,104,450,4)]:
    c=2*T*(1+80*R)*a
    assert c<F(x,1000) and 80*c+1600*R*a<F(y,1000)
    assert (b-y)*m>1300+x

# Energy radii and omission continuation.
assert F(262,100)*F(166,1000)/F(93,100)<F(69,100)**2
assert F(262,100)*F(26,100)/F(93,100)<F(86,100)**2
assert 520*4*h<F(26,100)
assert 5200*3100*4*a<1

# Comparison with every feasible competitor.
assert 625*(310+80*16)*a<F(2,100)
assert F(2,100)+F(4,10)*144*F(13,10**6)<F(3,100)
assert (21+40)*80**2<400000
assert 6760000*4*a<F(271,1000)
assert (800000+6760000*4*a)*8*a<F(65,1000)
assert 3200000*4*a<F(129,1000)
assert F(52,100)+7*F(3,100)**2+240*2*h<F(58,100)

# Signed displacements.
assert F(1,10)*F(72,100)**3/(F(19,10)*F(16,10))>F(1,100)
assert 5*F(8,10)**3/(F(16,10)*F(144,100))<F(12,10)
print('scalar checks passed')
