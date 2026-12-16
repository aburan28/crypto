"""Independent rational verification using breadth-first subdivision."""
from fractions import Fraction as F
from math import isqrt

U = F(4096,1000000)
u = F(64,1000)
def up(x):
    # Different precision and rounding from the GMP checker.
    return F(isqrt(x.numerator * 10**18 // x.denominator)+1,10**9)

def reject(box,n):
    l,h,v,w=box
    m=1-U-h
    s=1-2*l*v
    if s<=0:
        return True
    t=h*w+U/2
    x=max(0,m-h*w-U)**2/(m*m*s)
    y=max(0,1-w-up(2*min(U,U*U/l)))**2/s
    z=max(F(0),v-up(w*min(U,U*U/(2*l))))/(F(399,400)-l)
    d=m*x+l*y+(1-U)*z+n-2
    f=g=0
    charge=(2 if n==2 else 22)*u
    for _ in range(10):
        if f+x+z>2 or g+y+z>2:
            return True
        c=2-40*x/(40-5*x*x-5*z*z-f*f)-40*y/(40-5*y*y-5*z*z-g*g)
        if c<0:
            return True
        # Slightly weaker cubic correction, independent of the GMP cut.
        c=c*(1-c*c/260)
        hi=min(n,up(n*(c*s+2*t*(2-z))))
        lo=max(F(0),d-charge)
        if hi<lo:
            return True
        needed=max(0,n-hi-charge)
        f=max(f,(needed-h*(2-y-z))/(F(399,400)-l))
        g=max(g,(needed-(F(399,400)-l)*(2-x-z))/h)
        used=max(0,(lo*lo/n-max(0,s-t)*c)/t)
        left=(8 if n==2 else 10)-needed/(F(399,400)-l)-used
        if left<0:
            return True
        coeff=(F(63,1000)*(2-lo)+F(1,25) if n==2 else F(69,5)*(3-lo)+F(16,5))
        charge=min(charge,up(U*coeff*left))
    return d>hi+charge

# Use thirds at the root, then alternate axes rather than comparing widths.
cuts=[F(1,2000),F(1,6),F(1,3),F(399,800)]
for n in [2,3]:
    todo=[(a,b,F(0),F(1)) for a,b in zip(cuts,cuts[1:])]
    count=0
    for depth in range(50):
        nxt=[]
        for box in todo:
            if reject(box,n):
                count+=1
                continue
            a,b,c,d=box
            if depth%2:
                k=(a+b)/2
                nxt.extend([(a,k,c,d),(k,b,c,d)])
            else:
                k=(c+d)/2
                nxt.extend([(a,b,c,k),(a,b,k,d)])
        todo=nxt
        if not todo:
            break
    if todo:
        raise RuntimeError(todo[0])
    print(n,"classes:",count,"independent Fraction boxes passed")
