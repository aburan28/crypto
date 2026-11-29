#!/usr/bin/env python3
"""Coordinate-only additive-difference S3 pair locator, toy E40/F131071."""
import sympy as sp
from m61_curve_controls import add as curve_add, inverse_chord_two, sqrt_mod
p=131071;a=-3;b=40;X=128
v=sp.symbols("v")
O=None
def add(P,Q):return curve_add(P,Q,p)
def sqrt(v):return sqrt_mod(v,p)
def f(x):return (x*x*x+a*x+b)%p
def s3(x,y,z):
 # Third Semaev summation polynomial for short Weierstrass E.
 return ((x-y)**2*z*z-2*((x+y)*(x*y+a)+2*b)*z+(x*y-a)**2-4*b*(x+y))%p
lift={x:sqrt(f(x)) for x in range(X)}
for d in (1,2,3,5,8,13,21):
 sample=next(x for x in range(X-d) if lift[x] is not None and lift[x+d] is not None)
 P=(sample,lift[sample]);Q=(sample+d,lift[sample+d]);R=add(P,Q)
 assert R is not O
 z=R[0]
 poly=sp.Poly((v-(v+d))**2*z*z-2*((2*v+d)*(v*(v+d)+a)+2*b)*z+(v*(v+d)-a)**2-4*b*(2*v+d),v,modulus=p)
 assert poly.degree()==4
 all_roots=set(int(x) for x in poly.ground_roots())
 roots=sorted(x for x in all_roots if 0<=x<X-d)
 assert roots==[x for x in range(X-d) if s3(x,x+d,z)==0]
 valid=[]
 x_only_false=[]
 for x in roots:
  if lift[x] is None or lift[x+d] is None:continue
  y1,y2=lift[x],lift[x+d]
  for s1 in (1,-1):
   for s2 in (1,-1):
    V=add((x,s1*y1%p),(x+d,s2*y2%p))
    if V==R:
     valid.append((x,s1,s2))
    elif V is not O and V[0]==z:
     x_only_false.append((x,s1,s2))
 assert (sample,1,1) in valid
 # The opposite signed planted pair has the same sum abscissa but is -R.
 assert (sample,-1,-1) in x_only_false
 assert all(s3(x,x+d,z)==0 for x,s1,s2 in valid)
 brute=[(x,s1,s2) for x in range(X-d) if lift[x] is not None and lift[x+d] is not None
        for s1 in (1,-1) for s2 in (1,-1)
        if add((x,s1*lift[x]%p),(x+d,s2*lift[x+d]%p))==R]
 assert valid==brute
 chord_witnesses,_=inverse_chord_two(R,p,X)
 chord_on_difference={pair for pair in chord_witnesses if pair[1][0]-pair[0][0]==d}
 recovered={tuple(sorted(((x,s1*lift[x]%p),(x+d,s2*lift[x+d]%p)))) for x,s1,s2 in valid}
 assert recovered==chord_on_difference
 print('difference',d,'target',R,'quartic_field_roots',len(all_roots),'quartic_interval_roots',len(roots),'point_witnesses',len(valid),'rejected_opposite_y',len(x_only_false),'inverse_chord_matches',len(chord_on_difference),'planted_x',sample)
