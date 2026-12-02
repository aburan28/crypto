#!/usr/bin/env python3
"""Exact lift-valid additive-difference support for selected interval x base."""
from m61_curve_controls import sqrt_mod
p=(1<<61)-1;r=329406144237565159;X=3500
valid=[]
for x in range(X):
 f=(x*x*x-3*x+40)%p
 valid.append(sqrt_mod(f,p) is not None)
B=sum(valid)
counts=[sum(valid[x] and valid[x+d] for x in range(X-d)) for d in range(1,X)]
print('X',X,'B',B,'unordered_pairs',sum(counts),'difference_count_min',min(counts),'difference_count_max',max(counts))
print('selected_d_counts',[(d,counts[d-1]) for d in [1,2,3,5,8,13,21]])
for D in [1,8,16,64,128,512,1764,3499]:
 pairs=sum(counts[:D]);signed=4*pairs
 print('D',D,'pair_support',pairs,'signed_pair_points',signed,'ordered_three_pair_fixed_target_uniform_mean',format(signed**3/r,'.9g'))
