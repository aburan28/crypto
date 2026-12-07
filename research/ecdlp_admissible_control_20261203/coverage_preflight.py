#!/usr/bin/env python3
"""Exact finite preflight; not a runtime model or subexponential claim."""
import hashlib,itertools,json,math,subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path
ROOT=Path(subprocess.check_output(['git','rev-parse','--show-toplevel'],text=True).strip())
SOURCE=ROOT/'research/isogeny_torsion_fibers_20261012/paired_round/curves.json'
curve=json.loads(SOURCE.read_text())['pairs'][1]['source']
p,a,b,N=curve['p'],curve['a'],curve['b'],curve['group_order']
P=tuple(curve['generator']);n=2;m=n+1;s=8
prime=lambda q:q>=2 and all(q%d for d in range(2,math.isqrt(q)+1))
assert prime(p) and prime(N)
assert (4*a**3+27*b*b)%p
B=next(k for k in range(1,p+1) if p<=k**m)
assert (B-1)**m<p<=B**m and 16*B<=N

def valid(Q):return Q is None or (0<=Q[0]<p and 0<=Q[1]<p and (Q[1]**2-Q[0]**3-a*Q[0]-b)%p==0)
def add(Q,R):
 if Q is None:return R
 if R is None:return Q
 x,y=Q;u,v=R
 if x==u and (y+v)%p==0:return None
 num,den=(3*x*x+a,2*y) if Q==R else (v-y,u-x)
 lam=num*pow(den%p,-1,p)%p
 z=(lam*lam-x-u)%p
 return z,(lam*(x-z)-y)%p
points=[None]+[(x,y) for x in range(p) for y in range(p) if valid((x,y))]
assert len(points)==N and valid(P)
# Validation-only cyclic index table; never exposed to the prospective solver.
index={};R=None
for k in range(N):
 assert R not in index;index[R]=k;R=add(R,P)
assert R is None and set(index)==set(points)
# Exhaustive addition cross-check against a distinct cyclic-index evaluation path.
for Q in points:
 for R in points:
  assert valid(add(Q,R)) and index[add(Q,R)]==(index[Q]+index[R])%N
T=list(range(1,B+1));fb=[Q for Q in points if Q is not None and 1<=Q[0]<B]
assert len(T)==B and B<p and 3*B<p

def generic_sum(t):
 total=t[0]
 for Q in t[1:]:
  if total is None or total[0]==Q[0]:return False,None
  total=add(total,Q)
 return True,total
counts=Counter();witnesses={};rejected=0
for t in itertools.product(fb,repeat=m):
 ok,R=generic_sum(t)
 if not ok:rejected+=1;continue
 assert index[R]==sum(index[Q] for Q in t)%N
 counts[R]+=1
 if R is not None:witnesses.setdefault(R,t)
coverage=len(witnesses);assert coverage>0
c=Fraction(coverage,N);draws=math.ceil(Fraction(2*(2*B+s),1)/c)
assert 0<c<=1 and 2*(2*B+s)<=c*draws
# Every witness is checked without using the cyclic index table.
def check(R,t):
 return R is not None and valid(R) and len(t)==m and all(Q in fb for Q in t) and generic_sum(t)==(True,R)
for R,t in witnesses.items():
 assert check(R,t)
 assert not check(add(R,P),t)
assert not check(None,next(iter(witnesses.values())))
assert not generic_sum((P,)*m)[0]
report={'schema':'ecdlp.admissible-control-preflight/v1','status':'finite arithmetic preflight passed; Lean instantiation and full collector pending','source':str(SOURCE.relative_to(ROOT)),'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'curve':curve,'arity':m,'n':n,'root_bound_B':B,'factor_base_points':fb,'positive_interval_T':T,'canonical_label_slots':2*B,'slack':s,'shift_count':16*B,'large_order_check':[16*B,N],'ordered_tuples_examined':len(fb)**m,'generic_tuples':sum(counts.values()),'nongeneric_tuples':rejected,'nonzero_generic_coverage':coverage,'total_group_points':N,'coverage_fraction':str(c),'minimum_draws_for_displayed_coverage':draws,'draw_inequality':{'left':2*(2*B+s),'right':str(c*draws)},'independent_addition_path_checks':N*N,'witnesses':[{'target':R,'tuple':t,'canonical_labels':[2*Q[0]+int(Q[1]>p//2) for Q in t]} for R,t in sorted(witnesses.items())],'scope':['No known scalar input to any prospective solver; cyclic indices used only for this group-law validation.','No sampler or end-to-end collector run yet.','Not an instance of ProductionStageAdmissible or the asymptotic canonical coverage theorem. Exact finite coverage replaces that premise for this test.','No bit-runtime, speedup, or subexponential result.']}
output=Path(__file__).with_name('coverage-preflight.json');assert not output.exists();output.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['status','root_bound_B','large_order_check','ordered_tuples_examined','generic_tuples','nonzero_generic_coverage','coverage_fraction','minimum_draws_for_displayed_coverage','independent_addition_path_checks']}))
