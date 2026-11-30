#!/usr/bin/env python3
"""Lexicographic remainder-ideal solver for Protocol 006."""
import argparse, hashlib, importlib.util, json, time
from pathlib import Path
import sympy as S

PROTOCOL="PRIMEFIELD-IC-ELLIPTIC-NORMAL-REMAINDER-006"

def load_geometry():
 p=Path(__file__).parents[1]/"primefield_ic_elliptic_normal_secant_20261130"/"verify.py"
 s=importlib.util.spec_from_file_location("g004",p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
G=load_geometry()

def mul(left,right):
 out=[S.Integer(0)]*(len(left)+len(right)-1)
 for i,u in enumerate(left):
  for j,v in enumerate(right): out[i+j]+=u*v
 return [S.expand(x) for x in out]

def norm_quotient(p,a,b,target):
 a1,a2,b0=S.symbols("a1 a2 b0"); r,s=target
 reduce=lambda z:S.Poly(S.expand(z),a1,a2,b0,modulus=p).as_expr()
 a0=s*(r+b0)-a1*r-a2*r*r
 aa=mul([a0,a1,a2],[a0,a1,a2])+[0]
 bb=mul([b0,1],[b0,1]); fbb=mul([b,a,0,1],bb)
 n=[S.expand(aa[i]-fbb[i]) for i in range(6)]
 neg=[reduce(-x) for x in n]; q=[S.Integer(0)]*5; q[4]=S.Integer(1)
 for k in range(3,-1,-1): q[k]=reduce(neg[k+1]+r*q[k+1])
 assert S.Poly(neg[0]+r*q[0],a1,a2,b0,modulus=p).is_zero
 return (a1,a2,b0),q

def modmul(left,right,q):
 t=mul(left,right)+[0]*max(0,7-(len(left)+len(right)-1))
 for d in range(len(t)-1,3,-1):
  v=t[d]
  for j in range(4): t[d-4+j]=S.expand(t[d-4+j]-v*q[j])
 return t[:4]

def equations(p,a,b,n,target):
 variables,q=norm_quotient(p,a,b,target); acc=[1,0,0,0]; x=[0,1,0,0]; e=n
 while e:
  if e&1: acc=modmul(acc,x,q)
  e//=2
  if e: x=modmul(x,x,q)
 return variables,q,[S.Poly(S.expand(acc[i]-(1 if i==0 else 0)),*variables,modulus=p).as_expr() for i in range(4)]

def roots_all(polys,var,p,subs):
 usable=[]
 for f in polys:
  g=S.expand(f.subs(subs)); syms=g.free_symbols
  if syms <= {var} and g!=0: usable.append(g)
 if not usable: return None,0
 roots=[]; evaluations=0
 for z in range(p):
  evaluations+=len(usable)
  if all(int(g.subs(var,z))%p==0 for g in usable): roots.append(z)
 return roots,evaluations

def lex_solutions(p,a,b,n,target):
 variables,q,eqs=equations(p,a,b,n,target); a1,a2,b0=variables
 start=time.perf_counter(); basis=S.groebner(eqs,a1,a2,b0,modulus=p,order="lex",method="f5b"); wall=time.perf_counter()-start
 polys=[g.as_expr() for g in basis.polys]; triples=[]; evaluations=0; shape=True
 b0s,c=roots_all(polys,b0,p,{}); evaluations+=c
 if b0s is None: shape=False; b0s=[]
 for z in b0s:
  a2s,c=roots_all(polys,a2,p,{b0:z}); evaluations+=c
  if a2s is None: shape=False; continue
  for y in a2s:
   a1s,c=roots_all(polys,a1,p,{b0:z,a2:y}); evaluations+=c
   if a1s is None: shape=False; continue
   for x in a1s:
    if all(int(f.subs({a1:x,a2:y,b0:z}))%p==0 for f in eqs): triples.append((x,y,z))
 stats={"input_terms":[len(S.Poly(f,*variables,modulus=p).terms()) for f in eqs],"basis_size":len(polys),
        "basis_terms":[len(g.terms()) for g in basis.polys],"basis_degrees":[g.total_degree() for g in basis.polys],
        "root_evaluations":evaluations,"groebner_wall_ms":round(wall*1000,3),"shape":shape}
 return variables,q,eqs,sorted(set(triples)),stats

def solve_cell(p,a,b,n,arm):
 base,valid=G.factor_base(p,a,b,n); target,planted,seed=G.derive_target(p,a,b,n,arm,base)
 variables,q,eqs,triples,stats=lex_solutions(p,a,b,n,target); r,s=target; found={}; cert=[]
 for a1,a2,b0 in triples:
  a0=(s*(r+b0)-a1*r-a2*r*r)%p; ids=[]
  for i,(x,y) in enumerate(base):
   if (a0+a1*x+a2*x*x+(x+b0)*y)%p==0: ids.append(i)
  if len(ids)==4 and len({base[i][0] for i in ids})==4 and G.point_sum(base,ids,p,a)==target:
   key=tuple(sorted(ids)); found[key]=(a0,a1,a2,b0); cert.append({"triple":[a1,a2,b0],"coeff":[a0,a1,a2,b0],"ids":list(key)})
 generic=G.generic_witnesses(base,target,p,a); rows=sorted(found)
 return {"p":p,"a":a,"b":b,"n":n,"arm":arm,"target":list(target),"target_seed":seed,"planted_ids":planted,
         "candidate_count":len(rows),"candidate_hash":G.solution_hash(rows),"generic_count":len(generic),"generic_hash":G.solution_hash(generic),
         "triples":len(triples),"stats":stats,"certificates":sorted(cert,key=lambda z:z["ids"])}

def selftest():
 v,q,e=equations(31,5,10,5,(1,4)); assert len(e)==4 and q[4]==1; print("remainder ideal selftest: pass")

def main():
 ap=argparse.ArgumentParser(); ap.add_argument("--selftest",action="store_true"); ap.add_argument("--p",type=int); args=ap.parse_args()
 if args.selftest: selftest(); return
 fixtures=[x for x in ((31,5,10),(61,6,29),(101,8,15)) if args.p in (None,x[0])]
 cells=[solve_cell(p,a,b,n,arm) for p,a,b in fixtures for n in (5,10) for arm in ("fresh","planted")]
 exact=all(c["candidate_hash"]==c["generic_hash"] for c in cells); shape=all(c["stats"]["shape"] for c in cells)
 decision="REMAINDER_IDEAL_ADVANCE" if exact and shape else "SHAPE_POSITION_PARTIAL" if any(c["candidate_hash"]==c["generic_hash"] for c in cells) else "INVALID"
 print(json.dumps({"protocol_id":PROTOCOL,"cells":cells,"decision":decision},sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()
