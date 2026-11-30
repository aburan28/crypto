#!/usr/bin/env python3
"""Lifted quadratic cofactor experiment for Protocol 007."""
import argparse, importlib.util, json, time
from pathlib import Path
import sympy as S

def load(name,path):
 spec=importlib.util.spec_from_file_location(name,path); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod
ROOT=Path(__file__).parents[1]
R=load("remainder006",ROOT/"primefield_ic_elliptic_normal_remainder_ideal_20261130"/"remainder_solver.py")
G=R.G

def system(p,a,b,n,target):
 assert n==10
 section,qexpr=R.norm_quotient(p,a,b,target); a1,a2,b0=section
 qvars=S.symbols("q0:4"); hvars=S.symbols("h0:6")
 variables=(a1,a2,b0)+qvars+hvars
 reduce=lambda z:S.Poly(S.expand(z),*variables,modulus=p).as_expr()
 equations=[reduce(qvars[i]-qexpr[i]) for i in range(4)]
 product=R.mul(list(qvars)+[1],list(hvars)+[1])
 wanted=[-1]+[0]*9+[1]
 equations += [reduce(product[i]-wanted[i]) for i in range(10)]
 return variables,equations

def cell(p,a,b,arm):
 base,_=G.factor_base(p,a,b,10); target,planted,seed=G.derive_target(p,a,b,10,arm,base)
 variables,equations=system(p,a,b,10,target)
 input_terms=[len(S.Poly(f,*variables,modulus=p).terms()) for f in equations]
 start=time.perf_counter(); grev=S.groebner(equations,*variables,modulus=p,order="grevlex",method="f5b"); basis_ms=(time.perf_counter()-start)*1000
 zero=grev.is_zero_dimensional
 lex_ms=None; lex_size=None; lex_degrees=[]
 if zero:
  start=time.perf_counter(); lex=grev.fglm(order="lex"); lex_ms=(time.perf_counter()-start)*1000
  lex_size=len(lex.polys); lex_degrees=[g.total_degree() for g in lex.polys]
 return {"p":p,"a":a,"b":b,"n":10,"arm":arm,"target":list(target),"target_seed":seed,"planted_ids":planted,
         "variables":len(variables),"equations":len(equations),"input_terms":input_terms,
         "grevlex_size":len(grev.polys),"grevlex_degrees":[g.total_degree() for g in grev.polys],
         "grevlex_wall_ms":round(basis_ms,3),"zero_dimensional":zero,"fglm_wall_ms":None if lex_ms is None else round(lex_ms,3),
         "lex_size":lex_size,"lex_degrees":lex_degrees}

def selftest():
 v,e=system(31,5,10,10,(1,4)); assert len(v)==13 and len(e)==14 and max(S.Poly(f,*v,modulus=31).total_degree() for f in e)==2
 print("lifted cofactor selftest: pass")

def main():
 ap=argparse.ArgumentParser();ap.add_argument("--selftest",action="store_true");ap.add_argument("--arm",choices=("fresh","planted"),default="fresh");args=ap.parse_args()
 if args.selftest:selftest();return
 result=cell(31,5,10,args.arm);print(json.dumps({"protocol_id":"PRIMEFIELD-IC-ELLIPTIC-NORMAL-COFACTOR-007","cell":result},sort_keys=True,separators=(",",":")))
if __name__=="__main__":main()
