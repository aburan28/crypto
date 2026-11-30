#!/usr/bin/env python3
import hashlib,importlib.util,itertools,json
from pathlib import Path
ROOT=Path(__file__).parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
T=load("tri005",ROOT/"primefield_ic_elliptic_normal_coefficient_solver_20261130"/"triangular_solver.py");G=T.G
def solve(p,a,b,n,arm):
 base,valid=G.factor_base(p,a,b,n);target,planted,seed=G.derive_target(p,a,b,n,arm,base);mu=[x for x in range(1,p) if pow(x,n,p)==1]
 fixed={x for x in mu if pow(x,-1,p)==x};seen=set();orbits=[]
 for x in mu:
  if x in fixed or x in seen:continue
  pair=tuple(sorted((x,pow(x,-1,p))));seen.update(pair);orbits.append(pair)
 found={};cert=[];trials=0
 for left,right in itertools.combinations(orbits,2):
  roots=tuple(sorted(left+right));q=T.root_quartic(roots,p);sections,c=T.inverse_quartic(p,a,b,target,q);trials+=c
  for coeff in sections:
   ids=T.recover_witness(p,a,b,target,base,roots,coeff)
   if ids is not None:found[ids]=coeff;cert.append({"roots":roots,"ids":ids,"coeff":coeff})
 generic=G.generic_witnesses(base,target,p,a);rows=sorted(found);false=len(set(rows)-set(generic));recall=len(set(rows)&set(generic))
 return {"p":p,"n":n,"arm":arm,"target":target,"planted_ids":planted,"inverse_orbits":orbits,"self_inverse":sorted(fixed),"quartics":len(list(itertools.combinations(orbits,2))),"inverse_trials":trials,"candidate_count":len(rows),"candidate_hash":G.solution_hash(rows),"total_witnesses":len(generic),"generic_hash":G.solution_hash(generic),"recalled_witnesses":recall,"false_positives":false,"certificates":cert}
def main():
 cells=[solve(p,a,b,n,arm) for p,a,b in ((31,5,10),(61,6,29),(101,8,15)) for n in (5,10) for arm in ("fresh","planted")]
 recall=sum(c["recalled_witnesses"] for c in cells);false=sum(c["false_positives"] for c in cells);decision="RECIPROCAL_SECTOR_COVERAGE" if recall and not false else "RECIPROCAL_SECTOR_EMPTY" if not recall and not false else "INVALID"
 print(json.dumps({"protocol_id":"PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008","cells":cells,"recalled_witnesses":recall,"total_witnesses":sum(c["total_witnesses"] for c in cells),"decision":decision},sort_keys=True,separators=(",",":"),default=list))
if __name__=="__main__":main()
