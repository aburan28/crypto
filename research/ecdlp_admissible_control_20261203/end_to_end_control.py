#!/usr/bin/env python3
"""Coordinate-input finite planted-collector control. No asymptotic cost claim.
Uses exhaustive toy oracle construction and deterministic pseudorandom trials.
Expected discrete logs belong only to main's validation harness.
"""
import hashlib,itertools,json,random
from collections import Counter
from pathlib import Path
p=199;A=0;curveB=3;N=211;P=(1,2);B=6;F=12;S=8;DRAWS=704;SHIFTS=96;MAX_ROUNDS=16

def valid(Q):return Q is None or (len(Q)==2 and 0<=Q[0]<p and 0<=Q[1]<p and (Q[1]**2-Q[0]**3-A*Q[0]-curveB)%p==0)
def add(Q,R):
 if Q is None:return R
 if R is None:return Q
 x,y=Q;u,v=R
 if x==u and (y+v)%p==0:return None
 num,den=(3*x*x+A,2*y) if Q==R else (v-y,u-x)
 slope=num*pow(den%p,-1,p)%p;z=(slope*slope-x-u)%p
 return z,(slope*(x-z)-y)%p

def mul(k,Q):
 R=None
 while k:
  if k&1:R=add(R,Q)
  Q=add(Q,Q);k//=2
 return R

def matmul(a,b):
 return [[sum(a[i][k]*b[k][j] for k in range(len(b)))%N for j in range(len(b[0]))] for i in range(len(a))]
def invmat(a):
 n=len(a);t=[row[:]+[int(i==j) for j in range(n)] for i,row in enumerate(a)]
 for j in range(n):
  pivot=next((i for i in range(j,n) if t[i][j]),None)
  if pivot is None:return None
  t[j],t[pivot]=t[pivot],t[j];v=pow(t[j][j],-1,N);t[j]=[v*z%N for z in t[j]]
  for i in range(n):
   if i!=j:
    v=t[i][j];t[i]=[(x-v*y)%N for x,y in zip(t[i],t[j])]
 return [row[n:] for row in t]
def howell(rows):
 rows=[r[:] for r in rows]
 for j in (0,1):
  pivot=next((r[:] for r in rows if r[j]),None)
  if pivot is not None:
   iv=pow(pivot[j],-1,N)
   rows=[[(x-r[j]*iv*y)%N for x,y in zip(r,pivot)] for r in rows]
 row=next((r for r in rows if r[3]),None)
 if row is None:return None
 assert row[0]==row[1]==0
 return -row[2]*pow(row[3],-1,N)%N

def make_oracle():
 base=[None]*F
 for x in range(B):
  for y in range(p):
   if valid((x,y)):base[2*x+int(y>p//2)]=(x,y)
 ids=[i for i,Q in enumerate(base) if Q is not None];oracle={};tested=0
 # Ascending labels equal lexicographic big-endian x/sign strings.
 for labs in itertools.product(ids,repeat=3):
  tested+=1;t=[base[i] for i in labs];R=t[0];good=True
  for Q in t[1:]:
   if R is None or R[0]==Q[0]:good=False;break
   R=add(R,Q)
  if good and R is not None:oracle.setdefault(R,labs)
 return base,oracle,tested

def solve(Q, forced_first_shift=None):
 if Q is None or not valid(Q):return {'status':'invalid_input'}
 # Every setup below is repeated inside this single-target call.
 stats=Counter();base,oracle,tested=make_oracle();stats['oracle_setup_tuples']=tested
 H1=mul(23,P);H2=mul(57,P);V=[H1,H2,P,Q]
 if any(mul(N,R) is not None for R in V):return {'status':'bad_order'}
 tables=[]
 for R in V:
  row=[None]
  for k in range(1,N):row.append(add(row[-1],R));stats['setup_table_point_adds']+=1
  tables.append(row)
 def evaluate(tag):
  R=None
  for table,z in zip(tables,tag):R=add(R,table[z]);stats['query_point_adds']+=1
  return R
 def direct(tag):
  R=None
  for z,T in zip(tag,V):R=add(R,mul(z,T))
  return R
 rng=random.Random(int.from_bytes(hashlib.sha256(f'ecdlp-control-v1:{Q[0]}:{Q[1]}'.encode()).digest(),'big'))
 for trial in range(MAX_ROUNDS):
  stats['rounds']+=1;nu=forced_first_shift if trial==0 and forced_first_shift is not None else rng.randrange(SHIFTS)
  rows=[];tags=[]
  shifts=[mul(nu,T) for T in base];stats['shift_scalar_calls']+=F
  for draw in range(DRAWS):
   tag=[rng.randrange(N) for _ in range(4)];stats['tag_samples']+=4;stats['draws']+=1
   ev=evaluate(tag);presented=add(ev,shifts[len(rows)] if len(rows)<F else None);stats['query_point_adds']+=1
   labs=oracle.get(presented);stats['oracle_lookups']+=1
   if labs is None:stats['rejected']+=1;continue
   stats['accepted']+=1
   if len(rows)>=F+S:stats['trailing_accepted']+=1;continue
   row=[0]*F
   for lab in labs:row[lab]=(row[lab]+1)%N
   if len(rows)<F:row[len(rows)]=(row[len(rows)]-nu)%N
   R=None
   for z,T in zip(row,base):R=add(R,mul(z,T))
   assert R==ev,'planted row certificate'
   rows.append(row);tags.append(tag);stats['retained']+=1
  if len(rows)<F+S:stats['exhausted']+=1;continue
  top=rows[:F];inverse=invmat(top)
  if inverse is None:stats['singular']+=1;continue
  assert matmul(top,inverse)==[[int(i==j) for j in range(F)] for i in range(F)]
  bad=[r[:] for r in inverse];bad[0][0]=(bad[0][0]+1)%N
  assert matmul(top,bad)!=[[int(i==j) for j in range(F)] for i in range(F)],'corruption accepted'
  left=matmul(rows[F:],inverse);kernel=[[-z%N for z in left[i]]+[int(i==j) for j in range(S)] for i in range(S)]
  assert matmul(kernel,rows)==[[0]*F for _ in range(S)]
  projected=matmul(kernel,tags)
  assert all(direct(row) is None for row in projected),'projected row certificate'
  z=howell(projected)
  if z is None:stats['missing_scalar']+=1;continue
  assert mul(z,P)==Q,'final point verification'
  return {'status':'success','scalar':z,'target':Q,'shift':nu,'stats':dict(stats)}
 return {'status':'exhausted_round_cap','target':Q,'stats':dict(stats)}

def main():
 # Known scalar is restricted to this test harness; solve receives coordinates only.
 results=[]
 for expected in range(1,N):
  Q=mul(expected,P);result=solve(Q)
  if result['status']=='success':assert result['scalar']==expected
  results.append(result)
 assert solve(None)['status']=='invalid_input' and solve((p,1))['status']=='invalid_input'
 negative=solve(P,forced_first_shift=0)
 assert negative['stats'].get('singular',0)>=1 and negative['status']=='success'
 report={'schema':'ecdlp.admissible-finite-control/v1','curve':{'p':p,'a':A,'b':curveB,'N':N,'P':P},'parameters':{'arity':3,'B':B,'rows':F+S,'slack':S,'draws':DRAWS,'shift_count':SHIFTS,'round_cap':MAX_ROUNDS},'successes':sum(r['status']=='success' for r in results),'targets':N-1,'results':results,'forced_singular_first_trial':negative,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':['Coordinate-input toy control; scalar expected values only in harness.','Deterministic pseudorandom streams, not a proof of IID sampling or a probability estimate.','Exhaustive oracle and full scalar tables constructed and charged as separate setup counters per target; neither is the production subexponential engine.','Counters are diagnostic logical events, not complete additive instruction/bit/storage costs.','Native certificate checks only; generic Lean refinement and timing comparison not performed.']}
 out=Path(__file__).with_name('end-to-end-control.json');assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps({'successes':report['successes'],'targets':report['targets'],'rounds':sum(r['stats']['rounds'] for r in results),'max_rounds':max(r['stats']['rounds'] for r in results),'forced_singular_status':negative['status']}))
if __name__=='__main__':main()
