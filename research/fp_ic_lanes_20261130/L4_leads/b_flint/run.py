import json, subprocess, time, hashlib, sys
from flint import nmod_poly
X="/home/user/crypto/research/fp_ic_p25_20261129/x6_rootfinder"
BIN="/tmp/L4/target_b/release/x6_cellharness"
REPS=10
seeds=json.load(open(X+"/seeds.json"))
M=(1<<64)-1
class Sm:
    def __init__(s,x): s.x=x
    def next(s):
        s.x=(s.x+0x9E3779B97F4A7C15)&M; z=s.x
        z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M; z=((z^(z>>27))*0x94D049BB133111EB)&M
        return z^(z>>31)
def pmul(a,b,p):
    o=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): o[i+j]=(o[i+j]+x*y)%p
    return o
def build(p,d,tag):
    seed=seeds[f"{p}-{d}-{tag}"]; s=Sm(seed); used=[]; planted=[]; poly=[1]
    def nonres():
        while True:
            n=s.next()%p
            if n!=0 and n not in used and pow(n,(p-1)//2,p)==p-1: used.append(n); return n
    if tag=="neg":
        for _ in range(d//2): n=nonres(); poly=pmul(poly,[(p-n)%p,0,1],p)
    else:
        while len(planted)<d-2:
            r=s.next()%p
            if r not in planted: planted.append(r)
        for r in planted: poly=pmul(poly,[(p-r)%p,1],p)
        n=nonres(); poly=pmul(poly,[(p-n)%p,0,1],p)
    return seed,sorted(planted),poly
def flint_roots(f):
    t=time.perf_counter(); r=f.roots(); w=time.perf_counter()-t
    return sorted(int(x) for x,_ in r), w
base_roots={}
out=open(D:=sys.argv[1]+"/rows.jsonl","w")
def emit(o): out.write(json.dumps(o)+"\n"); out.flush()
for p in (2147483647,2305843009213693951):
  for d in (32,64,128,256):
    for tag in ("0","1","2","3","4","neg"):
      key=f"{p}-{d}-{tag}"
      seed,planted,poly=build(p,d,tag)
      f=nmod_poly(poly,p)
      assert f.degree()==d
      ph=hashlib.sha256(json.dumps(planted).encode()).hexdigest()[:16]
      # interleave: baseline then FLINT x2 per cell (order alternates by cell parity)
      def base():
          r=subprocess.run([BIN,X+"/seeds.json",key],capture_output=True,text=True,check=True,env={"REPS":str(REPS)}).stdout
          for l in r.splitlines():
              o=json.loads(l)
              if "poly" in o:
                      rt=o.pop("roots",None)
                      if rt is not None: o["roots_equal_planted"]=(rt==planted); o["roots_sha16"]=hashlib.sha256(json.dumps(rt).encode()).hexdigest()[:16]; base_roots[key]=rt
                      emit({"arm":"baseline",**o,"planted_sha16":ph})
      def fl():
          for rep in range(REPS):
              roots,w=flint_roots(f)
              ok=(roots==[] ) if tag=="neg" else (roots==planted)
              emit({"arm":"flint","p":p,"d":d,"poly":tag,"rep":rep,"seed":seed,"nroots":len(roots),"expected_roots":len(planted),"match":ok,"wall_s":w,"planted_sha16":ph,"roots_sha16":hashlib.sha256(json.dumps(roots).encode()).hexdigest()[:16],"roots_equal_baseline":(roots==base_roots.get(key,roots)) if tag!="neg" else (roots==[])})
      order=[base,fl] if hash(key)%2==0 else [fl,base]
      if (d//32+len(tag))%2==0: order=[base,fl]
      else: order=[fl,base]
      for fn in order: fn()
      print(key,file=sys.stderr,flush=True)
