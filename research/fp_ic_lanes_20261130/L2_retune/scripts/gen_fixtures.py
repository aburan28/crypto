#!/usr/bin/env python3
"""Generate Prime31 base fixtures for the L2 re-tune.  [pcc:unverified]
Selection rule (read from prime31_ic_20261115/native/lib.rs Base::build and
prime31_four_summand_20261122/native/b677_fixture.rs):
  FB  = on-curve points (y != 0, canonical y<=p-y) of the fully split Dickson
        fibre D^-d(c), D(x)=x^2-2, c = D^d(seed) for the FIRST seed>=2 whose
        fibre splits completely and c != +-2.  Frozen B677: d=10 (509 points).
  LP  = the 168 frozen RUN66 Y7 points (flag 0), x disjoint from the fibre.
Frozen arm 'b677' reproduces Hybrid677 exactly (d=10, all 509).
Generalised arm 'g<B>' : d=12 fibre (same scan rule, depth lifted from the
code's cap of 10; p+1=2^31 so any depth <=31 is valid), FB = the first
B-168 curve points ordered by sha256(str(x)); LP unchanged. Truncation is the
departure: mitm_four is algebra-agnostic (it only needs B distinct-x curve
points), so FB/LP geometry, not the Dickson selector, drives cost.
Output CSV rows: x,y,is_fb ; sorted by x (as Hybrid677)."""
import hashlib, sys, os
p=2147483647;a=847514846;b=2087444724;n=2147446831;G=(625037715,2100627251)
HERE=os.path.dirname(os.path.abspath(__file__))
CSV=os.path.join(HERE,'../../../prime31_f4_admission_20261121/RUN66_Y7_EXTRA168.csv')
def sqrt(v):
    v%=p
    r=pow(v,(p+1)//4,p)
    return r if r*r%p==v else None
def dickson_fibre(depth):
    for seed in range(2,10000):
        c=seed
        for _ in range(depth): c=(c*c-2)%p
        if c in (2,p-2): continue
        vals=[c]
        for _ in range(depth):
            nx=set()
            for y in vals:
                x=sqrt(y+2)
                if x is not None: nx.add(x); nx.add((p-x)%p)
            vals=sorted(nx)
        if len(vals)==1<<depth: return seed,c,vals
    raise SystemExit('no fibre')
def curve_pts(vals):
    out=[]
    for x in vals:
        y=sqrt(x*x*x+a*x+b)
        if y: out.append((x,min(y,p-y)))
    return out
def extras():
    out=[]
    for l in open(CSV):
        l=l.strip()
        if l: x,y=map(int,l.split(',')); out.append((x,min(y,p-y)))
    assert len(out)==168
    return out
def write(name,fb,lp):
    pts=sorted([(x,y,1) for x,y in fb]+[(x,y,0) for x,y in lp])
    assert len({t[0] for t in pts})==len(pts)
    with open(os.path.join(HERE,'../fixtures',name+'.csv'),'w') as f:
        for x,y,fl in pts: f.write(f'{x},{y},{fl}\n')
    return len(pts)
if __name__=='__main__':
    lp=extras()
    s,c,v=dickson_fibre(10); fb10=curve_pts(v)
    print('depth10 seed',s,'terminal',c,'curve pts',len(fb10))
    print('b677',write('b677',fb10,lp))
    s,c,v=dickson_fibre(12); fb12=curve_pts(v)
    print('depth12 seed',s,'terminal',c,'curve pts',len(fb12))
    lpx={x for x,_ in lp}
    fb12=[t for t in fb12 if t[0] not in lpx]
    fb12.sort(key=lambda t:hashlib.sha256(str(t[0]).encode()).hexdigest())
    for B in (677,900,1000,1100,1150,1180,1200,1400):
        print('g%d'%B,write('g%d'%B,fb12[:B-168],lp))
    # exploratory arm h1200: FB = frozen 509 (depth-10 fibre), LP = 168 Y7 + 523 depth-12 fibre points
    used={x for x,_ in fb10}|lpx
    extra=[t for t in fb12 if t[0] not in used][:1200-509-168]
    print('h1200',write('h1200',fb10,lp+extra))
