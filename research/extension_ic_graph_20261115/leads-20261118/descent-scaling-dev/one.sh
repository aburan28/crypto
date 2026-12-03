#!/usr/bin/env bash
# one.sh P I : dev descent measurement on one target (dev nonce)
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; DD=$SP/descent-dev; G=$SP/l1c1-cost-run/bin/fresh-scaling-gen
p=$1; i=$2; NH=$(echo -n DEVONLY-DESCENT-20261203 | sha256sum | cut -c1-64); id=$(printf %04d $i)
$G gen --nonce $NH --p $p --index $i --kind public --out $DD/targets >/dev/null 2>&1
pub=$DD/targets/p$p/public-$id/public.json; cs=$($G seed --nonce $NH --p $p --index $i --role descent-collect)
D=$DD/runs/p$p-t$id; rm -rf $D; mkdir -p $D
$DD/bin/frozen prepare $pub $cs $D > $D/prep.log 2>&1; rc=$?
if [ $rc = 0 ]; then for a in base l1c1; do $DD/bin/counted arm $pub $cs $cs 8192 - $D $a 1 $D/arm-$a > $D/arm-$a.log 2>&1 || echo "armfail $a" >> $D/err; done; fi
python3 - $D $p $i $rc $pub <<'PY'
import json,sys,os
D,p,i,rc,pub=sys.argv[1:]; row={"p":int(p),"i":int(i),"prep_rc":int(rc),"l":json.load(open(pub))["l"]}
s=os.path.join(D,"pipeline.summary.json")
if os.path.exists(s):
    d=json.load(open(s)); row["ready"]=bool(d.get("phases")); row["rank"]=d.get("counts",{}).get("rank")
    ph={q["phase"]:int(q["diagnostic_priced_bitops"]) for q in d.get("phases",[])}; row["prep_descent"]=ph.get("descent"); row["prep_relations"]=ph.get("relations"); row["prep_la"]=ph.get("linear_algebra")
    for k in ("descent","descent_report","descents"):
        if k in d: row["prep_"+k]=d[k] if not isinstance(d[k],(dict,list)) else json.dumps(d[k])[:300]
for a in ("base","l1c1"):
    f=os.path.join(D,f"arm-{a}.det.json")
    if os.path.exists(f):
        d=json.load(open(f)); c=d["counted"]; w=c["window_primitives"]
        row.update({f"{a}_tau":d["tau"],f"{a}_tau1":d["tau1"],f"{a}_processed":d["processed"],f"{a}_C":int(c["window_bitops"]),f"{a}_k1":int(c["k1_bitops"]),f"{a}_learn":int(c["learning_bound_bitops"]),f"{a}_fmul":w["field_mul"],f"{a}_fadd":w["field_add"],f"{a}_unit":c["unit"],f"{a}_verified":d["verified"]})
print(json.dumps(row))
PY
