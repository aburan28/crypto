import json, math
R = json.load(open("raw_results.json"))
R.sort(key=lambda r: (r["e"], r["arm"], r["k"]))
def est(nc): n, c = nc; return n*(n-1)/2/c if c else None
def fit(pts):
    n=len(pts); mx=sum(x for x,_ in pts)/n; my=sum(y for _,y in pts)/n
    sxx=sum((x-mx)**2 for x,_ in pts); b=sum((x-mx)*(y-my) for x,y in pts)/sxx
    a=my-b*mx; rss=sum((y-a-b*x)**2 for x,y in pts); s=math.sqrt(rss/(n-2)); se=s/math.sqrt(sxx)
    tt={2:12.706,3:4.303,4:3.182,5:2.776,6:2.571,7:2.447,8:2.365,9:2.306,10:2.262,11:2.228,12:2.201,13:2.179,14:2.160,15:2.145,16:2.131}[n-2]
    return b,se,b-tt*se,b+tt*se,n
rows=[]; L=[]
L.append("| cell | seed(k) | p | #E1 | #E2 | nV | 3+3 J coll | E1 coll | imgJ | imgE1 | imgJ/imgE1 | 2+2 J coll (ctrl) | 2+2 E1 coll |")
L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
pts={"mu_d":[],"random":[],"all":[],1:[],2:[]}
for r in R:
    cJ=r["k3J"][1]; iJ=est(r["k3J"]); iE=est(r["k3E"]); q=iJ/iE if iJ and iE else None
    L.append(f"| {r['cell']} | {r['k']} | {r['p']} | {r['n1']} | {r['n2']} | {r['nV']} | {cJ} | {r['k3E'][1]} | {iJ:.4g} | {iE:.4g} | {q:.4g} | {r['k2J'][1]} | {r['k2E'][1]} |")
    if q: 
        pt=(math.log(r["n2"]),math.log(q))
        for key in (r["arm"],"all",r["k"]): pts[key].append(pt)
L.append("")
for key in ("all","mu_d","random",1,2):
    b,se,lo,hi,n=fit(pts[key]); L.append(f"- slope vs log #E2, set {key}: {b:.3f} [{lo:.3f}, {hi:.3f}] (OLS, 95% t, n={n}, se {se:.3f})")
# slope vs p too
pp=[(math.log(r["p"]),math.log(est(r["k3J"])/est(r["k3E"]))) for r in R if r["k3J"][1]]
b,se,lo,hi,n=fit(pp); L.append(f"- slope vs log p, all: {b:.3f} [{lo:.3f}, {hi:.3f}] (n={n})")
L.append(f"- min 3+3 J collisions per cell: {min(r['k3J'][1] for r in R)}; total {sum(r['k3J'][1] for r in R)}; 2+2 J collisions total: {sum(r['k2J'][1] for r in R)}")
L.append(f"- total CPU min: {sum(r['cpu'] for r in R)/60:.2f}")
open("table.md","w").write("\n".join(L)); print("\n".join(L))
