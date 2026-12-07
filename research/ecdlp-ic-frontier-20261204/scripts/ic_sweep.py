# Pareto sweep of index-calculus designs: (arity m, stored-sum size s, base exp b, table exp t)
# Cost model in log_n exponents:
#   build table of s-sums: t            (t <= s*b)
#   relations: B * n/T  -> b + 1 - t
#   linear algebra: B^2 -> 2b
#   memory: t + b (stored sums + base)
# Oracle variant: decomposition free -> relations b + 0, build 0.
import itertools
best = {}
for m in range(2, 9):
    for s in range(1, m):
        cands = []
        for bi in range(1, 101):
            b = bi/100.0
            for ti in range(0, 101):
                t = ti/100.0
                if t > s*b + 1e-9: continue
                rel = b + 1 - t
                la = 2*b
                tot = max(t, rel, la)
                mem = max(t, b)
                cands.append((tot, mem, b, t))
        cands.sort()
        best[(m,s)] = cands[0]
# Pareto frontier over (total, memory)
pts = sorted({(round(v[0],3), round(v[1],3), m, s, round(v[2],2), round(v[3],2)) for (m,s),v in best.items()})
pareto = []
for p in pts:
    if not any(q[0] <= p[0] and q[1] <= p[1] and (q[0] < p[0] or q[1] < p[1]) for q in pts):
        pareto.append(p)
print("best per (m,s): total, memory, b, t")
for (m,s),v in sorted(best.items(), key=lambda kv: kv[1][0])[:8]:
    print(f"  m={m} s={s}: total=n^{v[0]:.3f} mem=n^{v[1]:.3f} (b={v[2]:.2f}, t={v[3]:.2f})")
print("pareto (total, mem, m, s, b, t):")
for p in pareto: print("  ", p)
# oracle variant: decomposition free
for m in (5,6):
    b = 1.0/m
    tot = max(b, 2*b)  # relations b (one oracle call per relation, free), LA 2b
    print(f"oracle m={m}: base n^{b:.3f}, LA n^{2*b:.3f}, total max(b,2b)=n^{tot:.3f}")
