# Corrected sweep with the coverage constraint B^m >= n (b >= 1/m).
# total = max(table_build t, relation_cost b+1-t, LA 2b), t <= (m-1)*b
def best(m):
    out=None
    for bi in range(100, 1001):
        b=bi/1000.0
        if m*b < 1-1e-9: continue
        for ti in range(0, 1001):
            t=ti/1000.0
            if t > (m-1)*b+1e-12: continue
            tot=max(t, b+1-t, 2*b); mem=max(t,b)
            if out is None or tot<out[0]-1e-12: out=(tot,mem,b,t)
    return out
print("table-based IC frontier (coverage enforced):")
for m in (3,4,5,6,8,12,20):
    v=best(m); print(f"  m={m:2d}: total n^{v[0]:.4f}, mem n^{v[1]:.3f} (b=1/{1/v[2]:.1f}, t={v[3]:.3f})  [limit (m+1)/2m = {(m+1)/(2*m):.4f}]")
print("oracle IC frontier (decomposition oracle of cost D per call):")
for m in (4,5,6,8):
    b=1/m; tot=2*b
    print(f"  m={m}: total n^{2/m:.3f}, mem n^{b:.3f}; oracle budget D <= n^{b:.3f} per call")
