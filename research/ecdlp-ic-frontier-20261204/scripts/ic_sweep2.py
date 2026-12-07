# Extended sweep: table-based IC exponent as arity/table grow, and the oracle frontier.
def best_table(m):
    bestv=None
    for s in range(1, m):
        for bi in range(1, 201):
            b=bi/200.0
            for ti in range(0, 401):
                t=ti/400.0
                if t > s*b+1e-12: continue
                tot=max(t, b+1-t, 2*b)
                mem=max(t,b)
                if bestv is None or tot<bestv[0]-1e-12:
                    bestv=(tot,mem,b,t,s)
    return bestv
print("m  table-total  mem   s   limit s/(2s-1)")
for m in (4,5,6,8,10,12,16,20):
    v=best_table(m)
    print(f"{m:2d}  n^{v[0]:.4f}   n^{v[1]:.3f}  s={v[4]}   n^{v[4]/(2*v[4]-1):.4f}")
print()
print("oracle frontier (one decomposition per relation):")
for m in (4,5,6,8):
    print(f"  m={m}: total n^{2/m:.3f}, memory n^{1/m:.3f}, oracle budget n^{1/m:.3f} per call")
