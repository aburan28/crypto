#!/usr/bin/env python3
"""Independent check of TREE-only rows (m = 4 rungs where FULL did not finish): re-run TREE once with the
Rust F4, and compare its X-projection with the brute-force set over mu_k^4 of X such that
S_3(X1,X2,Y1) = S_3(X3,X4,Y2) = S_3(Y1,Y2,x_R) = 0 has an F_p solution (Y1, Y2)."""
import json, itertools, sys
from split_ab import instance, full_poly, systems, S3coef
from split_ab_f4 import run_arm

def fp_roots(c, p):
    a2, a1, a0 = c
    if a2 == 0:
        return {(-a0) * pow(a1, -1, p) % p} if a1 else (None if a0 == 0 else set())
    d = (a1 * a1 - 4 * a2 * a0) % p
    if d == 0: return {(-a1) * pow(2 * a2, -1, p) % p}
    if pow(d, (p - 1) // 2, p) != 1: return set()
    from split_ab_f4 import sqrt_ts
    s = sqrt_ts(d, p); inv = pow(2 * a2, -1, p)
    return {(-a1 + s) * inv % p, (-a1 - s) * inv % p}

def main():
  rows = json.load(open(sys.argv[1])); out = []
  for r in rows:
      if r["m"] != 4 or r["gate"] is not None: continue
      tr = [x for x in r["runs"] if x["arm"] == "tree"]
      if not tr or tr[0]["status"] != "ok": continue
      inst = instance(r["b"], 4, r["i"], r.get("k_override"))
      p, A, B, xR = inst["p"], inst["A"], inst["B"], inst["xR"]
      pair = {}
      for u, v in itertools.product(inst["mu"], repeat=2):
          pair[(u, v)] = fp_roots(S3coef(u, v, A, B, p), p)
      want = set()
      for X in itertools.product(inst["mu"], repeat=4):
          Y1s, Y2s = pair[X[:2]], pair[X[2:]]
          if Y1s is None or Y2s is None: continue  # degenerate identically-zero S_3: none occur at these sizes
          if any(((y1 - y2) ** 2 * xR * xR - 2 * ((y1 + y2) * (y1 * y2 + A) + 2 * B) * xR + (y1 * y2 - A) ** 2 - 4 * B * (y1 + y2)) % p == 0
                 for y1 in Y1s for y2 in Y2s):
              want.add(X)
      fullp, _ = full_poly(inst); v, ps = systems(inst, fullp)["tree"]
      res = run_arm(v, ps, p, 2 * inst["k"] + 16, 180)
      # run_arm drops nothing; solutions are in res
      got = {tuple(s[:4]) for s in res.get("solutions", [])} if res["status"] == "ok" else None
      ok = got == want
      out.append(dict(b=r["b"], i=r["i"], k=inst["k"], brute=len(want), tree=None if got is None else len(got), wall_s=res.get("wall_s"), match=ok))
      print(out[-1], flush=True)
  json.dump(out, open("tree_check_out.json", "w"), indent=1)

if __name__ == "__main__":
    main()
