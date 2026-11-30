#!/usr/bin/env python3
"""Positive control for TREE at m = 4: plant x_R = x(P1+P2+P3+P4) with rational P_i, x(P_i) in mu_k
(points chosen deterministically from sha256-seeded stream "split-ab/v1|planted|b|i"), then require
the TREE X-projection (Rust F4) to equal the brute-force set and to contain the planted tuple."""
import json, itertools, sys
from split_ab import instance, full_poly, systems, S3coef, rng_for
from split_ab_f4 import run_arm, sqrt_ts
from tree_check import fp_roots

def add(P, Q, p, A):
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    l = ((3 * x1 * x1 + A) * pow(2 * y1, -1, p) if P == Q else (y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (l * l - x1 - x2) % p; return (x3, (l * (x1 - x3) - y1) % p)

def main():
  out = []
  for b, i in [(14, 0), (14, 1), (16, 0), (16, 1)]:
      inst = instance(b, 4, i); p, A, B = inst["p"], inst["A"], inst["B"]
      rat = [x for x in inst["mu"] if pow((x ** 3 + A * x + B) % p, (p - 1) // 2, p) == 1]
      r = rng_for("planted", b, i); xs = [r.choice(rat) for _ in range(4)]
      pts = [(x, sqrt_ts((x ** 3 + A * x + B) % p, p)) for x in xs]
      S = None
      for P in pts: S = add(S, P, p, A)
      inst["xR"] = S[0]
      pair = {(u, v): fp_roots(S3coef(u, v, A, B, p), p) for u, v in itertools.product(inst["mu"], repeat=2)}
      def S3(u, v, w): return ((u - v) ** 2 * w * w - 2 * ((u + v) * (u * v + A) + 2 * B) * w + (u * v - A) ** 2 - 4 * B * (u + v)) % p
      want = {X for X in itertools.product(inst["mu"], repeat=4)
              if pair[X[:2]] is not None and pair[X[2:]] is not None and any(S3(y1, y2, inst["xR"]) == 0 for y1 in pair[X[:2]] for y2 in pair[X[2:]])}
      fullp, _ = full_poly(inst); v, ps = systems(inst, fullp)["tree"]
      res = run_arm(v, ps, p, 2 * inst["k"] + 16, 180)
      got = {tuple(s[:4]) for s in res.get("solutions", [])} if res["status"] == "ok" else None
      rec = dict(b=b, i=i, k=inst["k"], planted=xs, brute=len(want), tree=None if got is None else len(got),
                 planted_found=got is not None and tuple(xs) in got, match=got == want, wall_s=res.get("wall_s"))
      out.append(rec); print(rec, flush=True)
  json.dump(out, open("tree_planted_out.json", "w"), indent=1)

if __name__ == "__main__":
    main()