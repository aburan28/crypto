#!/usr/bin/env python3
"""I2 re-verification driver -- Section 5 nodal degeneration toy on F_47.

Re-runs the deterministic checks of the Section-5 end-to-end verification
(Zhang, "Elliptic Curve Discrete Logarithms in L[1/2] Time", Dec 2026)
and regenerates a transcript.  Checks, in order:

  A. setup oracles: P=(0,14) has order 49 on y^2=x^3+x+8 over F_47,
     Q=[2]P=(25,17); chain [0,1,4,13,22,49] with gaps 1,3,9,9,27;
     xi=(2,36); deg D(S)=9; E_j(0)=36=6^2 and 14=22^2 (both squares, so
     both Hensel branches of the nodal fibre are defined);
  B. family-vs-direct agreement of the four cheap sphere sums
     (C=0 with J=0/1/2 and C=3 with J=0, all zero at S=1);
  C. direct oracle answer and witness for (C,J)=(3,1): 34 and 2;
  D. family-vs-direct c_quot sweep over the chain gaps b in {1,3,9,27}
     and vectors v=(c,-1), c=-3..3 (28 pairs);
  E. Tate system eq:tatenet / eq:tatequot on the + Hensel branch at
     precision 32 / 96 / 256 (9 tests each: 5 W + 4 C);
  F. the expensive stage-(a) results, reported from verify_a_report.json
     and sphere_results.json when present (they are produced by
     verify_a.py and run_sphere.py, not re-run here).

Usage:  python3 reverify.py   (stdout = transcript)
"""
import json
import os
import time

from family import Family
from f47direct import Curve, WeightOracle, build_chain
from s5core import pdeg
from tate_formulas import run_tate_checks

P, Q = (0, 14), (25, 17)
CHAIN = build_chain(49, 3, 1)
GAPS = [CHAIN[j + 1] - CHAIN[j] for j in range(len(CHAIN) - 1)]

p = 47
fam = Family(p, (0, 0, 0, 1, 8), [P, Q], (2, 3))
c47 = Curve(p, [0, 0, 0, 1, 8])
orc = WeightOracle(c47, [P, Q], CHAIN, 2)

ok_all = True


def check(name, cond, detail=""):
    global ok_all
    ok = bool(cond)
    ok_all = ok_all and ok
    print("[%s] %s%s" % ("OK " if ok else "FAIL", name,
                         "" if ok or not detail else "  (%s)" % detail),
          flush=True)


t0 = time.time()

# ------------------------------------------------------------ A: oracles
n = 1
pt = P
while pt is not None and n <= 1000:
    pt = c47.add(pt, P)
    n += 1
check("ord(P) = 49", n == 49, "order %d" % n)
check("Q = [2]P", c47.add(P, P) == Q)
check("P,Q on curve", c47.on_curve(P) and c47.on_curve(Q))
check("chain = [0,1,4,13,22,49]", CHAIN == [0, 1, 4, 13, 22, 49])
check("gaps = [1,3,9,9,27]", GAPS == [1, 3, 9, 9, 27])
check("xi = (2,36)", fam.xi == [2, 36], str(fam.xi))
check("deg D(S) = 9", pdeg(fam.D) == 9, str(pdeg(fam.D)))
e0 = fam.E[0][0] % p
e1 = fam.E[1][0] % p
check("E_0(0) = 36", e0 == 36, str(e0))
check("E_1(0) = 14", e1 == 14, str(e1))
sq = {(x * x) % p for x in range(p)}
check("E_j(0) both squares (branches defined)", e0 in sq and e1 in sq)

# ------------------------------------------- B: cheap sphere agreement
for C, J in ((0, 0), (0, 1), (0, 2), (3, 0)):
    s_dir = orc.sphere_sum(C, 1, J, 3)
    s_fam = fam.at_one(fam.sphere_sum(C, 1, J, 3, CHAIN))
    check("sphere (C=%d,J=%d): direct = family = 0" % (C, J),
          s_dir == 0 and s_fam == 0, "direct=%d family=%d" % (s_dir, s_fam))

# ------------------------------------------------- C: answer and witness
ans_dir = orc.sphere_sum(3, 1, 1, 3)
check("direct answer (C=3,J=1) = 34", ans_dir == 34, str(ans_dir))
wit = orc.extract_witness(3, 1, 1, 3)
# extract_witness returns (scalar, digit list); the Rust reference test in
# src/cryptanalysis/elliptic_net_lhalf.rs asserts the scalar mod 49 == 2,
# so check the same component here (the digit list is incidental).
check("witness = 2", wit is not None and wit[0] % 49 == 2, str(wit))

# ------------------------------------------------------ D: c_quot sweep
nq = 0
bad = None
for b in (1, 3, 9, 27):
    for c in range(-3, 4):
        # list, not tuple: FastNet.c_quot falls through to x_regular, which
        # mutates v[:] (the oracle's own vec_i builds lists).
        v = [c, -1]
        lhs = fam.at_one(fam.c_quot(b, v))
        rhs = orc.net.c_quot(b, v) % p
        nq += 1
        if lhs != rhs and bad is None:
            bad = (b, v, lhs, rhs)
check("c_quot family = direct on %d pairs" % nq, bad is None, str(bad))

# ------------------------------------------------------- E: Tate system
for prec in (32, 96, 256):
    t1 = time.time()
    rep = run_tate_checks(fam, p, prec, verbose=True)
    nok = sum(1 for c in rep["checks"] if c["ok"])
    check("Tate checks %d/%d at prec %d" % (nok, len(rep["checks"]), prec),
          nok == len(rep["checks"]),
          "%.0fs" % (time.time() - t1))

# --------------------------------------------- F: expensive stage (a)
here = os.path.dirname(os.path.abspath(__file__))
va = os.path.join(here, "verify_a_report.json")
sr = os.path.join(here, "sphere_results.json")
if os.path.exists(va):
    rep = json.load(open(va))
    print("verify_a_report.json checks: %s" % rep["checks"], flush=True)
    check("verify_a all checks passed", all(rep["checks"].values()))
    print("  e0=%d K=%d deg_G<=%d m=%d answer=%d" %
          (rep["e0"], rep["K"], rep["deg_G_upper_bound"], rep["m"],
           rep["answer_family"]), flush=True)
else:
    print("verify_a_report.json not present -- skipped", flush=True)
if os.path.exists(sr):
    res = json.load(open(sr))
    print("sphere_results.json (%d of 9 sums):" % len(res), flush=True)
    for key in sorted(res):
        r = res[key]
        print("  %s direct=%d family=%d m=%d degN=%s match=%s" %
              (key, r["direct"], r["family_at_1"], r["m"], r["deg_N"],
               r["match"]), flush=True)
    check("all recorded sphere sums match",
          all(r["match"] for r in res.values()))
else:
    print("sphere_results.json not present -- skipped", flush=True)

print("TOTAL %.1fs" % (time.time() - t0), flush=True)
print("ALL CHECKS PASSED" if ok_all else "FAILURES PRESENT")