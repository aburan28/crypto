#!/usr/bin/env python3
"""Representative replay (docs/experiment-seeds.md) of the v4 parallel wall-time run: replicate 0
of every rung x arm, re-run from the frozen manifest. Declared before the run: inproc reproduces
bitwise (ops_total, k); parallel arms reproduce semantically (same verified k). Timing is not
compared. Usage: replay_dp_parallel.py RESULTS.json OUT.json"""
import json, sys, random, importlib.util
sys.argv, OUT, RES = [sys.argv[0]], sys.argv[2], sys.argv[1]
spec = importlib.util.spec_from_file_location("dpw", "docs/notes/p192-protocol-rerun-20261125/scripts/deg513_rho_dp_parallel.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
D = json.load(open(RES))
rec = {(r["rung"], r["arm"]): r for r in D["rows"] if r["rep"] == 0}
rungs = [m.ledger_rung()] + [m.ladder_rung(b) for b in m.MAN["ladder_bits"]]
out = []
for rung in rungs:
    Q = rung.fixed_Q if hasattr(rung, "fixed_Q") else m.pari.ellmul(
        rung.E, rung.G, random.Random(m.H("secret", rung.name, 0)).randrange(2, rung.n - 1))
    arms = [("inproc", None, False), ("proc1a", 1, False), ("proc2", 2, False), ("proc4", 4, False)]
    if rung.negation_arms:
        arms += [(a + "_neg", mm, True) for a, mm, _ in arms]
    for arm, mm, neg in arms:
        r = m.run_inproc(rung, 0, neg, Q) if mm is None else m.run_procs(rung, 0, neg, Q, mm)
        old = rec[(rung.name, arm)]
        row = {"rung": rung.name, "arm": arm, "k_equal": r["k"] == old["k"],
               "verified": rung.key(m.pari.ellmul(rung.E, rung.G, r["k"])) == rung.key(Q)}
        if mm is None:
            row["ops_bitwise_equal"] = r["ops_total"] == old["ops_total"]
        out.append(row)
        print(row, flush=True)
ok = all(x["k_equal"] and x["verified"] and x.get("ops_bitwise_equal", True) for x in out)
json.dump({"replay_rep": 0, "rows": out, "all_as_declared": ok}, open(OUT, "w"), indent=1)
print("all as declared:", ok)
