# dev, not frozen: identity and counted-descent comparison of arms A (frozen counted binary),
# B (dev, full RREF, bound charge), C (dev, full RREF, exact charge), D (dev, trimmed RREF, exact charge)
import json, sys, hashlib
W = sys.argv[1]
IDK = ["rows", "scalar", "chain_at_end", "accepted_at", "tau", "tau1", "processed", "l1_rows", "full_rows", "trace", "public_sha256"]
def load(t, a): return json.load(open(f"{W}/out/t{t}.{a}.det.json"))
def ident(d): 
    x = {k: d.get(k) for k in IDK}
    if isinstance(x["trace"], dict): x["trace"] = {k: v for k, v in x["trace"].items() if k != "learning_rref_bound"}
    return hashlib.sha256(json.dumps(x, sort_keys=True).encode()).hexdigest()
def fhash(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
out = {"schema": "wf-learnbound.compare/dev", "pcc": "unverified", "targets": {}}
for t in sys.argv[2:]:
    fr = json.load(open(f"{W}/st/t{t}/frozen-l1c1.det.json"))
    A, B, C, D, L1 = (load(t, a) for a in "A B C D L1".split())
    row = {
        "A_det_eq_frozen_run_bytes": fhash(f"{W}/out/t{t}.A.det.json") == fhash(f"{W}/st/t{t}/frozen-l1c1.det.json"),
        "A_det_eq_frozen_run_json": A == fr,
        "B_det_eq_A_bytes": fhash(f"{W}/out/t{t}.B.det.json") == fhash(f"{W}/out/t{t}.A.det.json"),
        "ident_sha": {a: ident(d) for a, d in zip("ABCD", (A, B, C, D))},
    }
    row["outputs_identical_ABCD"] = len(set(row["ident_sha"].values())) == 1
    for a, d in zip("ABCD", (A, B, C, D)):
        c = d["counted"]
        row[a] = {"window_bitops": int(c["window_bitops"]), "learning_bitops": int(c["learning_bound_bitops"]),
                  "nagao_bitops": int(c["components"]["nagao"]["bitops"]), "learn_madds": d["learning_rref_bound_multiply_adds"]}
    row["L1arm_window_bitops"] = int(L1["counted"]["window_bitops"])
    # the counted primitives other than learning_bound must be identical
    def nolearn(d): 
        c = dict(d["counted"]["components"]); c.pop("learning_bound", None); return c
    row["other_components_identical_ABCD"] = all(nolearn(x) == nolearn(A) for x in (B, C, D))
    a, c_, d_ = row["A"]["window_bitops"], row["C"]["window_bitops"], row["D"]["window_bitops"]
    row["R_C_over_A_descent"] = c_ / a
    row["R_D_over_C_descent"] = d_ / c_
    row["R_D_over_A_descent"] = d_ / a
    row["learning_share_A"] = row["A"]["learning_bitops"] / a
    out["targets"][t] = row
json.dump(out, sys.stdout, indent=1)
