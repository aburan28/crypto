# [pcc:unverified] fresh msolve cells for the m=4, d>9 regime (outside PC-UB plateau), new seeds.
import sys, json, os
sys.path.insert(0, "/home/user/crypto/research/prime_field_ic_closure_20261112/f4-model/code")
import f4lab
f4lab.HERE = "/tmp/claude-0/-home-user/ad79db08-cd5f-5158-81c2-aa769b65fafd/scratchpad/followups/f4-model/code"
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
f4lab.RUNS = os.path.join(D, "runs"); f4lab.OUT = os.path.join(D, "out")
for d in map(int, sys.argv[1].split(",")):
    for seed in map(int, sys.argv[2].split(",")):
        r = f4lab.cell("uni", 4, 20, d, seed, timeout=1200)
        Dff = 24 + max(0, d - 8) + 8 if d >= 8 else 32
        out = {"d": d, "seed": seed, "D_ff": 4*8 + max(0, d-8), "D_F4": r["ms"].get("D_F4"),
               "unit": r["ms"]["unit_ideal"], "V_R_grid": r.get("V_R_grid"), "status": r["ms"]["status"],
               "sec": r["ms"]["sec"], "max_cols": r["ms"].get("max_cols"), "sum_rows": r["ms"].get("sum_rows")}
        print(json.dumps(out), flush=True)
        open(os.path.join(D, "out", "m4gap.jsonl"), "a").write(json.dumps(out) + "\n")
