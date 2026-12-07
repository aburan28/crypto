#!/usr/bin/env python3
"""Like-for-like profile of the in-house F4 (crypto_lib f4_fp) against msolve and Singular on the
FULL m = 3 Semaev systems of ../split (same instance generator and seeds). One thread everywhere.

Arms (each run twice per instance, order alternating per instance):
  f4_solve   f4_fp::solve, with phase breakdown (F4 / root selection / specialisation / traversal)
  f4_gb      f4_fp::f4 only: degree-bounded grevlex basis, interreduced
  ms_gb      msolve -g 2 -t 1: reduced grevlex basis only
  ms_param   msolve -P 1 -t 1: basis plus rational parametrization (the earlier comparison)
  sing_std   Singular std() in ring dp: grevlex standard basis
Gate: f4_gb and ms_gb must have the same set of leading monomials (both reduced grevlex bases).
Timed quantity: in-process wall for f4_* (binary-reported), process wall for msolve/Singular
(their start-up is measured separately with a trivial system and reported)."""
import json, os, re, subprocess, sys, tempfile, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "split"))
from split_ab import instance, full_poly
from split_ab_f4 import fast_terms

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
PROF = os.path.join(ROOT, "target/release/examples/f4_profile_semaev")
ENV = dict(os.environ, RAYON_NUM_THREADS="1")

def system(inst):
    fullp, _ = full_poly(inst)
    X = ["X1", "X2", "X3"]; k, p = inst["k"], inst["p"]
    polys = [fullp] + [f"{x}^{k}-1" for x in X]
    return X, polys

def run_f4(mode, X, polys, p, D, deadline):
    body = {"p": p, "n_vars": len(X), "polys": [fast_terms(X, q, p) for q in polys], "max_degree": D, "deadline_s": deadline}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(body, fh); path = fh.name
    out = subprocess.run([PROF, mode, path], capture_output=True, text=True, env=ENV, timeout=deadline + 60)
    os.unlink(path)
    return json.loads(out.stdout.strip().splitlines()[-1])

def run_msolve(flag, X, polys, p, deadline):
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "in.ms"); o = os.path.join(d, "out.txt")
        open(f, "w").write(",".join(X) + f"\n{p}\n" + ",\n".join(polys) + "\n")
        t = time.perf_counter()
        r = subprocess.run(["msolve", "-f", f, "-o", o] + flag + ["-t", "1", "-v", "2"], capture_output=True, text=True, timeout=deadline + 60)
        wall = time.perf_counter() - t
        txt = open(o).read() if os.path.exists(o) else ""
        log = r.stdout + r.stderr
        mats = [(int(a), int(b)) for a, b in re.findall(r"max\. matrix data\s+(\d+) x (\d+)", log)]
        return dict(wall_s=wall, out=txt, max_rows=max((a for a, _ in mats), default=0), max_cols=max((b for _, b in mats), default=0), rc=r.returncode)

def msolve_lms(txt, X):
    """Leading monomials (grevlex) of an msolve -g 2 basis, via sympy on each element."""
    import sympy as sp
    body = txt.strip().rstrip(":").strip()
    body = body[body.index("[") + 1: body.rindex("]")]
    v = sp.symbols(X); lms = []
    for f in body.split(","):
        f = f.strip()
        if not f: continue
        P = sp.Poly(sp.sympify(f.replace("^", "**")), *v)
        lms.append(tuple(int(e) for e in P.monoms(order="grevlex")[0]))
    return sorted(lms)

def run_singular(X, polys, p, deadline):
    script = f"ring r = {p}, ({','.join(X)}), dp;\nideal I = {', '.join(polys)};\nint t0 = rtimer;\nideal G = std(I);\nprint(size(G));\nquit;\n"
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as fh:
        fh.write(script); path = fh.name
    t = time.perf_counter()
    r = subprocess.run(["Singular", "-q", path], capture_output=True, text=True, timeout=deadline + 60)
    os.unlink(path)
    return dict(wall_s=time.perf_counter() - t, size=r.stdout.strip())

if __name__ == "__main__":
    cfg = json.load(open(sys.argv[1])); outp = sys.argv[2]
    # start-up floors
    tiny = (["x", "y"], ["x^2-1", "y^2-1"], 65521)
    floors = {"msolve": min(run_msolve(["-g", "2"], *tiny, 30)["wall_s"] for _ in range(3)),
              "singular": min(run_singular(*tiny, 30)["wall_s"] for _ in range(3))}
    rows = []
    for b in cfg["bits"]:
        for i in range(cfg["instances"]):
            inst = instance(b, 3, i); X, polys = system(inst); p, k = inst["p"], inst["k"]
            D = 2 * k + 16; dl = cfg["deadline_s"]
            arms = ["f4_solve", "f4_gb", "ms_gb", "ms_param", "sing_std"]
            order = arms if i % 2 == 0 else arms[::-1]
            res = {a: [] for a in arms}
            for rep in range(2):
                for a in (order if rep == 0 else order[::-1]):
                    if a == "f4_solve": r = run_f4("solve", X, polys, p, D, dl)
                    elif a == "f4_gb": r = run_f4("gb", X, polys, p, D, dl)
                    elif a == "ms_gb": r = run_msolve(["-g", "2"], X, polys, p, dl)
                    elif a == "ms_param": r = run_msolve(["-P", "1"], X, polys, p, dl)
                    else: r = run_singular(X, polys, p, dl)
                    res[a].append(r)
            f4_lms = sorted(tuple(x) for x in res["f4_gb"][0]["leading_monomials"])
            ms_lms = msolve_lms(res["ms_gb"][0]["out"], X)
            for a in ("ms_gb", "ms_param"):
                for r in res[a]: r.pop("out", None)
            for r in res["f4_gb"]: r.pop("leading_monomials", None)
            row = dict(b=b, i=i, p=p, k=k, D=D, lm_gate=f4_lms == ms_lms, n_lm=len(f4_lms), runs=res)
            rows.append(row)
            print(b, i, k, {a: round(min(r["wall_s"] for r in res[a]), 3) for a in arms}, "lm_gate", row["lm_gate"], flush=True)
            json.dump(dict(floors=floors, rows=rows), open(outp, "w"), indent=0)
