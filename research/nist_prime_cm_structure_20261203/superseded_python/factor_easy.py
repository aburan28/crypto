#!/usr/bin/env python3
"""Factor |t^2-4p| and p+1+t completely where PARI's factor() finishes; one JSON line per target.
Run with a venv that has cypari2 (PARI/GP 2.19.x). Usage: factor_easy.py <curve> <target>"""
import json, sys, time
from pathlib import Path
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9, silent=True)
pari.default("nbthreads", 1)
P = json.load(open(Path(__file__).resolve().parents[1] / "outputs/params.json"))
name, target = sys.argv[1], sys.argv[2]
p, n = int(P[name]["p"]), int(P[name]["n"])
t = p + 1 - n
N = {"Dpi": 4 * p - t * t, "twist": p + 1 + t}[target]
t0 = time.time()
F = pari.factor(N)
fac = [[str(int(F[0][i])), int(F[1][i])] for i in range(len(F[0]))]
print(json.dumps(dict(curve=name, target=target, value=str(N), bits=N.bit_length(), factors=fac,
                      seconds=round(time.time() - t0, 1), pari=str(pari.version()))), flush=True)
