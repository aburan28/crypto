#!/usr/bin/env python3
"""Class group Cl(D_K) by PARI quadclassunit (Buchmann's subexponential method;
the result is guaranteed only under GRH). Usage: classgroup.py <curve> <D_K>"""
import json, sys, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(8 * 10**9, silent=True)
pari.default("nbthreads", 1)
pari.setrand(20261203)  # frozen PRNG seed for the randomized relation search
name, D = sys.argv[1], int(sys.argv[2])
t0 = time.time()
Q = pari.quadclassunit(D)
print(json.dumps(dict(curve=name, D_K=str(D), digits=len(str(-D)), h=str(Q[0]), cyc=[str(c) for c in Q[1]],
                      gens=[str(g) for g in Q[2]], seconds=round(time.time() - t0, 1), pari=str(pari.version()),
                      setrand=20261203, conditional_on="GRH")), flush=True)
