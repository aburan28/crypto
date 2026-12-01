# [pcc:unverified] rank over F_p of the split evaluation matrix E_k[a,b] = 1/S_R(a,b), a in B^k, b in B^{m-k},
# on targets with no grid zero, plus rank of S_R itself on the same split. (U) base: B = d random abscissas of points.
import sys, json, os, random, itertools
sys.path.insert(0, "/home/user/crypto/research/prime_field_ic_closure_20261112/f4-model/code")
import f4lab, flint
f4lab.HERE = "/tmp/claude-0/-home-user/ad79db08-cd5f-5158-81c2-aa769b65fafd/scratchpad/followups/f4-model/code"
def ev(S, pt, p):
    t = 0
    for e, c in S.items():
        v = c
        for xi, ei in zip(pt, e): v = v * pow(xi, ei, p) % p
        t += v
    return t % p
out = []
for m, ks, ds in ((2, [1], [4, 8, 16, 32, 64]), (3, [1], [4, 8, 16, 24]), (4, [1, 2], [3, 4, 6, 8])):
    for d in ds:
        for seed in range(3):
            p, a, b, n = f4lab.get_curve(20)
            rng = random.Random(f"r8-evalrank|{m}|{d}|{seed}")
            while True:
                R = f4lab.rand_point(p, a, b, rng); S = f4lab.semaev(m, p, a, b, R[0])
                Bs = sorted({f4lab.rand_point(p, a, b, rng)[0] for _ in range(d)})
                if len(Bs) < d: continue
                vals = {pt: ev(S, pt, p) for pt in itertools.product(Bs, repeat=m)}
                if all(vals.values()): break
            for k in ks:
                rows = list(itertools.product(Bs, repeat=k)); cols = list(itertools.product(Bs, repeat=m - k))
                Mi = flint.nmod_mat(len(rows), len(cols), [pow(vals[r + c], p - 2, p) for r in rows for c in cols], p)
                Ms = flint.nmod_mat(len(rows), len(cols), [vals[r + c] for r in rows for c in cols], p)
                rec = {"m": m, "d": d, "k": k, "seed": seed, "shape": [len(rows), len(cols)],
                       "rank_inv": Mi.rank(), "rank_S": Ms.rank(), "full": min(len(rows), len(cols))}
                print(json.dumps(rec), flush=True); out.append(rec)
json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out", "evalrank.json"), "w"), indent=0)
