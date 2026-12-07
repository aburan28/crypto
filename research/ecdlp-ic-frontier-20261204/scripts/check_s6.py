#!/usr/bin/env python3
"""Independent spot-check of the S6(3|3)=68 isotropy claim (REPORT.md §5.2).

Rebuilds, over F_65537 only:
  - the S4 coefficient variety's 1-dim quartic syzygy Phi4,
  - the universal (4,4) resultant form C44 on Sym^4(F^5),
  - rank(C44) and rank(C44 restricted to W = Phi4^perp),
and tests Phi4^T C44^{-1} Phi4 == 0 directly, plus the rank of the 69x69
restriction (the report claims 68).
"""
import random, sys
sys.path.insert(0, "/Volumes/SSD990-2/prime-ecdlp-cuberoot-ic-20261202/src")
import phase2_s6_syzygy_and_quadtower as M
from qf_rr_even_odd_campaign import find_prime_order_curve_f65537

p = 65537
rng = random.Random(20261203)
cv = find_prime_order_curve_f65537()
nodes5 = [1, 2, 3, 4, 5]
vinv5 = M.build_vandermonde_inv(nodes5, p)
mons = M.enumerate_homog_monomials(5, 4)
assert len(mons) == 70

# --- 1. S4 coefficient variety: samples, rank, syzygy ---
ell = []
while len(ell) < 220:
    x1, x2, x3 = rng.randrange(1, p), rng.randrange(1, p), rng.randrange(1, p)
    if len({x1, x2, x3}) == 3:
        ell.append(M.s4_poly_in_Z(x1, x2, x3, cv["a"], cv["b"], p, nodes5, vinv5))

mat = [M.eval_monomials(v, mons, p) for v in ell]
rk_variety, piv, piv_dict = M.matrix_rank_and_pivots_mod_p(mat, p)
null_variety = M.right_nullspace_rref_mod_p(piv_dict, 70, p)
print(f"S4 coefficient variety: rank={rk_variety}/70, syzygy dim={len(null_variety)}")
assert rk_variety == 69 and len(null_variety) == 1
phi4 = null_variety[0]

# --- 2. Universal resultant form C44 (same construction as the report's code) ---
pts, vrows = [], []
while len(pts) < 90:
    q = [rng.randrange(1, p) for _ in range(5)]
    pts.append(q)
    vrows.append(M.eval_monomials(q, mons, p))
rk_v, piv_p, _ = M.matrix_rank_and_pivots_mod_p(vrows, p)
assert rk_v == 70
Lb = [pts[i] for i in piv_p]
V = [vrows[i] for i in piv_p]

# invert V
aug = [V[i] + [1 if i == j else 0 for j in range(70)] for i in range(70)]
for col in range(70):
    sel = next(r for r in range(col, 70) if aug[r][col] != 0)
    aug[col], aug[sel] = aug[sel], aug[col]
    inv = pow(aug[col][col], p - 2, p)
    aug[col] = [(x * inv) % p for x in aug[col]]
    for r in range(70):
        if r != col and aug[r][col]:
            f = aug[r][col]
            aug[r] = [(aug[r][j] - f * aug[col][j]) % p for j in range(140)]
Vinv = [row[70:] for row in aug]

E = [[M.poly_resultant_mod_p(Lb[i], Lb[j], p) for j in range(70)] for i in range(70)]
tmp = [[sum(Vinv[i][k] * E[k][j] for k in range(70)) % p for j in range(70)] for i in range(70)]
C = [[sum(tmp[i][k] * Vinv[j][k] for k in range(70)) % p for j in range(70)] for i in range(70)]

rk_C, _, _ = M.matrix_rank_and_pivots_mod_p(C, p)
print(f"rank(C44) = {rk_C}/70")
assert rk_C == 70

# --- 3. Isotropy: phi4^T C^{-1} phi4 == 0 ---
aug2 = [C[i] + [1 if i == j else 0 for j in range(70)] for i in range(70)]
for col in range(70):
    sel = next(r for r in range(col, 70) if aug2[r][col] != 0)
    aug2[col], aug2[sel] = aug2[sel], aug2[col]
    inv = pow(aug2[col][col], p - 2, p)
    aug2[col] = [(x * inv) % p for x in aug2[col]]
    for r in range(70):
        if r != col and aug2[r][col]:
            f = aug2[r][col]
            aug2[r] = [(aug2[r][j] - f * aug2[col][j]) % p for j in range(140)]
Cinv = [row[70:] for row in aug2]
iso = sum(phi4[i] * sum(Cinv[i][j] * phi4[j] for j in range(70)) for i in range(70)) % p
print(f"phi4^T C^-1 phi4 = {iso}  (report claims 0)")

# --- 4. Direct restriction rank on W = phi4^perp ---
# basis of W: pick 69 independent rows of the nullspace of the 1x70 map x -> phi4.x
row = [phi4]
_, piv_w, piv_w_dict = M.matrix_rank_and_pivots_mod_p(row, p)
W = M.right_nullspace_rref_mod_p(piv_w_dict, 70, p)
print(f"dim W = {len(W)}")
# C restricted: C_W[i][j] = W[i]^T C W[j]
CW = [[sum(W[i][a] * sum(C[a][b] * W[j][b] for b in range(70)) for a in range(70)) % p
       for j in range(len(W))] for i in range(len(W))]
rk_CW, _, _ = M.matrix_rank_and_pivots_mod_p(CW, p)
print(f"rank(C44 | W) = {rk_CW}/{len(W)}  (report claims 68)")
print("VERDICT:", "isotropy+68 confirmed" if (iso == 0 and rk_CW == 68) else "MISMATCH")
