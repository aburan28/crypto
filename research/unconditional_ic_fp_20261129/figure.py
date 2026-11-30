#!/usr/bin/env python3
import json, math, collections
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r = json.load(open('census.json'))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cols = {101: '#9aa', 211: '#7a9', 503: '#59b', 1009: '#36c', 2003: '#c63', 4001: '#a12'}
for x in r:
    lam = x['F'] ** x['m'] / x['N'] / math.factorial(x['m'])
    ax[0].scatter(lam, x['uncovered'] + 1e-6, s=4, c=cols[x['p']], marker='o' if x['m'] == 2 else '^', alpha=.5)
ls = [i / 50 for i in range(1, 500)]
ax[0].plot(ls, [math.exp(-l) for l in ls], 'k-', lw=1, label='Poisson e^{-λ} (heuristic)')
ax[0].set_yscale('log'); ax[0].set_xscale('log'); ax[0].set_ylim(1e-6 * .8, 1.2); ax[0].set_xlim(.05, 12)
ax[0].set_xlabel('λ = |F_B|^m /(m! N)'); ax[0].set_ylabel('fraction of R≠O with no decomposition (+1e-6)')
ax[0].set_title('worst case over R: undecomposable targets\n(every prime-order class, ○ m=2, △ m=3)'); ax[0].legend(fontsize=8)
g = collections.defaultdict(float)
for x in r:
    if x['m'] == 2: g[(x['p'], x['exp'])] = max(g[(x['p'], x['exp'])], x['maxdev'])
for p in cols:
    es = sorted(e for (q, e) in g if q == p)
    ax[1].plot([round(p ** e) for e in es], [g[(p, e)] / math.sqrt(p) for e in es], 'o-', c=cols[p], label=f'p={p}')
ax[1].axhline(6 * (1 + math.log(4001)) ** 2, ls=':', c='k'); ax[1].text(70, 6 * (1 + math.log(4001)) ** 2 * .6, 'Lemma 1 bound / √p (p=4001)', fontsize=8)
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('interval length B'); ax[1].set_ylabel('max_R |D_2(R) − (B/p)²(N−2)| / √p')
ax[1].set_title('m=2: measured deviation vs proved Weil–Bombieri bound'); ax[1].legend(fontsize=7)
ms = range(2, 11)
ax[2].plot(ms, [1 / m for m in ms], 'o-', label='necessary: |F| ≥ N^{1/m} (counting, Lemma 2)')
ax[2].plot(ms, [(m + 1) / (2 * m) for m in ms], 's-', label='certifiable: N^{(m+1)/(2m)} (completion, Prop. 3)')
ax[2].axhline(.5, c='k', ls='--', label='rho / Shoup: N^{1/2}')
ax[2].set_xlabel('decomposition arity m'); ax[2].set_ylabel('exponent of factor-base size'); ax[2].set_ylim(0, 1)
ax[2].set_title('the gap: provable density stops above √N'); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig('census.svg'); plt.savefig('census.png', dpi=130)
