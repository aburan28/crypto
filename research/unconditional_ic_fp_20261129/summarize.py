#!/usr/bin/env python3
import json, collections, statistics as st
r = json.load(open('census.json'))
g = collections.defaultdict(list)
for x in r: g[(x['p'], x['m'], x['exp'])].append(x)
lines = ["| p | m | B=p^e | e | curves | min_R D (worst curve) | curves with an undecomposable R | mean uncovered frac | mean Poisson e^-λ | max dev/Lemma-1 bound |", "|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
summ = []
for (p, m, e), xs in sorted(g.items()):
    worst = min(x['minD'] for x in xs); bad = sum(x['minD'] == 0 for x in xs)
    mu = st.mean(x['uncovered'] for x in xs); po = st.mean(x['poisson_uncovered'] for x in xs)
    ratio = max(x['maxdev'] / x['lemma1_bound'] for x in xs) if m == 2 else None
    summ.append(dict(p=p, m=m, exp=e, Bbox=xs[0]['Bbox'], curves=len(xs), worst_minD=worst, curves_with_uncovered=bad, mean_uncovered=mu, mean_poisson=po, max_dev_over_bound=ratio))
    lines.append(f"| {p} | {m} | {xs[0]['Bbox']} | {e} | {len(xs)} | {worst} | {bad} | {mu:.3g} | {po:.3g} | {'' if ratio is None else f'{ratio:.3f}'} |")
open('census_summary.md', 'w').write("\n".join(lines) + "\n"); json.dump(summ, open('census_summary.json', 'w'), indent=1)
print("\n".join(lines))
