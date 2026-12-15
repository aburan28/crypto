"""Full-fiber twelve-row diagnostic. Uses only public points for selection."""
from collections import Counter, defaultdict
from random import Random
from itertools import combinations
from math import comb
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g16'))
from panel import build, ceiling_cuberoot
from fibers import Curve, run, rank, netrank


def triples(tab, seq):
    rows = [tuple((i, v, sum(a << j for j, a in enumerate(v))) for v in tab.fibers.get(x, ()))
            for i, x in enumerate(seq)]
    out = Counter(draws=len(rows), misses=rows.count(()), available=sum(map(len, rows)),
                  tag_triples=comb(len(rows), 3))
    for a, b, c in combinations((vs for vs in rows if vs), 3):
        if len(a)+len(b)+len(c) < 12:
            continue
        out['eligible'] += 1
        pool = a+b+c
        out['tested'] += comb(len(pool), 6)
        buckets = defaultdict(list)
        for pos in combinations(range(len(pool)), 6):
            mask = 0
            for i in pos:
                if mask & pool[i][2]:
                    break
                mask |= pool[i][2]
            else:
                out['stored'] += 1
                for prev in buckets[mask]:
                    out['pairs'] += 1
                    if set(pos).intersection(prev):
                        continue
                    p = [pool[i][0] for i in pos+prev]
                    if len(set(p)) != 3:
                        continue
                    A = [pool[i][1] for i in pos+prev]
                    if rank(A, tab.E.r) != 11:
                        continue
                    # The disjoint nonzero alternating vector is already a
                    # dependence, so rank eleven certifies minimal support.
                    s = sum((p[:6].count(j)-p[6:].count(j)) % tab.E.r != 0 for j in set(p))
                    assert netrank(A, p, len(seq), tab.E.r) == int(s > 0)
                    out['support_'+str(s)] += 1
                buckets[mask].append(pos)
                out['peak_bucket'] = max(out['peak_bucket'], len(buckets[mask]))
    return out


def main():
    E = Curve(3329, 3, 17, 3407)
    rng = Random(1803329)
    h = 8209
    w, t = ceiling_cuberoot(h**3, E.r**2), ceiling_cuberoot(27*E.r)
    print('p r seed h w t', E.p, E.r, 1803329, h, w, t)
    names = 'hits draws successes inspected entered neutral madds scales'.split()
    methods = {x: Counter() for x in ('first', 'reuse', 'all')}
    audit = Counter()
    peak = 0
    for i in range(6):
        tab = build(E, h, w, rng)
        audit['setup_additions'] += tab.adds
        audit['setup_coefficients'] += tab.d*tab.rows
        print('slot sizes, table rows, covered, max fiber', tab.sizes, tab.rows, len(tab.fibers),
              max(map(len, tab.fibers.values())))
        for _ in range(32):
            seq = rng.choices(E.points, k=t)
            audit['streams_with_repeated_values'] += len(set(seq)) != t
            obs = triples(tab, seq)
            peak = max(peak, obs.pop('peak_bucket', 0))
            audit.update(obs)
            results = {}
            for method in methods:
                results[method] = run(tab, seq, method)
                methods[method].update(dict(zip(names, results[method], strict=True)))
            for method in ('first', 'reuse'):
                assert results['all'][0] >= results[method][0]
                assert results['all'][1] <= results[method][1]
            assert not obs['support_3'] or results['all'][0]
    for method, counts in methods.items():
        print(method, dict(counts))
    print('diagnostic', dict(audit), 'max bucket', peak)
    print('paired twelve-row circuits on three tags by active tags',
          [(i, audit['support_'+str(i)]) for i in range(4)])


if __name__ == '__main__':
    main()
