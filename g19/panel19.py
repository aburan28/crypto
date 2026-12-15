"""Paired synthetic streams. No scalar extraction, challenge inputs or private data."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from random import Random
import sys
from weighted import Table, Curve, key, run, hashed, threshold, rank
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g16'))
from panel import build, ceiling_cuberoot


def main():
    E = Curve(3329, 3, 17, 3407)
    seed, K, h = 1903329, 256, 8209
    rng, ref = Random(seed), Random(seed+1)
    w = threshold(E.r, 3, h)
    inflated = threshold(E.r, 3, h, 6)
    cap = ceiling_cuberoot(64*E.r)
    counts, work, peak = {}, {}, Counter()
    print('p r seed K h w inflated cap streams', E.p, E.r, seed, K, h, w, inflated, cap, 12*16)
    print('shared sizes, occupied buckets, ordered with different buckets, full tuples, rank, support, max fiber, random weights')
    for i in range(12):
        seeds = [(rng.randrange(1, h), rng.randrange(h)) for _ in range(K)]
        pts, colors = hashed(E, seeds, h, w)
        big, more = hashed(E, seeds, h, inflated)
        scalar = tuple(rng.randrange(E.r) for _ in range(3))
        seqs = [rng.choices(E.points, k=cap) for _ in range(16)]
        modes = [('equal', (1,1,1)), ('two', (1,1,2)), ('binary', (1,2,4)),
                 ('linear', (1,2,3)), ('random', scalar),
                 ('random_full', scalar), ('binary_full', (1,2,4)),
                 ('inflated_equal', (1,1,1)), ('separate', None)]
        for label, weights in modes:
            if weights is None:
                tab = build(E, h, w, ref)
                tab.rank = rank((v for vs in tab.fibers.values() for v in vs), E.r)
                tab.ordered = tab.rows
            else:
                chosen, buckets = (big, more) if label == 'inflated_equal' else (pts, colors)
                tab = Table(E, chosen, buckets, weights, not label.endswith('_full'))
            if label == 'binary':
                print(i, tab.d, len(set(colors)), tab.ordered, tab.d**3, tab.rank, len(tab.fibers),
                      max(map(len, tab.fibers.values()), default=0), scalar)
            c = counts.setdefault(label, Counter())
            c.update(dict(size=tab.d, rank=tab.rank, ordered=tab.ordered, rows=tab.rows,
                          covered=len(tab.fibers), coeff=tab.d*tab.rows, adds=tab.adds))
            peak[label] = max(peak[label], tab.d*tab.rows)
            for seq in seqs:
                first = run(tab, seq, 'first')
                results = [('first', first)]
                if label in ('binary', 'equal'):
                    all_rows = run(tab, seq, 'all')
                    assert all_rows[0] >= first[0] and all_rows[1] <= first[1]
                    results.append(('all', all_rows))
                for name, obs in results:
                    a = work.setdefault((label, name), Counter())
                    keys = 'hits draws nonempty inspected entered neutral madds scales'.split()
                    a.update(dict(zip(keys, obs, strict=True)))
    print('setup sums across 12 tables: size rank ordered rows covered coeff adds peak_coeff')
    for k, c in counts.items():
        print(k, *c.values(), peak[k])
    print('policy totals: hits draws nonempty inspected entered neutral madds scales draws_per_usable setups_per_usable_adds')
    for k, c in work.items():
        hits = F(c['hits']*(E.r-1), E.r)
        cost = [round(float(z/hits), 3) if hits else 'undefined'
                for z in (c['draws'], counts[k[0]]['adds']*16)]
        print(*k, *c.values(), *cost)


if __name__ == '__main__':
    main()
