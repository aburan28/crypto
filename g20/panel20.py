"""Matched public toy table experiment. No private labels or logarithms."""
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
from random import Random
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g19'))
from weighted import Curve, hashed, merged, netrank, rank, run, key
from families import controls, evaluate, factor, plan, threshold, weights


class Pool:
    def __init__(self, E, pts, colors, m, t, fixed=False):
        from itertools import permutations
        self.E, self.d = E, len(pts)
        self.fibers = defaultdict(list)
        self.adds = self.rows = self.visits = 0
        seen = set()
        for ctrl in controls(m,t):
            a = weights(m,t,ctrl)
            if fixed and a != tuple(range(1,m+1)):
                continue
            assert 0 < a[0] and a[-1] < E.r
            gates = plan(m,t,ctrl)
            for indices in permutations(range(self.d), m):
                self.visits += 1
                cs = [colors[j] for j in indices]
                if len(set(cs)) < m:
                    continue
                if any(a[i] == a[i-1] and cs[i] < cs[i-1] for i in range(1,m)):
                    continue
                row = merged(indices,a,self.d,E.r)
                assert row not in seen
                seen.add(row)
                y = evaluate([E.points[pts[j]] for j in indices],gates,E.plus)[-1]
                assert y == E.points[sum(i*c for i,c in zip(pts,row)) % E.r]
                self.fibers[y].append(row)
                self.rows += 1
                self.adds += len(gates)
        self.rank = rank(sorted(seen),E.r)
        assert self.rank <= self.d


def panel():
    E = Curve(3329,3,17,3407)
    H, K, m = 8209, 256, 3
    assert all(H%i for i in range(2,isqrt(H)+1))
    rng = Random(2003329)
    builds, streams, cap = 16, 16, 61
    modes = [('fixed',2,True),('chain',2,False),('layer',4,False)]
    rates = {}
    totals = defaultdict(Counter)
    print('p r K H m builds streams cap seed',E.p,E.r,K,H,m,builds,streams,cap,2003329)
    for label,t,fixed in modes:
        F = Fraction(1) if fixed else factor(m,t)
        w = threshold(E.r,E.r,m,H,F)
        L = Fraction(w*E.r,H)
        x = L**m*F/E.r
        rates[label] = w
        print(label,'factor threshold L x',F,w,f'{float(L):.5f}',f'{float(x):.5f}')
    print('build label n occupied visits rows covered rank adds first_hits first_draws')
    for j in range(builds):
        seed = [(rng.randrange(1,H),rng.randrange(H)) for _ in range(K)]
        seqs = [[rng.choice(E.points) for _ in range(cap)] for _ in range(streams)]
        previous = set(range(E.r))
        for label,t,fixed in modes:
            w = rates[label]
            pts, colors = hashed(E,seed,H,w)
            assert previous >= set(pts)
            previous = set(pts)
            pool = Pool(E,pts,colors,m,t,fixed)
            assert pool.rank == (len(pts) if len(set(colors)) >= m else 0)
            for policy in ('first','all'):
                res = list(zip(*(run(pool,seq,policy) for seq in seqs),strict=True))
                sums = [sum(col) for col in res]
                if policy == 'first':
                    print(j,label,len(pts),len(set(colors)),pool.visits,pool.rows,
                          len(pool.fibers),pool.rank,pool.adds,*sums[:2])
                box = totals[label,policy]
                box.update(dict(zip(('hits','draws','nonempty','tried','entered','neutral',
                                     'madds','scales'),sums,strict=True)))
                box.update(n=len(pts),visits=pool.visits,rows=pool.rows,covered=len(pool.fibers),
                           rank=pool.rank,adds=pool.adds,cold_adds=pool.adds*streams,
                           failed=streams-sums[0])
        E.plus.cache_clear()
    print('totals with one setup per build except cold_adds with one setup per stream')
    for name,box in totals.items():
        print(*name,*[f'{k}={v}' for k,v in box.items()])
        hit = box['hits']*(1-1/E.r)
        print('mean_n coverage draws_per_usable cold_setup_adds_per_usable',
              f"{box['n']/builds:.4f}",f"{box['covered']/builds/E.r:.5f}",
              f"{box['draws']/hit:.3f}",f"{box['cold_adds']/hit:.2f}")


if __name__ == '__main__':
    panel()
