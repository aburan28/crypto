"""Fresh matched public targets. The table is explicit and diagnostic."""
from collections import Counter, defaultdict
from fractions import Fraction
from random import Random
from common import Curve, Pool, factor, hashed, overlap, run, threshold


def main():
    E = Curve(3329,3,17,3407)
    H,K,m = 8209,256,3
    rng = Random(2103329)
    builds,streams,cap = 16,16,61
    modes = [('fixed',2,True),('chain',2,False),('layer',4,False)]
    stats = defaultdict(Counter)
    print('p r m K H builds streams cap rng',E.p,E.r,m,K,H,builds,streams,cap,2103329)
    print('build mode n rows sum_K2 sum_H multi_targets max_K first_hits all_hits all_draws')
    for j in range(builds):
        seed = [(rng.randrange(1,H),rng.randrange(H)) for _ in range(K)]
        draws = [[rng.choice(E.points) for _ in range(cap)] for _ in range(streams)]
        for name,t,fixed in modes:
            F = Fraction(1) if fixed else factor(m,t)
            w = threshold(E.r,E.r,m,H,F)
            pts,buckets = hashed(E,seed,H,w)
            table = Pool(E,pts,buckets,m,t,fixed)
            K2 = sum(len(v)**2 for v in table.fibers.values())
            h = sum(overlap(v) for v in table.fibers.values())
            multi = sum(len(v)>1 for v in table.fibers.values())
            maximum = max(map(len,table.fibers.values()),default=0)
            results = {}
            for policy in ('first','all'):
                bydraw = [run(table,stream,policy) for stream in draws]
                totals = list(map(sum,zip(*bydraw,strict=True)))
                results[policy] = bydraw
                box = stats[name,policy]
                box.update(dict(zip(('hits','draws','nonempty','tried','entered','neutral',
                                     'madds','scales'),totals,strict=True)))
                box.update(n=len(pts),rows=table.rows,K2=K2,H=h,multi=multi,
                           covered=len(table.fibers),rank=table.rank,cold_adds=streams*table.adds,
                           failed=streams-totals[0])
            a,b = results['first'],results['all']
            assert all(i[0]<=k[0] and k[1]<=i[1] for i,k in zip(a,b))
            stats[name,'all'].update(earlier=sum(k[1]<i[1] for i,k in zip(a,b)))
            print(j,name,table.d,table.rows,K2,h,multi,maximum,
                  sum(x[0] for x in a),sum(x[0] for x in b),sum(x[1] for x in b))
        E.plus.cache_clear()
    for label,box in stats.items():
        print(*label,*[f'{k}={v}' for k,v in box.items()])
        usable = box['hits']*(1-1/E.r)
        print('E_K E_K2 E_H draws_per_usable cold_adds_per_usable',
              *(f'{box[k]/builds/E.r:.6f}' for k in ('rows','K2','H')),
              f"{box['draws']/usable:.3f}",f"{box['cold_adds']/usable:.1f}")


if __name__ == '__main__':
    main()
