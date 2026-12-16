"""Public toy tests. Count operations, including failed targets and all setup rows."""
from random import Random
from collections import Counter
from fibers import Curve,Table,slots,run


def check_table(table):
    # Independent coordinate-to-index oracle, kept out of the row selectors.
    E = table.E
    pos = {P:i for i,P in enumerate(E.points)}
    indices = [pos[P] for g in table.groups for P in g]
    seen = set()
    for P,rows in table.fibers.items():
        for a in rows:
            assert a not in seen
            seen.add(a)
            assert sum(i*x for i,x in zip(indices,a)) % E.r == pos[P]
            start = 0
            for n in table.sizes:
                assert sum(abs(x) for x in a[start:start+n])==1
                start += n
    assert len(seen) == table.rows


def panel(params,seed,tau,nseeds=6,nstreams=32):
    E = Curve(*params)
    source, target, tie = (Random(seed+j) for j in range(3))
    policies = ('first','uniform','reuse','all')
    totals = {s:[0]*8 for s in policies}
    wins = Counter()
    adds = entries = word_slots = 0
    print('p r seed tau',E.p,E.r,seed,tau,'streams per seed',nstreams)
    for j in range(nseeds):
        groups,keys = slots(E,3,tau,source)
        table = Table(E,groups,True)
        check_table(table)
        print('seed',j,'widths',table.sizes,'distinct columns by point',
              len({P for g in groups for P in g}),'stored rows',table.rows,
              'covered targets',len(table.fibers),'max fiber',
              max(map(len,table.fibers.values()),default=0))
        adds += table.adds
        entries += table.rows
        word_slots = max(word_slots,table.d*table.rows)
        for i in range(nstreams):
            seq = [E.points[target.randrange(E.r)] for _ in range(4*(table.d+1))]
            batch = {}
            for name in policies:
                result = run(table,seq,name,tie)
                batch[name] = result
                for j,x in enumerate(result):
                    totals[name][j] += x
            for name in policies[:-1]:
                assert batch['all'][1] <= batch[name][1]
                assert batch['all'][0] >= batch[name][0]
            gap = batch['first'][1]-batch['reuse'][1]
            wins['sooner' if gap>0 else 'later' if gap<0 else 'tie'] += 1
    print('setup sums over',nseeds,'seeds: rows',entries,'group additions',adds,
          'peak dense coefficients in table',word_slots)
    print('trials',nseeds*nstreams,'hits attempts nonempty inspected submitted neutral multiply-subtracts scaled-coefficients')
    for name,row in totals.items():
        print(name,*row)
    print('reuse vs first',sorted(wins.items()))
    return totals


if __name__ == '__main__':
    panel((1279,3,8,1291),1501279,11)
    panel((2017,3,2,2027),1502017,13)
