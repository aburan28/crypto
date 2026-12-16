"""Strongest conjunction of individually valid degree-two equations on small graphs."""
from itertools import product
from random import Random
from bank import Bank, Curve, Joint, normalized, code, bit


def lift(x,m):
    vals = x
    pos = m
    for i in range(1,m):
        if bit(x,i):
            vals |= (x & ((1 << i)-1)) << pos
        pos += i
    return vals


def reduce_word(x,pivots):
    while x:
        k = x.bit_length()
        if k not in pivots:
            break
        x ^= pivots[k]
    return x


def hull(pairs, y_of_z, width):
    # The annihilator of the affine span contains exactly the valid equations.
    rows = [pairs(z,y) for z,y in enumerate(y_of_z)]
    origin = rows[0]
    pivots = {}
    for row in rows[1:]:
        x = reduce_word(row ^ origin,pivots)
        if x:
            pivots[x.bit_length()] = x
    assert all(reduce_word(row ^ origin,pivots)==0 for row in rows)
    assert len(pivots) <= width
    return len(pivots), lambda z,y: not reduce_word(pairs(z,y)^origin,pivots)


def experiment(E, weights, name, check_all):
    B, H = E.r.bit_length(), E.bits+1
    K = B*(B+1)//2
    M = B+H
    exact = extra = empty = count = 0
    ranks = []
    for w in weights:
        count += 1
        true = [code(E,E.points[sum(a*bit(z,i) for i,a in enumerate(w)) % E.r]) for z in range(1 << B)]
        if name == 'joint':
            f = lambda z,y: lift(z | (y << B), M)
            width = M*(M+1)//2
        else:
            v = Bank(E,[E.points[a] for a in w],1,H,name=='mixed')
            f = lambda z,y: lift(z,B) | (v.target(z,y) << K)
            width = K+H
        rank,accept = hull(f,true,width)
        ranks.append(rank)
        empty += rank==width
        if check_all:
            false = sum(accept(z,y) for z in range(1 << B) for y in range(1 << H))-len(true)
            exact += false==0
            extra += false
            if B==3:
                # All odd subsets give an independent enumeration of the hull.
                span = {f(0,true[0])}
                for z,y in enumerate(true[1:],1):
                    span |= {v ^ f(0,true[0]) ^ f(z,y) for v in span}
                assert len(span)==1 << rank
                assert all(accept(z,y)==(f(z,y) in span)
                           for z,y in product(range(8),range(16)))
        else:
            assert rank == width
    print('p',E.p,name,'graphs',count,'dimension',width,'rank',min(ranks),max(ranks),
          'no equations',empty, 'exact/false '+str((exact,extra)) if check_all else 'all pairs allowed')


def main():
    for params in [(7,1,1,5),(11,1,6,13),(19,2,9,23),(3329,3,17,3407)]:
        E = Curve(*params)
        B = E.r.bit_length()
        if E.r==5:
            W = list(product(range(5),repeat=3))
        elif E.p==3329:
            # Reproduce the held-out weights from the signed panel.
            rng = Random(1403329)
            W = []
            sizes = (1,)+(2,)*(B//2)
            lookup = {p:i for i,p in enumerate(E.points)}
            for _ in range(6):
                seeds = [(E.points[rng.randrange(E.r)],E.points[rng.randrange(E.r)]) for _ in sizes]
                W.append([lookup[p] for p in normalized(Joint(E,seeds,sizes))[0]])
        else:
            rng = Random(14000+E.r)
            W = [tuple(rng.randrange(E.r) for j in range(B)) for _ in range(32)]
        for name in ('separate','mixed','joint'):
            experiment(E,W,name,B<=5)


if __name__ == '__main__':
    main()
