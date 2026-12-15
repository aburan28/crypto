"""Exhaustive wire, coordinate and signed-index checks for G13."""
from collections import Counter
from itertools import product
from random import Random
from windows import Windows, Curve, Joint, code, normalized, change, undo
from test_joint import truth


def raw():
    # The order-five fixture, one address bit, two full parity layers.
    E = Curve(7, 1, 1, 5)
    w = Windows(1, 4, 1, 2)
    n = 0
    for weight in E.points:
        w.compile(E, [weight])
        counts = Counter()
        for assignment in range(1 << w.edges):
            for node, wires in w.ports.items():
                if not w.vertex(node, [(assignment >> i) & 1 for i in wires]):
                    break
            else:
                z = (assignment >> w.ports['pin', 'z', 0][0]) & 1
                y = sum(((assignment >> w.ports['pin', 'y', j][0]) & 1) << j for j in range(w.H))
                counts[z, y] += 1
            n += 1
        assert counts == Counter({(0, 14): 1, (1, code(E, weight)): 1})
    print('wire enumeration', n, 'wires', w.edges, 'hidden', w.hidden, 'unique extensions')


def tiny():
    E = Curve(7, 1, 1, 5)
    B, H = 3, 4
    false, exact, direct = Counter(), Counter(), 0
    for scalars in product(range(E.r), repeat=B):
        weights = [E.points[i] for i in scalars]
        oracle = [code(E, E.points[sum(a for j, a in enumerate(scalars) if z >> j & 1) % E.r])
                  for z in range(1 << B)]
        for d in range(1, B+1):
            v = Windows(B, H, d, H)
            v.compile(E, weights)
            extra = 0
            for z, point in enumerate(oracle):
                assert v.contract(z, point)
                n = sum(v.contract(z, y) for y in range(1 << H))
                assert n == v.multiplicity(z)
                extra += n - 1
            false[d] += extra
            exact[d] += extra == 0
            if d == B:
                assert not extra
                for i, table in enumerate(v.allowed):
                    for key, value in product(range(1 << d), range(2)):
                        assert v.direct(E, weights, i, key, value) == (value in table[key])
                        direct += 1
    assert exact[1] and exact[1] < 125 and exact[B] == 125
    print('125 weight vectors, all 48000 input pairs, exact by width', sorted(exact.items()),
          'false pairs', sorted(false.items()), 'direct ports', direct)


def signed(curve, sizes, panel, widths, g=None):
    E, r, H = curve, curve.r, curve.bits+1
    g = g or H
    results = {d: [0]*6 for d in widths}
    shapes = {}
    for f in panel:
        net = Joint(E, [(E.points[i], E.points[j]) for i,j in zip(f[::2], f[1::2])], sizes)
        B = net.B
        weights, target = normalized(net)
        y = code(E, target)
        correct = truth(sizes, f, r)
        expected = {z for z in range(1 << B) if net.decode(z) in correct}
        assert len(expected) == len(correct) == net.exact_count()
        for d in widths:
            v = Windows(B, H, d, g)
            assert v.nonplanar_certificate() == (d >= 5 and g >= 3)
            v.compile(E, weights)
            shapes[d] = (v.edges, v.degree, v.hidden)
            accepted = {z for z in range(1 << B) if v.contract(z, y)}
            assert expected <= accepted
            total = sum(v.multiplicity(z) for z in range(1 << B))
            if d == B:
                assert expected == accepted and total == 1 << B
                assert v.extract(y) == min(expected, default=None)
            record = results[d]
            for i, a in enumerate((1, len(correct), len(accepted)-len(correct),
                                   total-(1 << B), total == (1 << B), bool(correct))):
                record[i] += a
    for d, record in results.items():
        print('signed p B g d', E.p, B, g, d, 'E degree hidden', shapes[d],
              'trials true extra_at_T extra_all_bits exact hits', *record)
    return results


def panel(params, seed, trials, sizes=None):
    E = Curve(*params)
    B = E.r.bit_length()
    sizes = sizes or (2 if B % 2 else 1,) + (2,) * (B//2)
    rng = Random(seed)
    rows = [tuple(rng.randrange(E.r) for _ in range(2*len(sizes))) for _ in range(trials)]
    w = signed(E, sizes, rows, [5, B-1, B])
    assert w[5][2] and not w[B][2] and w[B][4] == trials
    return E, rows


def controls():
    E = Curve(7, 1, 1, 5)
    signed(E, (2,2), product(range(5), repeat=4), (1,2,3), 3)
    signed(E, (2,2,2,2), [(0,)*8, (1,)+(0,)*7, (1,)*8, (0,1,0,4,0,1,0,4)], (5,7), 3)
    for n in range(1, 14):
        assert all(undo(change(z, n), n) == z for z in range(1 << n))
    print('basis inversion through 13 bits and collapsed, repeated, opposite inputs checked')


if __name__ == '__main__':
    raw()
    tiny()
    controls()
    panel((1279, 3, 8, 1291), 1301279, 6)
    panel((2017, 3, 2, 2027), 1302017, 6)
