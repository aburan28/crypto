"""Independent tests of local and global quadratic network semantics."""
from itertools import product
from random import Random
from bank import Bank, Curve, Joint, normalized, code, bit
from test_joint import truth


class Three:
    # Abstract group of order three. p is just a sentinel for the code helper.
    bits = p = 1
    points = [None, (0,0), (0,1)]
    def plus(self, a, b):
        return self.points[(self.points.index(a)+self.points.index(b))%3]


def wire_truth():
    # A bitset represents the entire 2^E-row truth table of all wires.
    E = Three()
    weights = [E.points[i] for i in (1,1,2)]
    for d in (1,3):
        v = Bank(E, weights, d, 1, True)
        v.compile()
        n = len(v.edges)
        all_rows = (1 << (1 << n))-1
        columns = []
        for i in range(n):
            length = 1 << i
            if length < 8:
                columns.append(int.from_bytes(bytes([170,204,240][i:i+1])*(1 << (n-3)), 'little'))
            else:
                columns.append(int.from_bytes((bytes(length//8)+b'\xff'*(length//8))*
                                              (1 << (n-i-1)), 'little'))
        live = all_rows
        for node, ids in v.ports.items():
            valid = 0
            for bits in product(range(2), repeat=len(ids)):
                if v.local(node,bits):
                    pattern = all_rows
                    for x,i in zip(bits,ids):
                        pattern &= columns[i] if x else ~columns[i]
                    valid |= pattern
            live &= valid
        pairs = 0
        for z,y in product(range(8),range(4)):
            rows = live
            for j in range(5):
                rows &= columns[j] if bit(z | (y<<3),j) else ~columns[j]
            ntrue = rows.bit_count()
            assert ntrue == int(v.accept(z,y))
            pairs += ntrue
            x = (bit(z,0)+bit(z,1)-bit(z,2))%3
            if d == 3:
                assert ntrue == (y == [2,0,1][x])
        print('order 3 wire check width', d, 'assignments', 1 << n, 'accepted', pairs)


def tiny():
    E = Curve(7,1,1,5)
    B,H = 3,4
    for mode in (False, True):
        for d in (1,2,3):
            extra = exact = ports = 0
            for coeff in product(range(5),repeat=B):
                v = Bank(E, [E.points[j] for j in coeff], d, H, mode)
                v.compile()
                total = 0
                for z in range(8):
                    assert v.transform(v.transform(z),True) == z
                    expected = code(E,E.points[sum(a*bit(z,i) for i,a in enumerate(coeff))%5])
                    assert v.accept(z,expected)
                    n = 0
                    for y in range(16):
                        assert v.target(z,v.target(z,y),True) == y
                        n += v.accept(z,y)
                    assert n == v.multiplicity(z)
                    total += n
                extra += total-8
                exact += total == 8
                if d == B:
                    for i,key,value in product(range(H),range(8),range(2)):
                        assert v.direct(i,key,value) == (value in v.tables[i][key])
                        ports += 1
            if d == B:
                assert extra == 0 and exact == 125
            print('order 5 all 125 weights, mixed', mode, 'width',d,'extra pairs',extra,
                  'exact instances',exact,'direct terminal cases',ports)


def signed(E, sizes, panel, options):
    results = [[0]*7 for _ in options]
    shapes = {}
    for f in panel:
        net = Joint(E, [(E.points[i],E.points[j]) for i,j in zip(f[::2],f[1::2])], sizes)
        B = net.B
        W,T = normalized(net)
        y = code(E,T)
        correct = truth(sizes,f,E.r)
        true_rows = {i for i in range(1 << B) if net.decode(i) in correct}
        assert len(true_rows) == len(correct) == net.exact_count()
        for record,(d,g,mode) in zip(results,options):
            v = Bank(E,W,d,g,mode)
            v.compile()
            shapes[d,g,mode] = (len(v.edges),v.degree,v.hidden)
            accepted = {z for z in range(1 << B) if v.accept(z,y)}
            assert true_rows <= accepted
            strings = sum(v.multiplicity(z) for z in range(1 << B))
            if d == B:
                assert accepted == true_rows and strings == (1 << B)
                assert v.extract(y) == min(true_rows,default=None)
            for i, n in enumerate((1,len(true_rows),bool(true_rows),len(accepted)-len(true_rows),
                                   strings-(1 << B),strings == (1 << B),bool(accepted-true_rows))):
                record[i] += n
    print('p',E.p,'B',B,'width groups mixed | E degree internal | trials true hits extra_at_T extra_all exact polluted')
    for key,row in zip(options,results):
        print(*key,'|',*shapes[key],'|',*row)
    return results


def panel(params,seed,trials):
    E = Curve(*params)
    B, H = E.r.bit_length(), E.bits+1
    rng = Random(seed)
    sizes = (2 if B%2 else 1,)+(2,)*(B//2)
    rows = [tuple(rng.randrange(E.r) for _ in range(2*len(sizes))) for _ in range(trials)]
    options = [(d,H,mode) for d in (5,B-1) for mode in (False,True)] + [(B,3,True)]
    records = signed(E,sizes,rows,options)
    assert all(rec[3] > 0 for rec in records[:2])
    assert records[-1][5] == trials
    return E,rows


if __name__ == '__main__':
    wire_truth()
    tiny()
    E = Curve(7,1,1,5)
    signed(E,(2,2),product(range(5),repeat=4),[(1,4,True),(2,4,True),(3,3,True)])
    signed(E,(2,2,2,2),[(0,)*8,(1,)+(0,)*7,(1,)*8,(0,1,0,4,0,1,0,4)],
           [(5,4,False),(5,4,True),(7,3,True)])
    panel((1279,3,8,1291),1401279,6)
    panel((2017,3,2,2027),1402017,6)
