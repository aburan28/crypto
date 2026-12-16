"""Held-out curves, terminal affine hulls and bit-level cost accounting."""
from network_tests import panel
from bank import Bank, Joint, normalized, code, pack, bit


def dimension(rows):
    # Binary affine dimension of a nonempty set of integers.
    origin = next(iter(rows))
    basis = {}
    for x in rows:
        v = x ^ origin
        while v:
            pivot = v.bit_length()
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    return len(basis)


def table_audit(v):
    all_full = True
    full_span = True
    for i,(t,data) in enumerate(zip(v.parts,v.tables)):
        bits = v.d+len(t)
        rows = [u+(a << v.d) for u,values in data.items() for a in values]
        full_span &= dimension(rows) == bits
        all_full &= len(rows) == (1 << bits)
    return full_span,all_full


def layout():
    class Stub:
        p = 1
        bits = 256
    for d,g in [(5,257),(256,3),(256,257)]:
        v = Bank(Stub(),[None]*256,d,g,True)
        assert len(v.edges)**9 >= v.degree**10
        assert all((('fan',j),('test',i)) in v.edges for i in range(3) for j in range(2,5))
        print('layout only B=256 width',d,'groups',g,'E',len(v.edges),
              'degree',v.degree,'internal',v.hidden)


def main():
    E, rows = panel((3329,3,17,3407),1403329,6)
    B,H = E.r.bit_length(),E.bits+1
    sizes = (1,)+(2,)*(B//2)
    scalar = {p:i for i,p in enumerate(E.points)}
    for k,f in enumerate(rows):
        net = Joint(E,[(E.points[i],E.points[j]) for i,j in zip(f[::2],f[1::2])],sizes)
        W,T = normalized(net)
        exact = Bank(E,W,B,3,True)
        exact.compile()
        narrow = Bank(E,W,B-1,H,True)
        narrow.compile()
        sparse = Bank(E,W,5,H,True)
        sparse.compile()
        assert table_audit(exact) == table_audit(narrow) == (True,False)
        assert table_audit(sparse) == (True,True)
        assert exact.extract(code(E,T)) == net.first()
        if k < 2:
            # Compare every valid normalized row and every input key with a
            # fresh scalar oracle. Perturb each output bit in the direct test.
            for z in range(1 << B):
                i = sum(scalar[w]*bit(z,j) for j,w in enumerate(W)) % E.r
                y = code(E,E.points[i])
                assert exact.accept(z,y) and exact.multiplicity(z) == 1
                v = exact.target(z,y)
                for j,t in enumerate(exact.parts):
                    key = pack(exact.transform(z),exact.windows[j])
                    value = pack(v,t)
                    assert exact.direct(j,key,value)
                    for h in range(len(t)):
                        assert not exact.direct(j,key,value ^ (1 << h))
    print('6/6 mixed full and B-1 banks, all terminal hulls full. Free ports',
          B-2+H-1, 'before nonlinear tests. Width 5 tables universal.')
    print('held-out direct terminals valid',2*(1 << B)*3,'single-bit corruptions',2*(1 << B)*H)


if __name__ == '__main__':
    layout()
    main()
