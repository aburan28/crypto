"""Sliced wiring relation and deterministic corruption checks."""
from fractions import Fraction
from math import ceil
from families import controls, evaluate, factor, plan, structure, threshold, weights
from panel20 import Curve


def local(m,t,c,words):
    try:
        gates = plan(m,t,c)
    except ValueError:
        return False
    g = len(gates)
    # One slice of every source, then all operands, then the pinned target.
    assert len(words) == m+3*g+1
    return (words[-1]==words[m+g-1] and
            all(words[i]==words[m+g+j] for j,i in enumerate(sum(gates,()))))


def audit():
    E = Curve(5,2,1,7)
    print('m t schedules slices trials source_operand_output_flips invalid_controls')
    for m,t in ((3,0),(3,2),(3,4),(4,4),(4,6),(7,2)):
        z = m.bit_length()
        trials = flips = invalid = count = 0
        for c in controls(m,t):
            count += 1
            gates = plan(m,t,c)
            a = weights(m,t,c)
            inp = [(3*i+1)%E.r for i in range(m)]
            points = evaluate([E.points[j] for j in inp],gates,E.plus)
            y = E.points[sum(v*j for v,j in zip(a,inp))%E.r]
            assert points[-1] == y
            codes = [E.code(P) for P in points]
            assert all(E.add_gate(codes[i],codes[j],codes[m+s])
                       for s,(i,j) in enumerate(gates))
            words = codes+[codes[i] for i in sum(gates,())]+[E.code(y)]
            for k in range(0,E.H,z):
                h = min(E.H-k,z)
                slices = [(x >> k) % (1<<h) for x in words]
                assert local(m,t,c,slices)
                trials += 1
                for j in range(len(words)):
                    for bit in range(h):
                        slices[j] ^= 1 << bit
                        assert not local(m,t,c,slices)
                        flips += 1
                        slices[j] ^= 1 << bit
                for j in range(len(c)):
                    bad = c[:j]+(m,)+c[j+1:]
                    assert not local(m,t,bad,slices)
                    invalid += 1
        print(m,t,count,ceil(E.H/z),trials,flips,invalid)
    for bad in ((0,0,0,1,1),(0,1,0,1,3),(1,0,0,1,2),(0,1,0)):
        assert not local(3,4,bad,[])


def envelopes():
    print('arithmetic only, r and H are size proxies')
    print('m t g ceil_log2_F bits_floor_L bits_draw_cap router_ports incidence_per_mb')
    for m in (8,32,128,512):
        b = 64*m
        r,H = 1 << b, 1 << (b+2)
        for t in (0,m//2,m-1,2*m-2,3*m-3):
            g = m-1+t
            f = factor(m,t)
            w = threshold(r,r,m,H,f)
            assert (w-1)**m*f < 4**m*r <= w**m*f
            L = Fraction(r*w,H)
            x = L**m*f/r
            n = ceil((1+Fraction(1,m))*L)
            assert 1 <= x < 2
            cap = ceil(3200*(n+1)/x)
            z = m.bit_length()
            sizes,tails = structure(m,t)
            ctrl = z*(len(sizes)-1+sum(tails))
            ports = (m+3*g+1)*z+ctrl
            incidence = (m+3*g+1)*(2*b+1)+ctrl*ceil((2*b+1)/z)
            assert ports**10 <= (64*m*b)**9 and incidence <= 40*m*b
            # Above the conservative coverage threshold check the cap loss.
            if L >= 64*m*m+1:
                assert x <= n**m*f/r and (Fraction(n,1)/L)**m * Fraction(128,127) < 4
                assert Fraction(m*m,2*n) <= Fraction(1,128)
                assert Fraction(1,8)-Fraction(1,20)-Fraction(m*m,L)>Fraction(1,20)
            else:
                print('small A outside proof',m,t)
            if f >= 1:
                logf = ((f.numerator-1)//f.denominator).bit_length()
            else:
                logf = 1-(f.denominator//f.numerator).bit_length()
            assert Fraction(2)**(logf-1) < f <= Fraction(2)**logf
            print(m,t,g,logf,
                  int(L).bit_length(),cap.bit_length(),ports,f'{incidence/(m*b):.3f}')


if __name__ == '__main__':
    audit()
    envelopes()
