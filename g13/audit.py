"""Independent finite arithmetic, Walsh transforms and held-out tests."""
from math import comb
import numpy as np
from checks import panel
from windows import Joint, normalized, code, Windows
from spectral import chars
from ranks import counts, tail


def certificate():
    for d, g, edges, degree in [(5,257,3335,7),(256,3,2818,342),(256,257,67842,258)]:
        v = Windows(256,257,d,g)
        assert v.nonplanar_certificate()
        assert (v.edges, v.degree) == (edges, degree)
        assert degree**10 <= edges**9
        print('layout only B=256 d g E degree', d, g, edges, degree)
    # Enumerate rank paths grouped by final rank via formal power series.
    # A path to rank k has k increases. Stays at each rank are consecutive.
    B = 256
    for t, H, gain, loss in [(8, 0, 18, 66), (32, 257, 3, 46), (24, 257, 4, 15)]:
        coeff = [1]+[0]*B
        result = []
        for j in range(t):
            stay = min(2**j, comb(t, t//2))
            for i in range(1, B+1):
                coeff[i] += stay*coeff[i-1]
            result.append(coeff[B-j] << ((t-1)*j))
        assert result == counts(B, t)
        numerator = sum(n*2**(t-j) for j,n in enumerate(result))
        assert numerator << (H+gain*t+loss) <= 1 << (B*(t-1))
        assert tail(B, H, t, gain) <= -loss
        print('B=256 t', t, 'log2 output mask allowance', H,
              'gain', gain, 'failure <= 2^', -loss)
    # For odd r > 2^255. Upper squared correlation from 35 parities.
    assert 2**35 * (1 << 510) < 2**36 * ((1 << 255)-1)**2
    # Check asymptotic coefficient 2^(1+24/64) * central_mass < 1.
    assert 2**11 * comb(24, 12)**8 < 2**(8*23)
    print('35-input parity prediction excluded on the good event, asymptotic coefficient < 1')


def batches(B, H, ys, outputs, block=64):
    r = len(outputs)
    parity = np.array([1-2*(i.bit_count() % 2) for i in range(1 << H)], dtype=np.int64)
    for lo in range(0, 1 << H, block):
        masks = np.arange(lo, min(lo+block, 1 << H))[:, None]
        tab = parity[masks & ys] * r
        tab -= parity[masks & outputs].sum(1)[:, None]
        for j in range(B):
            x = tab.reshape(len(masks), -1, 2, 1 << j)
            p, q = x[:,:,0,:].copy(), x[:,:,1,:].copy()
            x[:,:,0,:], x[:,:,1,:] = p+q, p-q
        yield tab


def holdout():
    E, rows = panel((3329,3,17,3407), 1303329, 6)
    B, H = E.r.bit_length(), E.bits+1
    outputs = [code(E, p) for p in E.points]
    assert len(set(outputs)) == E.r and sum((-1)**(y & 1) for y in outputs) == 1
    # Check the whole transform on the tiny case against direct double sums.
    tiny = [14, 3, 2, 1, 1, 0, 14, 2]
    assert np.vstack(list(batches(3, 4, tiny, [14, 0, 1, 2, 3], 3))).ravel().tolist() == (
        chars(3, tiny, [14, 0, 1, 2, 3], 4))
    indices = {p:i for i,p in enumerate(E.points)}
    for f in rows[:2]:
        sizes = (1,)+(2,)*(B//2)
        net = Joint(E, [(E.points[i], E.points[j]) for i,j in zip(f[::2], f[1::2])], sizes)
        weights, target = normalized(net)
        scalars = [indices[w] for w in weights]
        ys = [outputs[sum(w for i,w in enumerate(scalars) if (z >> i) & 1) % E.r]
              for z in range(1 << B)]
        peak = sign_peak = 0
        for i, table in enumerate(batches(B, H, ys, outputs)):
            peak = max(peak, int(np.max(np.abs(table))))
            if i == 0:
                sign_peak = int(np.max(np.abs(table[1])))
        den = E.r << B
        print('held-out max centered numerator all/sign', peak, sign_peak, 'denominator', den)
        # Independent final control with three target slices.
        v = Windows(B,H,B,3)
        assert v.nonplanar_certificate()
        v.compile(E, weights)
        assert all(v.contract(z, y) and v.multiplicity(z) == 1 for z,y in enumerate(ys))
        assert v.extract(code(E,target)) == net.first()
        print('three-slice exact control E degree hidden', v.edges, v.degree, v.hidden)


if __name__ == '__main__':
    certificate()
    holdout()
