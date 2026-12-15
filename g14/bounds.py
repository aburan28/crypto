"""Exact integer certificates. No curve input or large-body trial involved."""
from math import comb
from fractions import Fraction


def atom_counts(L, k):
    """Extremal constant terms for a product column over k cubes of L vertices."""
    assert k >= 2 and k % 2 == 0
    # Strip the irrelevant complex phase. A Fourier support of size j
    # puts mass 1-j/L at zero and j/(2L) on each of +1 and -1.
    def numeral(j):
        return sum(comb(k, n)*comb(n, n//2)*(2*(L-j))**(k-n)*j**n
                   for n in range(0,k+1,2))
    return max(numeral(1), numeral(L)), (2*L)**k


def ceil_log2(num, den):
    j = num.bit_length()-den.bit_length()
    return j + int(num << max(0, -j) > den << max(0, j))


def single(B, gain, r_min):
    # |h| <= 1+1/r for the centered sign function.
    p = 7*14**B + 128*8**B
    return ceil_log2(p*(r_min+1)**8 << (8*gain), 16**B * r_min**8)


def product_bound(B, L, k, gain, log_family):
    # Union over columns chosen as a basis. Factor 2^(n-j) for dependent rows.
    num, den = atom_counts(L,k)
    n = L*k
    upto = min(B,n-1)
    # Consecutive terms differ by exact rational ratios. Factor out num^(B-upto).
    v = 0
    for j in range(upto+1):
        v = num*v + (comb(B,j)*den**j << (n-j))
    v *= num**(B-upto)
    return ceil_log2(v << (log_family+n*gain), den**B)


if __name__ == '__main__':
    for k in (2,4,6,8,12,16,32,64):
        a,b = atom_counts(8,k)
        print('cube blocks', k, 'atom upper', f'{a/b:.8f}', 'below half', 2*a < b)
    a,b = atom_counts(8,16)
    assert 8*a*a < b*b
    for g in (2,3,4,5,6):
        print('one sign B=256 gain', g, 'log2 tail upper', single(256,g,1 << 255))
    for B in (256,1024,2048,4096,8192,16384):
        print('all output masks B', B, 'k=16 gain', B//256, 'log2 tail upper',
              product_bound(B,8,16,B//256,B+1))
    # Adversarial case. A rank-deficient cube does not force small correlation.
    print('all zero weights, centered sign bias at r=5', Fraction(4,5))
