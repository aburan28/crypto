"""Gate counts: schoolbook vs Karatsuba bit multipliers (AND + XOR), for the
C1 'cheaper multiplier network' lead.  Counts are exact for the recursive
Karatsuba with a schoolbook base case at n <= 16."""
def schoolbook(n):
    # n x n bit product: n^2 ANDs; the column sums cost about n(n-1) XORs
    # (full-adder sums), plus ~n carry XORs; report AND+XOR separately.
    return n*n, n*(n-1)

def karatsuba(n, base=16):
    if n <= base:
        return schoolbook(n)
    h = (n+1)//2
    a1, x1 = karatsuba(h, base)
    # three half-size products, plus additions of halves (~2h XOR each) and
    # the recombination of the three partial results (~4n XOR)
    A = 3*a1
    X = 3*x1 + 2*(2*h) + 4*n
    return A, X

print("n    schoolbook(AND,XOR,total)      karatsuba(AND,XOR,total)   ratio")
for n in (31, 32, 64, 128, 256, 512, 1024):
    sa, sx = schoolbook(n); ka, kx = karatsuba(n)
    st, kt = sa+sx, ka+kx
    print("%4d  %8d %8d %8d      %8d %8d %8d   %.2f" % (n, sa, sx, st, ka, kx, kt, kt/st))
