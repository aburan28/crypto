"""Independent fixed character and local sign calculations."""
from itertools import product
from ast import literal_eval
from pathlib import Path


def rank(rows):
    images = {0}
    for row in rows:
        images |= {row ^ x for x in images}
    return len(images).bit_length()-1


def signs(p):
    roots = [x for x in range(p) if (x**3+x+9) % p == 0]
    squares = {x*x % p for x in range(p)}
    if len(roots) not in (0, 1, 3):
        raise ValueError("bad reduction")
    bits = [sum(1 << i for i, x in enumerate(roots) if (u-x) % p not in squares)
            for u in (0, 8)]
    return {0: 0, 1: 1, 3: 2}[len(roots)], rank(bits)


lines = Path(__file__).with_name("certified.log").read_text().splitlines()
if len(lines) != 4:
    raise ValueError(lines)
for line, p in zip(lines, (17, 73, 97, 257)):
    prime, orders, matrix, ideal, gp = line.split("|")
    rows = [literal_eval("["+row+"]") for row in matrix[1:-1].split(";")]
    n = sum(x % 2 == 0 for x in literal_eval(orders))
    if int(prime) != p or n != len(rows):
        raise ValueError(line)
    fixed = sum(all(sum(x*r[j] for x, r in zip(u, rows))%2 == u[j]
                    for j in range(n)) for u in product(range(2), repeat=n))
    m, a = signs(p)
    lower, upper, lost = literal_eval(gp)
    s = upper+lost
    if fixed != 2**(3+m-a) or not (2-a <= s <= 2+m-2*a) or s%2 != m%2:
        raise ValueError((p, m, a, s, fixed))
    if p == 73 and (a != 1 or s <= 2+m-2*2):
        raise ValueError("dependent rows counted twice")
    if p == 97 and fixed == 2**(4+m-a):
        raise ValueError("extra valuation at 7")
    print(p, "m,a,fixed,Selmer,rank", m, a, fixed.bit_length()-1, s, lower)

if sum(rank([x,y]) == 2 for x,y in product(range(4),repeat=2)) != 6:
    raise ValueError("binary signatures")
