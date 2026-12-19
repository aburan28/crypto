from itertools import product


def square(x):
    a, b, c = x
    return tuple(t % 4 for t in (a*a-18*b*c, 2*a*b-2*b*c-9*c*c, b*b+2*a*c-c*c))


squares = {square(x) for x in product(range(4), repeat=3)}
if (0, 3, 0) in squares or (0, 1, 0) in squares or (0, 0, 1) not in squares:
    raise ValueError("cubic residue test")
if not any(u*u % 8 == (-7) % 8 for u in range(8)) or any(u*u % 8 == 7 for u in range(8)):
    raise ValueError("wrong rational multiplier accepted")
s = {x*x % 11 for x in range(11)}
pairs = [((x-a) % 11 not in s, (x-b) % 11 not in s)
         for x in [0, 8] for a, b in [(4, 6)]]
if pairs != [(True, False), (False, True)]:
    raise ValueError(pairs)
print("64 cubic residues, wrong multiplier and two point signatures checked")
