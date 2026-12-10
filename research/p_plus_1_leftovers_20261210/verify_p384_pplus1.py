# Exact verification of the full factorisation of p + 1 for NIST P-384.
# p = 2^384 - 2^128 - 2^96 + 2^32 - 1, so p + 1 = 2^32 (x^11 - x^3 - x^2 + 1) with x = 2^32, and
# x^11 - x^3 - x^2 + 1 = (x - 1)(x + 1)(x^2 + x + 1)(x^7 - x^6 + x^5 + x - 1) over Z.
# Run: python3 -I verify_p384_pplus1.py   (needs sympy and gmpy2)
import json
import gmpy2
import sympy as sp

x = 2**32
p = 2**384 - 2**128 - 2**96 + 2**32 - 1
assert p + 1 == 2**32 * (x - 1) * (x + 1) * (x * x + x + 1) * (x**7 - x**6 + x**5 + x - 1)
assert sp.isprime(p) and gmpy2.is_prime(p, 50)
t = sp.symbols("t")
fl = sp.factor_list(t**11 - t**3 - t**2 + 1)[1]
assert sorted(sp.degree(f, t) for f, _ in fl) == [1, 1, 2, 7], fl  # the integer polynomial factorisation

parts = {"x-1": x - 1, "x+1": x + 1, "x^2+x+1": x * x + x + 1, "x^7-x^6+x^5+x-1": x**7 - x**6 + x**5 + x - 1}
facs = {2: 32}
for name, v in parts.items():
    f = sp.factorint(v, limit=2**26)  # trial division to 2^26; what is left must be one prime
    prod = 1
    for q, e in f.items():
        facs[q] = facs.get(q, 0) + e
        prod *= q**e
    assert prod == v, (name, "not fully factored below 2^26 plus one prime")
prod = 1
for q, e in facs.items():
    prod *= q**e
assert prod == p + 1
for q in facs:
    assert gmpy2.is_prime(q, 50) and sp.isprime(q), q
big = max(facs)
out = {
    "p": str(p),
    "identity": "p+1 = 2^32 (x-1)(x+1)(x^2+x+1)(x^7-x^6+x^5+x-1), x = 2^32",
    "factors": {str(q): e for q, e in sorted(facs.items())},
    "largest_prime": str(big),
    "largest_prime_bits": big.bit_length(),
    "smooth_part_bits": ((p + 1) // big).bit_length(),
    "primality": "every factor below 2^26 is certain; the 188-bit factor passes BPSW (sympy) and 50 Miller-Rabin rounds (gmpy2) but is not proven prime",
}
print(json.dumps(out, indent=1))
