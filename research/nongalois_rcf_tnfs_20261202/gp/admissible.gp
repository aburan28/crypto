\\ Gate G2: TNFS base-field admissibility (p inert, degree | 12). Native PARI/GP 2.15, no Python.
\\ Run: gp -q gp/admissible.gp < /dev/null
default(parisize, 10^9);
u = 4965661367192848881;            \\ BN254 / EIP-197 alt_bn128 seed
pBN = 36*u^4 + 36*u^3 + 24*u^2 + 6*u + 1;
z = -0xd201000000010000;            \\ BLS12-381 seed
pBLS = (z-1)^2*(z^4 - z^2 + 1)/3 + z;
print("BN254  p: ", pBN, "  bits ", #binary(pBN), "  isprime ", isprime(pBN), "  p mod 12 = ", pBN % 12);
print("BLS381 p: ", pBLS, "  bits ", #binary(pBLS), "  isprime ", isprime(pBLS), "  p mod 12 = ", pBLS % 12);
P = [pBN, pBLS]; PN = ["BN254", "BLS12-381"];
\\ residue degrees of p in Q[x]/h  (h monic, p does not divide its index for these p)
resdeg(h, p) = { my(F = factormod(h, p, 1)); vecsort(concat(vector(#F[,1], i, vector(F[i,2], j, F[i,1])))); }
report(name, h) = {
  my(n = poldegree(h), F = nfinit(h), hasK = #select(s->polredabs(s[1]) == x^2 - x + 1, nfsubfields(F, 2)) > 0);
  for (i = 1, 2,
    my(rd = resdeg(h, P[i]), inert = (#rd == 1));
    printf("%-34s deg %2d  contains Q(zeta3): %d  %-9s residue degrees %-16s inert %d  G2 %s\n",
      name, n, hasK, PN[i], Str(rd), inert, if (inert && 12 % n == 0, "PASS", "FAIL")));
};
H39 = x^8 - 2*x^6 - 3*x^5 + 3*x^4 + 3*x^3 - 2*x^2 + 1;
print("\n-- controls --");
report("pos. control  t^2+1", x^2 + 1);
report("neg. control  K = Q(zeta3)", x^2 - x + 1);
print("\n-- candidate H_39 and its subfields --");
report("H_39", H39);
foreach (nfsubfields(nfinit(H39), 4), s, report(Str("H_39 quartic ", polredabs(s[1])), polredabs(s[1])));
print("\n-- subfields of the Galois closure (deg 32) of degree 2,3,4,6 --");
N = polredbest(nfsplitting(H39));
NF = nfinit(N);
{
for (d = 2, 6, if (12 % d, next);
  my(S = Set(apply(s->polredabs(s[1]), nfsubfields(NF, d))));
  print("degree ", d, ": ", #S, " subfields");
  foreach (S, h, report(Str("closure sub ", h), h)));
}
quit;
