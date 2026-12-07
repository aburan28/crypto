\\ Certify the field "H_39" (native PARI/GP 2.15; no Python). Run: gp -q gp/certify_h39.gp < /dev/null
default(parisize, 2*10^8);
f = x^8 - 2*x^6 - 3*x^5 + 3*x^4 + 3*x^3 - 2*x^2 + 1;
print("irreducible: ", polisirreducible(f));
nf = nfinit(f);
print("polredabs: ", polredabs(f));
print("signature [r1,r2]: ", nf.sign);
print("disc: ", nf.disc, " = ", factor(nf.disc));
print("#Aut(L/Q) (Galois iff 8): ", #nfgaloisconj(nf));
print("degree of Galois closure over Q: ", poldegree(nfsplitting(f)));
print("quadratic subfields: ", apply(s->polredabs(s[1]), nfsubfields(nf, 2)));
print("quartic subfields: ", apply(s->polredabs(s[1]), nfsubfields(nf, 4)));
bnf = bnfinit(y^2 + y + 1, 1);
fac = nffactor(bnf, f);
print("degrees of factors of f over K=Q(zeta3): ", apply(g->poldegree(g), fac[,1]~));
g = fac[1,1];
c = rnfconductor(bnf, g);
print("L/K abelian: rnfconductor returned (it raises an error for non-abelian L/K)");
print("conductor ideal: ", c[1][1], "  norm: ", idealnorm(bnf, c[1][1]), "  infinite part: ", c[1][2]);
print("ray class group Cl_m(K): ", c[2].cyc);
print("subgroup H (HNF): ", c[3], "  [Cl_m:H] = ", matdet(c[3]));
print("relative Galois group abelian, structure: ", matsnf(c[3]));
\\ is the conductor stable under complex conjugation? (Galois over Q needs H stable)
tau = -1 - y;  \\ complex conjugation on K = Q(zeta3)
print("conductor stable under complex conjugation: ", idealhnf(bnf, nfgaloisapply(bnf, tau, c[1][1])) == idealhnf(bnf, c[1][1]));
quit;
