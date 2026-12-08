\\ cm_main.gp -- CM characteristics of NIST P-256 and Curve25519 (PARI/GP 2.15.4).
\\ Exact integer and finite-field arithmetic in PARI, except the class-number *estimate*
\\ (a truncated Euler product), which is labelled as an estimate wherever it is printed.
default(parisize, "1G");
default(realprecision, 40);
TRIAL = 10^7;    \\ trial-division bound of the partial factorizations in this script
EULER_B = 10^7;  \\ Euler-product truncation of the quick estimate (a separate job goes to 10^10)

say(s) = print(s);
hexdig(x) = { my(s = ""); if(x == 0, return("0")); while(x > 0, s = concat(Str(Vec("0123456789abcdef")[bitand(x,15)+1]), s); x >>= 4); s; }
hex(x) = if(x < 0, Str("-0x", hexdig(-x)), Str("0x", hexdig(x)));
bits(x) = if(x == 0, 0, #binary(abs(x)));

\\ partial factorization: trial division to TRIAL; [list of [q, e, "trial"|"prp"], unfactored cofactor]
partfac(N) = {
  my(F = factor(abs(N), TRIAL), C = 1, out = List());
  for(i = 1, matsize(F)[1],
    if(F[i,1] <= TRIAL || ispseudoprime(F[i,1]),
       listput(out, [F[i,1], F[i,2], if(F[i,1] <= TRIAL, "trial", "prp")]),
       C *= F[i,1]^F[i,2]));
  [Vec(out), C];
}

\\ depth of the l-volcano of Z[pi] = v_l(f_pi), from v_l(Delta_pi) and the 2-adic rule
depthl(D, l) = { my(v = valuation(D, l), m); if(l != 2, return(v \ 2)); m = D / 2^v; if(v % 2 == 1, return((v - 3) / 2)); if(m % 4 == 1, v / 2, (v - 2) / 2); }

\\ Euler-product estimate of h for the order of discriminant D < -4: h = sqrt|D|/pi * prod_{q<=B} (1 - chi_D(q)/q)^-1
hest(D, B) = { my(L = 1.0); forprime(q = 2, B, my(k = kronecker(D, q)); if(k, L *= 1 / (1 - k/q))); [sqrt(abs(D)) / Pi * L, L]; }

\\ convergence table of the same estimate at B = 10^3 .. 10^8
convtable(D) = {
  my(L = 1.0, nextB = 10^3);
  forprime(q = 2, 10^8,
    my(k = kronecker(D, q)); if(k, L *= 1 / (1 - k/q));
    if(q > nextB, say(Str("  B=", nextB, "  L_B=", L, "  h_B=", sqrt(abs(D))/Pi*L, "  log2 h_B=", log(sqrt(abs(D))/Pi*L)/log(2))); nextB *= 10));
  say(Str("  B=10^8  L_B=", L, "  h_B=", sqrt(abs(D))/Pi*L, "  log2 h_B=", log(sqrt(abs(D))/Pi*L)/log(2)));
}

\\ rational l-isogenies from the curve with invariant j: roots of Phi_l(X, j) mod p
nbrs(j, l, p) = polrootsmod(polmodular(l, 0, Mod(j, p)), p);

\\ [#neighbours, height above the floor (-1 if unreached within maxd), 1 if some direction did not reach the floor]
volc(j, l, p, maxd) = {
  my(nb = nbrs(j, l, p), deg = #nb, best = -1, ncr = 0);
  if(deg == 0, return([0, 0, -1]));
  if(deg == 1, return([1, 0, 0]));
  for(i = 1, deg,
    my(prev = Mod(j, p), cur = nb[i], steps = 1, reached = 0);
    while(steps <= maxd + 1,
      my(nn = nbrs(lift(cur), l, p), nxt = 0);
      if(#nn == 1, reached = 1; break);
      for(k = 1, #nn, if(nn[k] != prev, nxt = nn[k]; break));
      if(nxt == 0, reached = 1; break);
      prev = cur; cur = nxt; steps++);
    if(reached, if(best < 0 || steps < best, best = steps), ncr++));
  [deg, best, if(ncr > 0, 1, 0)];
}

analyse(name, E, p, N, G, Nsub) = {
  my(t, D, Dpf, C, v2, j, k, fsmall = 1, Dred, hD, hZ, Nt, T, F1, T0, T1, card);
  say(Str("=================== ", name, " ==================="));
  say(Str("p = ", p, "  (", bits(p), " bits)  p mod 4 = ", p % 4, "  p mod 8 = ", p % 8, "  p mod 3 = ", p % 3));
  j = lift(E.j); say(Str("j = ", j, "  (j==0: ", j == 0, ", j==1728: ", j == 1728, ")"));
  say(Str("Delta_curve (model discriminant, nonsingularity) nonzero: ", lift(E.disc) != 0));
  say(Str("generator on curve: ", ellisoncurve(E, G), "   [Nsub]G == O: ", ellmul(E, G, Nsub) == [0], "   [N]G == O: ", ellmul(E, G, N) == [0]));
  T0 = getabstime(); card = ellcard(E); T1 = getabstime();
  say(Str("ellcard (SEA) = ", card, "   equals declared N: ", card == N, "   [", T1 - T0, " ms]"));
  say(Str("group structure E(F_p) (ellgroup): ", ellgroup(E)));
  say(Str("E(F_p)[2]: F_p-roots of the 2-division cubic: ", #polrootsmod(4*x^3 + lift(E.b2)*x^2 + 2*lift(E.b4)*x + lift(E.b6), p), "   (0: none; 1: Z/2; 3: (Z/2)^2)"));
  t = p + 1 - N; say(Str("t = ", t, "   (", bits(t), " bits; t mod 2 = ", t % 2, ")   ordinary (t != 0 mod p): ", t % p != 0, "   anomalous (N == p): ", N == p));
  D = t^2 - 4*p; say(Str("Delta_pi = t^2 - 4p = ", D, "   (", bits(D), " bits)  hex ", hex(D)));
  v2 = valuation(D, 2); say(Str("Delta_pi mod 8 = ", D % 8, "   mod 16 = ", D % 16, "   v_2(Delta_pi) = ", v2, "   Delta_pi/2^v2 mod 8 = ", (D / 2^v2) % 8));
  [Dpf, C] = partfac(D);
  say(Str("partial factorization of |Delta_pi| (trial to ", TRIAL, "): ", Dpf));
  say(Str("  cofactor C = ", C, "  (", bits(C), " bits)  C==1: ", C == 1, "  ispseudoprime(C): ", ispseudoprime(C), "  issquare(C): ", issquare(C)));
  for(i = 1, #Dpf, fsmall *= Dpf[i][1]^depthl(D, Dpf[i][1]));
  Dred = D / fsmall^2;
  say(Str("small-prime part of the conductor f_pi: f_small = ", fsmall, "   depths [l, v_l(f_pi)]: ", vector(#Dpf, i, [Dpf[i][1], depthl(D, Dpf[i][1])])));
  say(Str("D_red = Delta_pi / f_small^2 = ", Dred, "  (", bits(Dred), " bits)  hex ", hex(Dred), "  D_red mod 4 = ", Dred % 4, "  mod 8 = ", Dred % 8, "  v_2 = ", valuation(Dred, 2)));
  say(Str("  2 in the order of discriminant D_red: ", if(Dred % 8 == 5, "inert", if(Dred % 8 == 1, "split", "ramified"))));
  say("  D_red is the fundamental discriminant D_K iff the cofactor C is squarefree (decided by the factorization jobs: verify_known.gp, disc255_cofactor.gp).");
  hD = hest(Dred, EULER_B);
  say(Str("h(D_red) ESTIMATE (Euler product to ", EULER_B, "): ", hD[1], "   L_B(1,chi) = ", hD[2], "   log10 h ~ ", log(hD[1])/log(10), "   log2 h ~ ", log(hD[1])/log(2)));
  say("Euler-product convergence for D_red (B, L_B, h_B = sqrt|D_red|/pi * L_B):");
  convtable(Dred);
  hZ = hest(D, EULER_B);
  say(Str("h(Z[pi]) ESTIMATE (same method on Delta_pi; exact relation h(Z[pi]) = h(O_K) f_pi prod_{l|f_pi}(1 - chi(l)/l) for |D|>4): ", hZ[1], "   log2 ~ ", log(hZ[1])/log(2)));
  say(Str("minimal norm of a non-integer element of the order of discriminant D_red: ceil(|D_red|/4) = ", ceil(abs(Dred)/4), "  (", bits(ceil(abs(Dred)/4)), " bits);  of Z[pi]: ", ceil(abs(D)/4), "  (", bits(ceil(abs(D)/4)), " bits)"));
  say(Str("Aut(E) over F_p: ", if(j == 0, "mu_6 (j = 0)", if(j == 1728, "mu_4 (j = 1728)", "{+1, -1} (j not 0 or 1728)"))));
  say("small primes l: kronecker(Delta_pi,l), rational l-isogenies (#roots of Phi_l(X,j) mod p), v_l(Delta_pi), and for l | Delta_pi the depth and the volcano walk [deg, height_to_floor, unreached_dir]");
  forprime(l = 2, 47,
    my(kr = kronecker(D, l), vl = valuation(D, l), nb = #nbrs(j, l, p), vdata = "", dl, V);
    if(vl >= 1,
      dl = depthl(D, l);
      vdata = Str("  v_l(D_K) = ", vl - 2*dl, "  depth v_l(f_pi) = ", dl);
      if(dl >= 1,
        V = volc(j, l, p, dl + 1);
        vdata = Str(vdata, "  walk ", V, "  => v_l(f_E) = ", if(V[1] == 1, dl, if(V[2] >= 0, dl - V[2], "?")), if(V[1] == 1, "  (E on the floor: End(E) is as small as Z[pi] at l)", "")),
        vdata = Str(vdata, "  (depth 0: End(E) maximal at l; the single rational l-isogeny is the horizontal ramified edge)")));
    say(Str("  l=", l, ": kron=", kr, "  #rational l-isogenies=", nb, "  v_l(Delta_pi)=", vl, "  class=", if(kr == 1, "Elkies (2)", if(kr == -1, "Atkin (0)", "ramified / volcano")), vdata)));
  Nt = p + 1 + t; say(Str("quadratic twist: trace -t, order N' = p+1+t = ", Nt, "  (", bits(Nt), " bits)"));
  T = partfac(Nt);
  say(Str("  partial factorization of N' (trial to ", TRIAL, "): ", T[1], "  cofactor ", T[2], " (", bits(T[2]), " bits) prp: ", ispseudoprime(T[2]), "   largest listed factor: ", bits(vecmax(vector(#T[1], i, T[1][i][1]))), " bits"));
  T0 = getabstime(); F1 = factor(Nsub - 1); T1 = getabstime();
  say(Str("Nsub - 1 = ", F1, "   [factor: ", T1 - T0, " ms]"));
  k = znorder(Mod(p, Nsub), F1); say(Str("embedding degree k = ord(p mod Nsub) = ", k, "   (Nsub-1)/k = ", (Nsub - 1) / k, "   k >= 2^", bits(k) - 1));
  say(Str("Frobenius eigenvalues on E[Nsub]: 1 and p mod Nsub = ", lift(Mod(p, Nsub)), "   check 1 + p == t mod Nsub: ", (1 + p - t) % Nsub == 0));
  [t, D, Dred, fsmall, C, Nt, k];
}

\\ ---------------- NIST P-256 ----------------
p256 = 2^256 - 2^224 + 2^192 + 2^96 - 1;
b256 = 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b;
n256 = 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551;
G256 = [Mod(0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296, p256), Mod(0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5, p256)];
E256 = ellinit([-3, b256], p256);
R256 = analyse("NIST P-256 / secp256r1: y^2 = x^3 - 3x + b over p = 2^256 - 2^224 + 2^192 + 2^96 - 1", E256, p256, n256, G256, n256);

\\ ---------------- Curve25519 ----------------
p255 = 2^255 - 19;
A255 = 486662;
l255 = 2^252 + 27742317777372353535851937790883648493;
N255 = 8*l255;
E255 = ellinit([0, A255, 0, 1, 0], p255);   \\ Montgomery form y^2 = x^3 + A x^2 + x as a long Weierstrass model
y9 = sqrt(Mod(9^3 + A255*81 + 9, p255)); G255 = [Mod(9, p255), y9];
say(Str("Curve25519 base point u = 9: y = ", lift(y9), "   matches RFC 7748 (either sign): ", lift(y9) == 0x20ae19a1b8a086b4e01edd2c7748d14c923d4d7e6d7c61b229e9c5a27eced3d9 || lift(-y9) == 0x20ae19a1b8a086b4e01edd2c7748d14c923d4d7e6d7c61b229e9c5a27eced3d9));
say(Str("A^2 - 4 a square mod p (full rational 2-torsion iff true): ", issquare(Mod(A255^2 - 4, p255)), "   2 a square mod p: ", issquare(Mod(2, p255))));
R255 = analyse("Curve25519: y^2 = x^3 + 486662 x^2 + x over p = 2^255 - 19", E255, p255, N255, G255, l255);

\\ the quadratic twist of Curve25519 by the non-square 2: Y^2 = X^3 + 2A X^2 + 4 X
Et = ellinit([0, 2*A255, 0, 4, 0], p255);
say(Str("Curve25519 twist Y^2 = X^3 + 2A X^2 + 4X: ellcard = ", ellcard(Et), "   equals p+1+t = ", ellcard(Et) == p255 + 1 + (p255 + 1 - N255), "   j(twist) == j(E): ", Et.j == E255.j, "   ellgroup: ", ellgroup(Et), "   #rational 2-isogenies (Phi_2 roots at j): ", #nbrs(lift(Et.j), 2, p255)));

\\ the single rational 2-isogeny of Curve25519 (kernel (0,0)): image curve Y^2 = X^3 - 2A X^2 + (A^2 - 4) X (Velu)
Eup = ellinit([0, -2*A255, 0, A255^2 - 4, 0], p255);
jup = lift(Eup.j);
say(Str("2-isogenous curve (kernel <(0,0)>): Y^2 = X^3 - 2A X^2 + (A^2-4) X;  j' = ", jup, "   ellcard = N: ", ellcard(Eup) == N255, "   j' is a root of Phi_2(X, j): ", my(P2 = polmodular(2, 0, Mod(lift(E255.j), p255))); subst(P2, variable(P2), Mod(jup, p255)) == 0));
say(Str("  rational 2-isogenies from j': ", #nbrs(jup, 2, p255), "   (3 = crater vertex of the depth-1 volcano: End = O_K there; 1 horizontal ramified edge + 2 descending edges)   ellgroup: ", ellgroup(Eup), "   2-torsion roots: ", #polrootsmod(x^3 - 2*A255*x^2 + (A255^2-4)*x, p255)));
nb2 = nbrs(jup, 2, p255); say(Str("  neighbours of j': ", apply(lift, nb2), "   contains j(E): ", vecmin(apply(z -> z == Mod(lift(E255.j), p255), nb2)) || vecmax(apply(z -> z == Mod(lift(E255.j), p255), nb2))));
for(i = 1, #nb2, say(Str("    neighbour ", lift(nb2[i]), "  has ", #nbrs(lift(nb2[i]), 2, p255), " rational 2-isogenies", if(nb2[i] == Mod(lift(E255.j), p255), "  <- Curve25519 itself (floor)", ""))));

\\ ---------------- foil: secp256k1 (j = 0, D_K = -3) ----------------
pk1 = 2^256 - 2^32 - 977; nk1 = 0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141;
Ek1 = ellinit([0, 7], pk1);
Gk1 = [Mod(0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798, pk1), Mod(0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8, pk1)];
say("=================== foil: secp256k1 (j = 0) ===================");
tk1 = pk1 + 1 - nk1; Dk1 = tk1^2 - 4*pk1;
say(Str("t = ", tk1, "   Delta_pi = ", Dk1, "   Delta_pi/(-3) is a square: ", issquare(-Dk1/3), "   f_pi = sqrt(Delta_pi/-3) = ", sqrtint(-Dk1/3), "  (", bits(sqrtint(-Dk1/3)), " bits)   v_3(Delta_pi) = ", valuation(Dk1, 3), "  Delta_pi mod 8 = ", Dk1 % 8));
say("  D_K = -3, O_K = Z[zeta_3], h(O_K) = 1 (exact); End(E) = O_K because j = 0 is the class-number-one invariant of D = -3; minimal norm of a non-integer endomorphism: ceil(3/4) = 1.");
betas = vecsort(apply(lift, polrootsmod(x^2 + x + 1, pk1))); lams = vecsort(apply(lift, polrootsmod(x^2 + x + 1, nk1)));
say(Str("  cube roots of unity: beta in ", betas, "   lambda in ", lams));
for(i = 1, 2, for(k = 1, 2, if(ellmul(Ek1, Gk1, lams[k]) == [betas[i]*Gk1[1], Gk1[2]], say(Str("  VERIFIED: (beta x, y) with beta = ", betas[i], " acts on G as [lambda] with lambda = ", lams[k])))));
say(Str("DiSSECT kn(k=1) lists for Curve25519 refer to N = 8l: (N-1) % 19 = ", (N255-1) % 19, "   (N+1) % 3 = ", (N255+1) % 3, "   (N-1)/(19*0x267989*0x3d1e595b7*0xbbc0d57b651af9770bf4c5c686d490234e42764d3093394f3) = ", (N255-1)/(19*0x267989*0x3d1e595b7*0xbbc0d57b651af9770bf4c5c686d490234e42764d3093394f3)));
say(Str("  secp256k1 #rational 3-isogenies at j = 0: ", #nbrs(0, 3, pk1), "   (3 | f_pi: the 3-volcano has depth ", depthl(Dk1, 3), "; j = 0 is its crater)"));

\\ ---------------- control: the Euler-product estimator against exact h on seeded random discriminants ----------------
say("=================== control: Euler-product estimate (B = 10^7) vs exact h (quadclassunit, GRH) on seeded random 64-bit discriminants ===================");
setrand(20261206);
errs = List();
for(i = 1, 12, my(D0 = coredisc(-(random(2^64) + 2^63)), hx, he); if(D0 > -5, next); hx = quadclassunit(D0).no; he = hest(D0, 10^7)[1]; listput(errs, he/hx - 1); say(Str("  D=", D0, "  (", bits(D0), " bits)  h_exact=", hx, "  h_est=", he, "  rel_err=", he/hx - 1)));
say(Str("  seed 20261206; n=", #errs, "  max |rel_err| = ", vecmax(apply(abs, Vec(errs))), "  mean rel_err = ", vecsum(Vec(errs)) / #errs));
say("=================== done ===================");
quit;
