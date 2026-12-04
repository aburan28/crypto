\\ Exact complex-multiplication structure of the NIST prime curves P-192 ... P-521.
\\ Native PARI/GP. Run from the study directory:
\\     gp -q -s 4G gp/run_cm_structure.gp
\\ Inputs : gp/params.gp (written by native/nistcm params), gp/factor_hints.gp.
\\ Outputs: outputs/cm_structure.json, outputs/certs/<curve>.json, outputs/redei_control.json.
\\ Every factor hint is re-multiplied and every prime factor gets an ECPP certificate;
\\ native/nistcm verify re-checks the certificates and the derived invariants without PARI.

SEED = 20261203;
SMALL_L = [2, 3, 5, 7, 11, 13, 17, 19, 23];
EXTRA_PHI_MAX = 100;
KRONECKER_MAX = 1000;
EULER_X = [10^4, 10^5, 10^6, 10^7];
LENSTRA_K = 24;

hint_of(name, field) =
{
  for (i = 1, #FACTOR_HINTS, if (FACTOR_HINTS[i][1] == name && FACTOR_HINTS[i][2] == field, return(FACTOR_HINTS[i])));
  error("no hint for ", name, " ", field);
}

volcano_level(E, j, p, l) =
{
  my(phi = polmodular(l, 0, Mod(j, p)), roots = polrootsmod(phi), F = factormod(phi), nlin = 0, nb, psir);
  for (i = 1, matsize(F)[1], if (poldegree(F[i,1]) == 1, nlin += F[i,2]));
  nb = vecsort(vector(#roots, i, #polrootsmod(polmodular(l, 0, roots[i]))));
  psir = #polrootsmod(elldivpol(E, l) * Mod(1, p));
  JO(["l", l], ["phi_roots_in_Fp", #roots], ["phi_linear_factors_with_multiplicity", nlin],
    ["psi_roots_in_Fp", psir], ["neighbour_root_counts", nb],
    ["prediction_if_crater", l + 1], ["prediction_if_floor", 1],
    ["level", if (#roots == 1, "floor", if (#roots == l + 1 && psir == l + 1, "crater", "inconsistent"))]);
}

analyse(C) =
{
  my(name = C[1], p = C[2], a = C[3], b = C[4], n = C[5], G = [C[6], C[7]], CERTS = Map(), R = List(),
     E, t, j, Dpi, fac, f_pi, D_K, ram, condp, vol, f_E, D_E, pi, piK, idx, minnorm, lamw, kt, gal, two_rank,
     r4, L1, eul, q, ll, brup, brlo, lsq, lens, pik, ak, akm1, gt, tw, twfac, N2, g2, E2, d, Et, chk, T0);
  T0 = getabstime();
  mapput(CERTS, p, certify(p));
  mapput(CERTS, n, certify(n));
  E = ellinit([a, b], p);
  if (!ellisoncurve(E, G) || ellmul(E, G, n) != [0], error("G"));
  t = p + 1 - n;
  if (t^2 > 4*p || n^2 <= 16*p, error("Hasse"));
  j = lift(E.j);
  listput(R, ["curve", name]); listput(R, ["p", p]); listput(R, ["n", n]); listput(R, ["t", t]);
  listput(R, ["t_bits", #binary(abs(t))]);
  listput(R, ["hasse_ratio", sqrt(t^2 / (4.*p))]);
  listput(R, ["order_proof", "n prime (ECPP), G on E, [n]G = O, G != O, t^2 <= 4p, n^2 > 16p => #E(F_p) = n"]);
  listput(R, ["p_mod_3_4_8", [p % 3, p % 4, p % 8]]); listput(R, ["t_mod_2_3_4_8_9", [t % 2, t % 3, t % 4, t % 8, t % 9]]);
  listput(R, ["j", j]); listput(R, ["j_is_0_or_1728", jb(j == 0 || j == 1728 % p)]);
  listput(R, ["supersingular", jb(t % p == 0)]);

  \\ ---- Frobenius discriminant, D_K, f_pi
  Dpi = t^2 - 4*p;
  fac = checked_factorization(-Dpi, hint_of(name, "Dpi")[3], ~CERTS);
  addprimes(fac[,1]~);
  f_pi = prod(i = 1, matsize(fac)[1], fac[i,1]^(fac[i,2] \ 2));
  D_K = -prod(i = 1, matsize(fac)[1], fac[i,1]^(fac[i,2] % 2));
  if (D_K % 4 != 1 || f_pi^2 * D_K != Dpi || !isfundamental(D_K) || coredisc(Dpi) != D_K, error("D_K"));
  ram = vecsort(vector(matsize(fac)[1], i, if (fac[i,2] % 2, fac[i,1], 0)));
  ram = select(x -> x > 0, ram);
  listput(R, ["Dpi", Dpi]); listput(R, ["Dpi_bits", #binary(-Dpi)]); listput(R, ["Dpi_mod_8", Dpi % 8]);
  listput(R, ["Dpi_factorization", fac]); listput(R, ["Dpi_factor_source", hint_of(name, "Dpi")[4]]);
  listput(R, ["f_pi", f_pi]); listput(R, ["D_K", D_K]); listput(R, ["D_K_bits", #binary(-D_K)]);
  listput(R, ["D_K_prime_divisors", ram]); listput(R, ["omega_D_K", #ram]); listput(R, ["D_K_mod_8", D_K % 8]);
  listput(R, ["two_in_K", if (D_K % 8 == 5, "inert", "split")]);
  listput(R, ["log2_absDK_minus_log2_p", log(-D_K)/log(2) - log(p)/log(2)]);

  \\ ---- End(E): Z[pi] <= End(E) <= O_K, conductor f_E | f_pi; levels in the l-volcanoes, l | f_pi
  condp = select(l -> valuation(f_pi, l) > 0, fac[,1]~);
  vol = List(); f_E = 1;
  for (i = 1, #condp,
    my(l = condp[i], h = valuation(f_pi, l), v);
    if (h != 1, error("only height-1 volcanoes handled"));
    v = volcano_level(E, j, p, l);
    listput(vol, v);
    if (getk(v, "level") == "floor", f_E *= l^h);
    if (getk(v, "level") == "inconsistent", error("volcano")));
  D_E = f_E^2 * D_K;
  idx = f_pi / f_E;
  listput(R, ["volcano_at_conductor_primes", Vec(vol)]);
  listput(R, ["f_E", f_E]); listput(R, ["D_End", D_E]);
  listput(R, ["End", if (f_E == 1, "O_K", Str("order of conductor ", f_E))]);
  listput(R, ["End_equals_Zpi", jb(idx == 1)]); listput(R, ["index_End_over_Zpi", idx]);
  pi = frob_in(D_E, t, Dpi);
  if (onorm(D_E, pi) != p || otrace(pi) != t, error("pi"));
  listput(R, ["pi_in_End_basis", JO(["x", pi[1]], ["y", pi[2]], ["basis", "1, w = (1+sqrt(D_End))/2"])]);

  \\ ---- minimal non-scalar endomorphism; action on <G>
  minnorm = (1 - D_E) / 4;
  lamw = centerlift(Mod((1 - pi[1]) * lift(Mod(pi[2], n)^-1), n));
  listput(R, ["min_norm", minnorm]); listput(R, ["min_norm_bits", #binary(minnorm)]);
  listput(R, ["log2_min_norm_minus_log2_p", log(minnorm)/log(2) - log(p)/log(2)]);
  listput(R, ["w_eigenvalue_on_G", lamw]); listput(R, ["w_eigenvalue_on_G_bits", #binary(abs(lamw))]);
  listput(R, ["frobenius_eigenvalues_mod_n", [1, p % n]]);

  \\ ---- Kronecker symbols and small-prime splitting
  kt = vector(primepi(KRONECKER_MAX), i, [prime(i), kronecker(D_K, prime(i))]);
  listput(R, ["kronecker_D_K", kt]);
  listput(R, ["split_primes_lt_100", [x[1] | x <- kt, x[2] == 1 && x[1] < 100]]);
  listput(R, ["inert_primes_lt_100", [x[1] | x <- kt, x[2] == -1 && x[1] < 100]]);
  listput(R, ["ramified_primes_lt_1000", [x[1] | x <- kt, x[2] == 0]]);
  listput(R, ["counts_lt_1000", JO(["split", #[1 | x <- kt, x[2] == 1]], ["inert", #[1 | x <- kt, x[2] == -1]],
                                  ["ramified", #[1 | x <- kt, x[2] == 0]])]);
  my(ls = [x[1] | x <- kt, x[2] == 1][1]);
  listput(R, ["smallest_split_prime", ls]);
  listput(R, ["order_lower_bound_smallest_split_class", ceil(log(minnorm) / log(ls))]);

  \\ ---- Galois action mod l: predicted orbit patterns vs Phi_l(j, X) and psi_l over F_p
  gal = List();
  my(ls_all = vecsort(concat([SMALL_L, select(x -> x < EXTRA_PHI_MAX, ram), condp]), , 8));
  for (i = 1, #ls_all,
    my(l = ls_all[i], M = pimat(D_E, pi, l), lp, lo, xp = JNULL, xo = JNULL, deg = JNULL, phi, psi, ok);
    lp = orbits(M, l, 1);
    phi = polmodular(l, 0, Mod(j, p));
    lo = ddf_pattern(phi);
    ok = (lp == lo[1]);
    if (setsearch(Set(SMALL_L), l),
      xp = orbits(M, l, 0);
      psi = elldivpol(E, l) * Mod(1, p);
      xo = ddf_pattern(psi)[1];
      ok = ok && (xp == xo);
      my(k = 1, Mk = M); while (Mk != matid(2) * Mod(1, l), Mk *= M; k++); deg = k);
    listput(gal, JO(["l", l], ["type", if (kronecker(D_K, l) == 0, "ramified", if (kronecker(D_K, l) == 1, "split", "inert"))],
      ["l_divides_index_End_over_Zpi", jb(idx % l == 0)], ["pi_matrix_mod_l", lift(M)],
      ["rational_l_isogenies_predicted", #select(x -> x == 1, lp)],
      ["phi_predicted", lp], ["phi_observed", lo[1]], ["phi_squarefree", jb(lo[2])],
      ["psi_predicted", xp], ["psi_observed", xo], ["degree_of_Fp_E_l", deg], ["match", jb(ok)]));
    if (!ok, error("galois pattern mismatch at l = ", l)));
  listput(R, ["galois_mod_l", Vec(gal)]);

  \\ ---- genus theory
  two_rank = #ram - 1;
  r4 = redei4(ram);
  if (prod(i = 1, #ram, pstar(ram[i])) != D_K, error("prime discriminants"));
  listput(R, ["genus", JO(["prime_discriminants", apply(pstar, ram)], ["two_rank", two_rank], ["genera", 2^two_rank],
                         ["four_rank_redei", r4[1]], ["redei_matrix", r4[2]], ["h_divisible_by", 2^(two_rank + r4[1])])]);

  \\ ---- class number: Euler product and GRH bounds (Lamzouri-Li-Soundararajan 2015, Cor. 1.3)
  q = -D_K; ll = log(log(q));
  brup = ll - log(2) + 1/2 + 1/ll; brlo = brup + 14*ll/log(q);
  lsq = log(q)/(2*log(2)) - log(Pi)/log(2);
  eul = vector(#EULER_X, i, my(X = EULER_X[i], L = prodeuler(r = 2, X, 1/(1 - kronecker(D_K, r)/r)));
               JO(["X", X], ["L1", L], ["log2_h_est", lsq + log(L)/log(2)]));
  listput(R, ["class_number", JO(["formula", "h(D_K) = sqrt|D_K|/pi * L(1, chi_D_K)  (D_K < -4, w = 2)"],
      ["log2_sqrt_absD_over_pi", lsq], ["euler_product", eul],
      ["grh_LLS2015", JO(["L1_upper", 2*exp(Euler)*brup], ["L1_lower", 1/((12*exp(Euler)/Pi^2)*brlo)],
         ["log2_h_upper", lsq + log(2*exp(Euler)*brup)/log(2)], ["log2_h_lower", lsq - log((12*exp(Euler)/Pi^2)*brlo)/log(2)],
         ["source", "Lamzouri, Li, Soundararajan, Math. Comp. 84 (2015); arXiv:1309.3595v3 Thm 1.5, Cor 1.3 (GRH, |D| >= 1e10)"])],
      ["h_End_over_h_OK", index_factor(D_K, f_E)],
      ["isogeny_class_size_over_h_OK", sumdiv(f_pi, d, index_factor(D_K, d))])]);

  \\ ---- Lenstra: E(F_{p^k}) = End/(pi^k - 1) = Z/g_k x Z/(N_k/g_k)
  lens = List(); pik = [1, 0]; akm1 = 2; ak = t;
  for (k = 1, LENSTRA_K,
    pik = omul(D_E, pik, pi);
    my(g = gcd(pik[1] - 1, pik[2]), Nk = onorm(D_E, [pik[1] - 1, pik[2]]));
    if (Nk != p^k + 1 - ak, error("lenstra norm"));
    listput(lens, g);
    [akm1, ak] = [ak, t*ak - p*akm1]);
  listput(R, ["lenstra_g", Vec(lens)]);
  gt = gcd(pi[1] + 1, pi[2]);
  listput(R, ["twist_g", gt]);

  \\ ---- quadratic twist
  tw = p + 1 + t;
  twfac = checked_factorization(tw, hint_of(name, "twist")[3], ~CERTS);
  listput(R, ["twist_order", tw]); listput(R, ["twist_factorization", twfac]);
  listput(R, ["twist_factor_source", hint_of(name, "twist")[4]]);
  listput(R, ["twist_largest_prime_bits", #binary(vecmax(twfac[,1]))]);

  \\ ---- empirical group-structure checks: E(F_{p^2}) and E^t(F_p)
  N2 = n * tw; g2 = lens[2];
  E2 = ellinit([a, b], ffgen(p^2, 'u));
  chk = struct_ok(E2, N2, g2, concat([n], twfac[,1]~), 24);
  listput(R, ["check_E_Fp2", JO(["g", g2], ["prediction", Str("Z/", g2, " x Z/(N2/", g2, ")")],
     ["all_points_killed_by_exponent", jb(chk[1])], ["exponent_exact", jb(chk[2])], ["random_points", 24], ["seed", SEED])]);
  if (!chk[1] || !chk[2], error("F_p^2 structure"));
  d = 2; while (kronecker(d, p) != -1, d++);
  Et = ellinit([a*d^2, b*d^3], p);
  chk = struct_ok(Et, tw, gt, twfac[,1]~, 24);
  listput(R, ["check_twist", JO(["g", gt], ["nonresidue_d", d], ["all_points_killed_by_exponent", jb(chk[1])],
     ["exponent_exact", jb(chk[2])], ["random_points", 24], ["seed", SEED])]);
  if (!chk[1] || !chk[2], error("twist structure"));
  listput(R, ["seconds", (getabstime() - T0) \ 1000]);
  writejson(Str("outputs/certs/", name, ".json"), certs_json(CERTS));
  R;
}

\\ Positive control for the Redei 4-rank: random odd fundamental D with >= 3 prime divisors,
\\ compared with quadclassunit (exact at these sizes under GRH, and its 2-rank is checked).
redei_control(ncases) =
{
  my(tried = 0, agree = 0, mism = List(), maxr4 = 0);
  setrand(SEED);
  while (tried < ncases,
    my(D = -random(10^11 - 10^6) - 10^6, ps, cyc, r4, t4);
    if (D % 4 != 1 || !isfundamental(D), next);
    ps = factor(-D)[,1]~;
    if (#ps < 3, next);
    r4 = redei4(ps)[1];
    cyc = quadclassunit(D)[2];
    t4 = #select(c -> c % 4 == 0, cyc);
    if (#select(c -> c % 2 == 0, cyc) != #ps - 1, error("2-rank"));
    tried++; maxr4 = max(maxr4, t4);
    if (r4 == t4, agree++, listput(mism, [D, r4, t4])));
  JO(["cases", tried], ["agree", agree], ["mismatches", Vec(mism)], ["max_true_4rank_seen", maxr4], ["seed", SEED],
    ["D_range", "-10^11 < D <= -10^6, odd fundamental, >= 3 prime divisors"]);
}
