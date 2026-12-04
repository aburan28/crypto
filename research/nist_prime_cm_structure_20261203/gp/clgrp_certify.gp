\\ Certificates for the class numbers h_L from the sieve pipeline (native/clgrp: sieve.c, la.c).
\\
\\ la.c gives h_L = [Z^n : L]: the order of the free abelian group on the prime forms up to the
\\ factor-base bound modulo the lattice of verified relations (every relation rebuilt from its
\\ integers; exact minors by p-adic lifting; exact l-parts for small l). Each relation holds in
\\ Cl(O_K), so the image of the prime forms is a quotient of Z^n/L. Under GRH the primes below
\\ Bach's bound 6 log^2|D| generate Cl(O_K), so h(O_K) divides h_L.
\\
\\ This script shows, without GRH, that h_L divides h(O_K):
\\   (a) v = v_2(h_L) equals v_2(h(O_K)) of the unconditional 2-Sylow (outputs/two_sylow.json);
\\   (b) m = h_L / 2^v (odd) is factored and its prime factors certified; prime forms of small
\\       split primes are raised to 2^v, must be killed by m, and their exact orders are found;
\\       once the lcm of these orders is m, Cl(O_K) has an element of order m.
\\ Hence 2^v m = h_L divides h(O_K), and with (GRH) h(O_K) = h_L and
\\   Cl(O_K) = Z/m x Cl(O_K)[2^oo]   (the odd part is cyclic).
\\ Checks: 64 further prime forms are killed by m 2^e (2^e the exponent of the 2-Sylow); the
\\ analytic estimate h* = sqrt|D|/pi prod_{p <= X} (1 - (D/p)/p)^-1, X = 10^7, against h_L; for
\\ P-192, P-224, P-256 the PARI values (quadclassunit, outputs/classgroup_certificates.json).
\\ Reads logs/clgrp_<curve>.json; writes outputs/clgrp_certificates.json.
\\ Run: gp -q -s 2G gp/clgrp_certify.gp
read("gp/lib.gp");
jget(line, key) = my(s = strsplit(line, Str("\"", key, "\":"))[2], v = Vecsmall(s), stop = if (v[1] == 91, 93, 44), k = 1); while (v[k] != stop && v[k] != 125, k++); eval(Strchr(v[1 .. if (stop == 93, k, k - 1)]));
\\ the part of a one-line JSON file that follows "curve":"<c>"
after_curve(line, c) = my(S = strsplit(line, Str("\"curve\":\"", c, "\""))); if (#S < 2, error("no curve ", c)); S[2];
exact_order(f, e, E, one) = my(o = e); for (i = 1, matsize(E)[1], my(q = E[i,1]); while (o % q == 0 && qfbpow(f, o / q) == one, o /= q)); o;
qv(f) = [component(f, 1), component(f, 2), component(f, 3)];
hstar(D, X) = my(s = 0.); forprime (p = 2, X, s -= log(1 - kronecker(D, p) / p)); sqrt(-D) / Pi * exp(s);

certify_hL(c) =
{
  my(path = Str("logs/clgrp_", c, ".json"), line = readstr(path)[1], D, hL, ts, v2h, ranks, v, m, E, certs = Map(),
     one, L = 1, wit = List(), kills = List(), p = 2, f, g, o, e2, hs, pari = 0, st);
  D = jget(line, "D"); hL = jget(line, "h_L");
  ts = after_curve(readstr("outputs/two_sylow.json")[1], c);
  if (jget(ts, "D_K") != D, error(c, ": D_K differs from outputs/two_sylow.json"));
  v2h = jget(ts, "v2_h"); ranks = jget(ts, "ranks_2k"); e2 = #ranks;
  v = valuation(hL, 2); m = hL >> v;
  E = factor(m);
  for (i = 1, matsize(E)[1], mapput(certs, E[i,1], certify(E[i,1])));
  one = qfbpow(qfbprimeform(D, 1), 0);
  while (L != m,
    p = nextprime(p + 1);
    if (kronecker(D, p) == 1,
      f = qfbprimeform(D, p); g = qfbpow(f, 2^v);
      if (qfbpow(g, m) != one, error(c, ": the form of norm ", p, " raised to 2^v is not killed by m"));
      o = exact_order(g, m, E, one);
      if (lcm(L, o) != L, L = lcm(L, o); listput(wit, JO(["p", p], ["form", qv(f)], ["order_of_power_2^v", o]))));
    if (p > 10^6, error(c, ": lcm of the odd orders stuck at ", L)));
  while (#kills < 64,
    p = nextprime(p + 1);
    if (kronecker(D, p) == 1,
      f = qfbprimeform(D, p);
      if (qfbpow(f, m * 2^e2) != one, error(c, ": form of norm ", p, " not killed by m 2^e"));
      listput(kills, p)));
  hs = hstar(D, 10^7);
  if (c == "P-192" || c == "P-224" || c == "P-256",
    pari = jget(after_curve(readstr("outputs/classgroup_certificates.json")[1], c), "h_grh"));
  st = v == v2h && L == m;
  JO(["curve", c], ["D_K", D], ["source", path], ["h_L", hL],
     ["fb_bound", jget(line, "fb_bound")], ["bach_bound", jget(line, "bach_bound")],
     ["relation_lines", jget(line, "relation_lines")], ["dense_cols", jget(line, "dense_cols")],
     ["v2_h_L", v], ["v2_h_two_sylow", v2h], ["two_sylow_ranks_2k", ranks],
     ["odd_part", m], ["odd_part_factorization", E], ["odd_part_prime_certs", certs_json(certs)],
     ["witnesses", Vec(wit)], ["lcm_of_odd_orders", L],
     ["killed_by_exponent", JO(["tested", #kills], ["primes", Vec(kills)])],
     ["h_star_X", 10^7], ["h_star", hs], ["h_L_over_h_star", hL / hs],
     ["h_pari_grh", if (pari, pari, JNULL)], ["h_L_equals_pari", if (pari, jb(pari == hL), JNULL)],
     ["h_L_divides_h_unconditional", jb(st)],
     ["statement", if (st,
        Str("h_L = ", hL, " divides h(O_K) unconditionally (2-Sylow of order 2^", v, " and an element of order ", m,
            "); under GRH h(O_K) = h_L and Cl(O_K) = Z/", m, " x Cl[2^oo]"),
        Str("certificate incomplete: v_2(h_L) = ", v, " vs ", v2h, ", lcm ", L, " vs ", m))]);
}

{
  my(out = List(), t0 = getabstime());
  foreach (["P-192", "P-224", "P-256", "P-384"], c,
    my(path = Str("logs/clgrp_", c, ".json"));
    if (#externstr(Str("ls ", path, " 2>/dev/null")) > 0,
      my(t = getabstime(), R = certify_hL(c));
      listput(out, R);
      print(c, ": h_L | h unconditionally: ", getk(R, "h_L_divides_h_unconditional"), ", h_L = PARI: ",
            getk(R, "h_L_equals_pari"), ", h_L/h* = ", getk(R, "h_L_over_h_star"), ", ", (getabstime() - t) / 1000., " s"),
      print(c, ": no sieve class-group run (", path, ")")));
  writejson("outputs/clgrp_certificates.json",
    JO(["curves", Vec(out)], ["pari", Str("gp ", strjoin(apply(x -> Str(x), version()[1..3]), "."))],
       ["script", "gp/clgrp_certify.gp"], ["seconds", (getabstime() - t0) / 1000.]));
}
quit;
