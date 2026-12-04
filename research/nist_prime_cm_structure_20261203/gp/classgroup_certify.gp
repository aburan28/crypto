\\ Unconditional part of the class groups computed under GRH by native/classgroup.c.
\\
\\ For each curve whose run has finished (logs/native_classgroup_<curve>.jsonl): let e = cyc[1], the
\\ claimed exponent of Cl(O_K). Prime forms of small split primes are raised to e (each must give the
\\ identity) and their exact orders found from the certified factorization of e. Once the lcm of the
\\ orders is e, Cl(O_K) contains an element g of order e (it is abelian). Genus theory gives the 2-rank
\\ r = omega(D_K) - 1 without any hypothesis, so the subgroup <g> Cl[2] has order e 2^r / #<g>[2] and
\\ this number divides h(O_K). Where it equals the computed h, that h divides the true h unconditionally;
\\ only the equality uses GRH. 64 further prime forms are each checked to be killed by e.
\\
\\ Runs under gp 2.15.4 (qfbpow, qfbprimeform), a different PARI version from the 2.19.1 library of the
\\ class-group runs. native/nistcm verify re-checks every witness with its own form arithmetic.
\\ Writes outputs/classgroup_certificates.json.  Run: gp -q -s 1G gp/classgroup_certify.gp
read("gp/lib.gp");
read("gp/factor_hints.gp");
hint(name, tgt) = for (i = 1, #FACTOR_HINTS, my(h = FACTOR_HINTS[i]); if (h[1] == name && h[2] == tgt, return(Mat(h[3])))); error("no hint ", name, " ", tgt);
jget(line, key) = my(s = strsplit(line, Str("\"", key, "\":"))[2], v = Vecsmall(s), stop = if (v[1] == 91, 93, 44), k = 1); while (v[k] != stop, k++); eval(Strchr(v[1 .. if (stop == 93, k, k - 1)]));
exact_order(f, e, E, one) = my(o = e); for (i = 1, matsize(E)[1], my(q = E[i,1]); while (o % q == 0 && qfbpow(f, o / q) == one, o /= q)); o;
qv(f) = [component(f, 1), component(f, 2), component(f, 3)];

certify_curve(c) =
{
  my(path = Str("logs/native_classgroup_", c, ".jsonl"), line, D, h, cyc, e, E, one, L = 1, wit = List(),
     kills = List(), p = 2, f, o, Dpi, qs, r, lb, certs = Map());
  line = readstr(path)[1];
  D = jget(line, "D_K"); h = jget(line, "h"); cyc = jget(line, "cyc");
  if (prod(i = 1, #cyc, cyc[i]) != h, error(c, ": prod(cyc) != h"));
  for (i = 2, #cyc, if (cyc[i-1] % cyc[i], error(c, ": cyc not in Smith form")));
  e = cyc[1];
  E = factor(e);
  for (i = 1, matsize(E)[1], mapput(certs, E[i,1], certify(E[i,1])));
  one = qfbpow(qfbprimeform(D, 1), 0);
  \\ witnesses: prime forms until the lcm of their exact orders is e
  while (L != e,
    p = nextprime(p + 1);
    if (kronecker(D, p) == 1,
      f = qfbprimeform(D, p);
      if (qfbpow(f, e) != one, error(c, ": form of norm ", p, " is not killed by e"));
      o = exact_order(f, e, E, one);
      if (lcm(L, o) != L, L = lcm(L, o); listput(wit, JO(["p", p], ["form", qv(f)], ["order", o]))));
    if (p > 10^6, error(c, ": lcm of orders stuck at ", L)));
  \\ 64 further split primes: each form must be killed by e
  while (#kills < 64,
    p = nextprime(p + 1);
    if (kronecker(D, p) == 1,
      f = qfbprimeform(D, p);
      if (qfbpow(f, e) != one, error(c, ": form of norm ", p, " is not killed by e"));
      listput(kills, JO(["p", p], ["form", qv(f)]))));
  \\ 2-rank from the certified primes of D_K (they divide |t^2 - 4p|; outputs/certs/<curve>.json)
  Dpi = hint(c, "Dpi");
  qs = select(q -> D % q == 0, Dpi[,1]~);
  if (prod(i = 1, #qs, qs[i]) != -D, error(c, ": primes of D_K do not multiply to |D_K|"));
  r = #qs - 1;
  lb = e * 2^r / if (e % 2 == 0, 2, 1);
  JO(["curve", c], ["D_K", D], ["h_grh", h], ["cyc_grh", cyc], ["source", path],
     ["exponent", e], ["exponent_factorization", E], ["exponent_prime_certs", certs_json(certs)],
     ["witnesses", Vec(wit)], ["lcm_of_witness_orders", L],
     ["D_K_primes", qs], ["two_rank_genus", r],
     ["subgroup_order", lb], ["subgroup", Str("Z/", e, " x (Z/2)^", r - (e % 2 == 0))],
     ["subgroup_order_equals_h_grh", jb(lb == h)],
     ["exponent_kills_further_forms", JO(["tested", #kills], ["killed", #kills], ["forms", Vec(kills)])],
     ["unconditional", jb(1)],
     ["statement", if (lb == h,
        Str("Cl(O_K) contains a subgroup isomorphic to Z/", e, " x (Z/2)^", r - (e % 2 == 0),
            ", so the computed h divides h(O_K) unconditionally; equality is the GRH-conditional part"),
        Str("subgroup order ", lb, " divides h(O_K); it is a proper divisor of the GRH value")) ]);
}

{
  my(out = List(), t0 = getabstime());
  foreach (["P-192", "P-224", "P-256"], c,
    my(path = Str("logs/native_classgroup_", c, ".jsonl"));
    if (#readstr(path) > 0,
      my(t = getabstime(), R = certify_curve(c));
      listput(out, R);
      print(c, ": subgroup order = h_grh: ", getk(R, "subgroup_order_equals_h_grh"),
            ", witnesses ", #getk(R, "witnesses"), ", ", (getabstime() - t) / 1000., " s"),
      print(c, ": no finished class-group run")));
  writejson("outputs/classgroup_certificates.json",
    JO(["curves", Vec(out)], ["pari", Str("gp ", strjoin(apply(x -> Str(x), version()[1..3]), "."))],
       ["script", "gp/classgroup_certify.gp"], ["seconds", (getabstime() - t0) / 1000.]));
}
quit;
