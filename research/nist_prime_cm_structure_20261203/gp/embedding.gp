\\ gp -q -s 2G gp/embedding.gp : embedding degree k = ord(p mod n), the order of the Frobenius
\\ eigenvalue p on E[n]. n-1 factorizations from gp/factor_hints.gp, re-multiplied and certified.
read("gp/lib.gp"); read("gp/params.gp"); read("gp/factor_hints.gp"); read("gp/cm_structure.gp");
{
RES = List();
for (i = 1, #CURVES,
  my(C = CURVES[i], name = C[1], p = C[2], n = C[5], CERTS = Map(), fa, k, h = hint_of(name, "nminus1"));
  fa = checked_factorization(n - 1, h[3], ~CERTS);
  k = znorder(Mod(p, n), [n - 1, fa]);
  if (Mod(p, n)^k != 1, error("embedding"));
  for (r = 1, matsize(fa)[1], if (k % fa[r,1] == 0 && Mod(p, n)^(k / fa[r,1]) == 1, error("not minimal")));
  listput(RES, [name, JO(["n_minus_1_factors", fa], ["n_minus_1_factor_source", h[4]], ["k", k], ["k_bits", #binary(k)],
     ["n_minus_1_over_k", (n - 1) / k], ["exact", jb(1)])]);
  writejson(Str("outputs/certs/", name, "-n-minus-1.json"), certs_json(CERTS));
  print(name, ": k = (n-1)/", (n - 1) / k, ", ", #binary(k), " bits"));
writejson("outputs/embedding.json", RES);
}
quit;
