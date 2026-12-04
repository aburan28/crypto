\\ gp -q -s 2G gp/factor.gp : native factor() of the targets PARI finishes quickly (|t^2-4p| and p+1+t for
\\ P-192, P-224, P-256), plus the trial-division split (to 2^26) of the larger targets. One JSON line each.
read("gp/lib.gp"); read("gp/params.gp");
{
default(nbthreads, 1);
for (i = 1, #CURVES,
  my(C = CURVES[i], name = C[1], p = C[2], n = C[5], t = p + 1 - n, targets);
  targets = [["Dpi", 4*p - t^2], ["twist", p + 1 + t]];
  for (k = 1, 2,
    my(N = targets[k][2], T0 = getabstime(), F, full = (#binary(p) <= 256));
    F = if (full, factor(N), factor(N, 2^26));
    print(J(JO(["curve", name], ["target", targets[k][1]], ["value", N], ["bits", #binary(N)],
      ["mode", if (full, "factor()", "trial division to 2^26 only")], ["factors", F],
      ["last_entry_pseudoprime", jb(ispseudoprime(F[matsize(F)[1], 1]))],
      ["milliseconds", getabstime() - T0], ["pari", strjoin(apply(x -> Str(x), version()[1..3]), ".")])))));
}
quit;
