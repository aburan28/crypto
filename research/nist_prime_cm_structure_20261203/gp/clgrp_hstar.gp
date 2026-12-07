\\ Analytic (GRH) class-number estimates h* for the P-384 and P-521 CM fields, where the
\\ exact class group is a frontier computation (see REPORT.md, "Class numbers from a relation
\\ sieve"). h* = sqrt(|D|)/pi * prod_{p<=X} (1-(D/p)/p)^-1, the truncated Euler product of the
\\ analytic class number formula; the gap between X = 10^6 and X = 10^7 bounds the truncation
\\ error. v2 is the 2-adic valuation of h from the unconditional 2-Sylow (outputs/two_sylow.json),
\\ so the odd part of h is ~ h*/2^v2. These are estimates, not computed class numbers.
\\ Run: gp -q -s 500M gp/clgrp_hstar.gp   (writes outputs/clgrp_hstar.json)
read("gp/lib.gp");
hstar(D, X) = { my(s = 0.0); forprime(p = 2, X, s -= log(1 - kronecker(D,p)/p)); sqrt(-D)/Pi * exp(s); }
\\ scientific-notation string with `sig` significant figures (JSON-safe; honest precision for an estimate)
sci(x, sig) = { my(e = floor(log(x)/log(10)), m = x / 10.0^e); Str(strprintf(Strprintf("%%.%df", sig-1), m), "e", e); }

{
  default(realprecision, 60);
  my(rows = List(),
     cases = [["P-384", -155681134830307109642776504688282010728208281558659670869973287018687614232295158412465272949685257139190903176164947, 5, "Z/8 x Z/4"],
              ["P-521", -27026387833023717006394879558010661621480271913819890964334078415620839627602227167727248383966407215164608200560037642817351611358118291378068537384139028395, 6, "Z/4 x Z/2 x Z/2 x Z/2 x Z/2"]]);
  foreach (cases, cc,
    my(c = cc[1], D = cc[2], v2 = cc[3], syl = cc[4],
       lead = sqrt(-D)/Pi, h6 = hstar(D, 10^6), h7 = hstar(D, 10^7));
    \\ h* values are >= 10^57 and are estimates good to ~4 figures (see truncation_bracket_rel):
    \\ emit as scientific-notation strings with 6 significant figures, not false-precision integers.
    listput(rows, JO(["curve", c], ["D_K", D],
       ["abs_D_digits", #digits(-D)], ["abs_D_bits", ceil(log(-D)/log(2))],
       ["leading_sqrtD_over_pi", sci(lead, 6)],
       ["h_star_X1e6", sci(h6, 6)], ["h_star_X1e7", sci(h7, 6)],
       ["h_star", sci(h7, 6)], ["truncation_bracket_rel", sci(abs(h7 - h6) / h7, 3)],
       ["two_sylow", syl], ["v2_h", v2],
       ["odd_part_estimate", sci(h7 / 2^v2, 6)],
       ["note", "analytic GRH estimate (truncated Euler product); exact h not computed"])));
  writejson("outputs/clgrp_hstar.json",
    JO(["curves", Vec(rows)],
       ["method", "h* = sqrt|D|/pi * prod_{p<=X}(1-(D/p)/p)^-1, X=10^7; truncation error bounded by |h*(1e7)-h*(1e6)|"],
       ["pari", Str("gp ", strjoin(apply(x -> Str(x), version()[1..3]), "."))],
       ["script", "gp/clgrp_hstar.gp"]));
  print("wrote outputs/clgrp_hstar.json");
  foreach (Vec(rows), r, print(getk(r,"curve"), ": h* ~ ", getk(r,"h_star"), "  (odd part ~ ", getk(r,"odd_part_estimate"), ")"));
}
quit;
