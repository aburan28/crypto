\\ gp -q -s 4G gp/controls.gp : control for the End(E) detectors on the real P-224 isogeny class.
\\ The 3-volcano through P-224 has height 1 (f_pi = 3): crater curves have End = O_K, floor curves
\\ End = Z[pi]. Every detector used for P-224 is re-run on its four 3-isogenous neighbours (models
\\ of the same trace: [n]R = O for random R). Expected: one crater neighbour, three floor children.
\\ Detectors: roots of Phi_3(j,X) and of psi_3 in F_p (crater 4, floor 1); E^t(F_p) and E(F_{p^2})
\\ structures against Lenstra's prediction under each hypothesis (O_K or Z[pi]).
read("gp/lib.gp"); read("gp/params.gp"); read("gp/factor_hints.gp"); read("gp/cm_structure.gp");

model_with_trace(j, p, n) =
{
  my(k = Mod(j, p) / (1728 - j), E, d);
  E = ellinit([3*k, 2*k]);
  setrand(SEED);
  if (prod(i = 1, 4, ellmul(E, random(E), n) == [0]), return([E, lift(3*k), lift(2*k)]));
  d = 2; while (kronecker(d, p) != -1, d++);
  E = ellinit([3*k*d^2, 2*k*d^3]);
  if (!prod(i = 1, 4, ellmul(E, random(E), n) == [0]), error("no model with trace t"));
  [E, lift(3*k*d^2), lift(2*k*d^3)];
}

detect(A, B, p, n, t, tw, twp, n2p) =
{
  my(E = ellinit([A, B], p), j = lift(E.j), phir, psir, x0 = (t - 3)/2, gtw, gp2, d, Et, E2, tw_obs, p2_obs, v);
  phir = #polrootsmod(polmodular(3, 0, Mod(j, p)));
  psir = #polrootsmod(elldivpol(E, 3) * Mod(1, p));
  gtw = [gcd(x0 + 1, 3), 1];                        \\ [O_K, Z[pi]]
  gp2 = [gcd(t*x0 - p - 1, 3*t), gcd(p + 1, t)];    \\ [O_K, Z[pi]]
  d = 2; while (kronecker(d, p) != -1, d++);
  Et = ellinit([A*d^2, B*d^3], p);
  E2 = ellinit([A, B], ffgen(p^2, 'u));
  tw_obs = vector(2, h, my(c = struct_ok(Et, tw, gtw[h], twp, 16)); c[1] && c[2]);
  p2_obs = vector(2, h, my(c = struct_ok(E2, n*tw, gp2[h], n2p, 16)); c[1] && c[2]);
  v = if (phir == 4 && psir == 4 && tw_obs[1] && p2_obs[1] && !tw_obs[2], "crater",
        if (phir == 1 && psir == 1 && tw_obs[2] && p2_obs[2] && !tw_obs[1], "floor", "inconsistent"));
  JO(["j", j], ["phi3_roots", phir], ["psi3_roots", psir],
     ["twist_g_pred_OK_ZPi", gtw], ["twist_structure_matches_OK_ZPi", apply(jb, tw_obs)],
     ["Fp2_g_pred_OK_ZPi", gp2], ["Fp2_structure_matches_OK_ZPi", apply(jb, p2_obs)], ["verdict", v]);
}

{
my(C = select(c -> c[1] == "P-224", CURVES)[1], p = C[2], a = C[3], b = C[4], n = C[5], t = p + 1 - n,
   tw = p + 1 + t, twp = Mat(hint_of("P-224", "twist")[3])[,1]~, n2p, j0, roots, me, nb = List(), verdicts, ok);
n2p = concat([n], twp);
j0 = lift(ellinit([a, b], p).j);
roots = polrootsmod(polmodular(3, 0, Mod(j0, p)));
me = detect(a, b, p, n, t, tw, twp, n2p);
for (i = 1, #roots, my(m = model_with_trace(lift(roots[i]), p, n)); listput(nb, detect(m[2], m[3], p, n, t, tw, twp, n2p)));
verdicts = vecsort(apply(x -> getk(x, "verdict"), Vec(nb)));
ok = (getk(me, "verdict") == "crater") && (verdicts == ["crater", "floor", "floor", "floor"]);
writejson("outputs/controls.json", JO(["volcano_control_P224", JO(["P-224", me], ["neighbours", Vec(nb)],
   ["expected", "P-224 crater; neighbours one crater + three floor"], ["passed", jb(ok)])], ["seed", SEED],
   ["pari", strjoin(apply(x -> Str(x), version()[1..3]), ".")]));
print("P-224: ", getk(me, "verdict"), "  neighbours: ", verdicts, "  passed: ", ok);
if (!ok, error("control failed"));
}
quit;
