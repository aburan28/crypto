\\ gp -q gp/volcano3.gp : the whole 3-isogeny volcano of P-224 over F_p, by breadth-first search on
\\ the roots in F_p of the modular polynomial Phi_3(j, X). A vertex with 4 roots (3 + 1) is on the
\\ crater, a vertex with 1 root on the floor (height 1 = v_3(f_pi)). Writes outputs/p224_volcano3.json.
read("gp/lib.gp"); read("gp/params.gp");
{
my(C = select(c -> c[1] == "P-224", CURVES)[1], p = C[2], j0 = lift(ellinit([C[3], C[4]], p).j),
   P3 = polmodular(3), ids = Map(), js = List(), nb = List(), queue = List(), k = 0, V, ok);
mapput(ids, j0, 1); listput(js, j0); listput(queue, j0);
while (k < #queue,
  k++;
  my(j = queue[k], r = apply(lift, polrootsmod(subst(subst(P3, x, j), y, x) * Mod(1, p))), ns = List());
  if (#r != 4 && #r != 1, error("unexpected root count ", #r));
  for (i = 1, #r,
    if (!mapisdefined(ids, r[i]), mapput(ids, r[i], #js + 1); listput(js, r[i]);
      if (#js > 64, error("volcano larger than expected"));
      listput(queue, r[i]));
    listput(ns, mapget(ids, r[i])));
  listput(nb, Vec(ns)));
V = vector(#js, i, JO(["id", i - 1], ["j", js[i]], ["phi3_roots_in_Fp", #nb[i]],
                     ["level", if (#nb[i] == 4, 0, 1)], ["nbrs", apply(x -> x - 1, nb[i])],
                     ["is_P224", jb(i == 1)]));
ok = (#js == 8) && (#select(v -> getk(v, "level") == 0, V) == 2);
writejson("outputs/p224_volcano3.json", JO(["curve", "P-224"], ["ell", 3], ["p", p],
   ["method", "BFS on roots of Phi_3(j,X) in F_p (PARI polmodular, polrootsmod)"],
   ["vertices", V], ["crater_size", #select(v -> getk(v, "level") == 0, V)],
   ["expected", "crater of size ord([p_3]) = 2 (3 ramified in O_K, p_3 non-principal), 3 floor children per crater vertex, 8 curves"],
   ["passed", jb(ok)], ["pari", strjoin(apply(x -> Str(x), version()[1..3]), ".")]));
print("vertices ", #js, "  crater ", #select(v -> getk(v, "level") == 0, V), "  passed ", ok);
}
quit;
