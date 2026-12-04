\\ Control for native/classgroup.c (PARI 2.19.1 quadclassunit, GRH): compare its h and Cl structure
\\ on 200 random odd fundamental D in (-10^18, -10^6] (logs/native_classgroup_control.txt, written
\\ by `native/target/classgroup --control 200`) with gp 2.15.4: qfbclassno (Shanks baby-step
\\ giant-step, a different algorithm) for h, and quadclassunit (other PARI version) for the structure.
\\ Writes outputs/classgroup_control.json.  Run: gp -q gp/classgroup_control.gp
read("gp/lib.gp");
{
  my(L = readstr("logs/native_classgroup_control.txt"), n = 0, okh = 0, okc = 0, bad = List(), w, D, h, cyc);
  for (i = 1, #L,
    w = strsplit(L[i], " ");
    D = eval(w[1]); h = eval(w[2]); cyc = eval(strjoin(w[3..#w], " "));
    n++;
    if (qfbclassno(D) == h, okh++, listput(bad, [D, "h"]));
    if (quadclassunit(D)[2] == cyc, okc++, listput(bad, [D, "cyc"])));
  writejson("outputs/classgroup_control.json", JO(["cases", n], ["h_agree_qfbclassno", okh],
    ["structure_agree_gp_quadclassunit", okc], ["mismatches", Vec(bad)],
    ["native", "native/classgroup.c --control 200 (PARI 2.19.1, setrand 20261203)"],
    ["reference", Str("gp ", strjoin(apply(x -> Str(x), version()[1..3]), "."), " qfbclassno and quadclassunit")],
    ["passed", jb(okh == n && okc == n && n == 200)]));
  print("cases ", n, "  h agree ", okh, "  structure agree ", okc);
}
quit;
