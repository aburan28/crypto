\\ Euler product L_B(1, chi_D) to B = 10^10 for both fundamental discriminants, checkpoints at 1,2,5 x 10^k (as in research/p224_class_number_20261022).
default(parisize, "1G"); default(realprecision, 30);
DK256 = -455213823400003756884736869668539463648899917731097708475249543966132856781915;
DK255 = -45581865488086735760375465490143625275457651809622790057958535113426043391588;
run(name, D) = {
  my(L = 1.0, cps = List(), k = 3, m = 1, nextB, split = 0, inert = 0, divs = 0, T0 = getabstime());
  for(e = 3, 10, for(i = 1, 3, listput(cps, [1, 2, 5][i] * 10^e)));
  cps = Vec(cps); my(ci = 1); nextB = cps[1];
  print(name, "  D = ", D, "  (", #binary(abs(D)), " bits)");
  forprime(q = 2, 10^10,
    my(kr = kronecker(D, q));
    if(kr == 1, split++, if(kr == -1, inert++, divs++));
    if(kr, L *= 1 / (1 - kr/q));
    if(q > nextB,
      print("  B=", nextB, "  lnL_B=", log(L), "  L_B=", L, "  h_B=", sqrt(abs(D))/Pi*L, "  log2h_B=", log(sqrt(abs(D))/Pi*L)/log(2), "  split=", split, "  inert=", inert, "  div=", divs, "  t_ms=", getabstime() - T0);
      ci++; if(ci > #cps, nextB = 10^11, nextB = cps[ci])));
  print("  B=10^10  lnL_B=", log(L), "  L_B=", L, "  h_B=", sqrt(abs(D))/Pi*L, "  log2h_B=", log(sqrt(abs(D))/Pi*L)/log(2), "  split=", split, "  inert=", inert, "  div=", divs, "  t_ms=", getabstime() - T0);
  print("  heuristic random-sign sd of lnL tail at B=10^10: 1/sqrt(B ln B) = ", 1/sqrt(10^10*log(10^10)));
}
run("P-256 D_K", DK256);
run("Curve25519 D_K", DK255);
quit;
