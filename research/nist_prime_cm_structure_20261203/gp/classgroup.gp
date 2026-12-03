\\ Class group Cl(D_K) by quadclassunit (Buchmann's subexponential algorithm; correct under GRH).
\\ Usage: echo 'NAME="P-192"; D=-...;' | cat - gp/classgroup.gp | gp -q -s 4G
default(nbthreads, 1);
setrand(20261203);
T0 = getabstime();
Q = quadclassunit(D);
\\ Braces: gp reading a script from stdin ends a statement at a newline unless it is inside { }.
{
  print("{\"curve\":\"", NAME, "\",\"D_K\":", D, ",\"digits\":", #Str(-D), ",\"h\":", Q[1],
    ",\"cyc\":[", strjoin(apply(x->Str(x), Q[2]), ","), "],\"seconds\":", (getabstime()-T0)\1000,
    ",\"pari\":\"", strjoin(apply(x->Str(x), version()[1..3]), "."), "\",\"setrand\":20261203,\"conditional_on\":\"GRH\"}");
}
quit;
