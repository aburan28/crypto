\\ Extrapolates the native quadclassunit timings (logs/native_quadclassunit_scaling.txt, logs/native_classgroup_*.jsonl)
\\ to P-384 (117-digit D_K) and P-521 (158 digits) with ln T = a + c sqrt(ln|D| ln ln|D|), fitted on 5, 3 and 2 points.
\\ Run: gp -q gp/classgroup_extrapolate.gp
L(dig) = my(l = dig*log(10)); sqrt(l*log(l));
pts = [[50,22.2],[55,79.9],[59,219.4],[67,2317.5],[78,17304.1]];
fit(P) = {my(n=#P, X=vector(n,i,L(P[i][1])), Y=vector(n,i,log(P[i][2])), mx=vecsum(X)/n, my=vecsum(Y)/n, c=sum(i=1,n,(X[i]-mx)*(Y[i]-my))/sum(i=1,n,(X[i]-mx)^2)); [my-c*mx, c]};
{
for (k = 1, 3,
  my(P = if (k==1, pts, k==2, pts[3..5], pts[4..5]), ac = fit(P));
  printf("fit on %d pts: c = %.3f; ", #P, ac[2]);
  foreach([[117,"P-384"],[158,"P-521"]], q,
    my(t = exp(ac[1] + ac[2]*L(q[1])));
    printf("%s %.3g s = %.3g core-days = %.3g core-years; ", q[2], t, t/86400, t/86400/365.25));
  print());
}
