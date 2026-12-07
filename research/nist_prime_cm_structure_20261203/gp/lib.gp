\\ Shared helpers for the gp/ scripts: JSON output, certificates, quadratic orders.
\\ Integers are written as exact JSON numbers; booleans via jb(); objects are Lists of
\\ [key, value] pairs built with JO(...).

RAW = Strchr(1);
raw(s) = concat(RAW, s);
jb(c) = raw(if(c, "true", "false"));
JNULL = raw("null");
JO(v[..]) = List(v);

J(x) =
{
  my(tx = type(x));
  if (tx == "t_INT", return(Str(x)));
  if (tx == "t_INTMOD", return(Str(lift(x))));
  if (tx == "t_FRAC" || tx == "t_POL", return(Str("\"", x, "\"")));
  if (tx == "t_REAL", return(strprintf("%.10g", x)));
  if (tx == "t_STR",
    if (#x && Vecsmall(x)[1] == 1, return(Strchr(Vecsmall(x)[2..#x])));
    return(Str("\"", x, "\"")));
  if (tx == "t_LIST",
    return(Str("{", strjoin(apply(kv -> Str("\"", kv[1], "\":", J(kv[2])), Vec(x)), ","), "}")));
  if (tx == "t_VEC" || tx == "t_COL" || tx == "t_VECSMALL",
    return(Str("[", strjoin(apply(J, Vec(x)), ","), "]")));
  if (tx == "t_MAT",
    return(Str("[", strjoin(vector(matsize(x)[1], i, J(x[i,])), ","), "]")));
  error("J: unsupported type ", tx);
}

writejson(path, x) =
{
  my(f = fileopen(path, "w"));
  filewrite(f, J(x));
  fileclose(f);
}

\\ ---------------------------------------------------------------- primality
\\ ECPP certificate (PARI primecert, Atkin-Morain steps [N,t,s,a4,[x,y]]) or BPSW below 2^64.
certify(N) =
{
  if (N < 2^64,
    if (!isprime(N), error("not prime: ", N));
    return(JO(["N", N], ["method", "BPSW (deterministic below 2^64)"])));
  my(C = primecert(N));
  if (!primecertisvalid(C), error("invalid certificate for ", N));
  JO(["N", N], ["method", "ECPP (PARI primecert)"], ["steps", C]);
}

\\ Check a hinted factorization of N and certify every factor; returns the matrix.
checked_factorization(N, hint, ~CERTS) =
{
  my(M = Mat(hint));
  if (factorback(M) != N, error("factor hints do not multiply to ", N));
  for (i = 1, matsize(M)[1], mapput(CERTS, M[i,1], certify(M[i,1])));
  M = matreduce(M);
  M;
}

certs_json(CERTS) =
{
  my(K = Mat(CERTS));
  List(vector(matsize(K)[1], i, [Str(K[i,1]), K[i,2]]));
}

\\ ---------------------------------------------------------------- quadratic orders
\\ Elements of the order of odd discriminant D: [x, y] = x + y*w, w = (1+sqrt D)/2, w^2 = w + c.
omul(D, u, v) = my(c = (D-1)/4); [u[1]*v[1] + u[2]*v[2]*c, u[1]*v[2] + u[2]*v[1] + u[2]*v[2]];
onorm(D, u) = my(c = (D-1)/4); u[1]^2 + u[1]*u[2] - c*u[2]^2;
otrace(u) = 2*u[1] + u[2];
\\ pi = (t + sqrt(Dpi))/2 in the order of discriminant D (Dpi = f^2 D)
frob_in(D, t, Dpi) = my(f = sqrtint(Dpi / D)); if (f^2 * D != Dpi, error("frob_in")); [(t - f)/2, f];
\\ h(f^2 D)/h(D) for D < -4
index_factor(D, f) = f * prod(i = 1, #factor(f)~, my(l = factor(f)[i,1]); 1 - kronecker(D, l)/l);

\\ ---------------------------------------------------------------- Galois action mod l
\\ matrix of multiplication by pi = x + y w on O/lO, basis {1, w}
pimat(D, pi, l) = Mod([pi[1], pi[2]*(D-1)/4; pi[2], pi[1] + pi[2]], l);

\\ orbit sizes of <M> on P^1(F_l) (lines = 1) or on (F_l^2 - 0)/{+-1} (lines = 0)
orbits(M, l, lines) =
{
  my(canon, seen = Map(), sizes = List());
  canon = (v -> if (lines,
                  if (v[1] != 0, lift(v / v[1]), [0, 1]~),
                  my(a = lift(v), b = lift(-v)); if (lex(a, b) <= 0, a, b)));
  for (a = 0, l-1, for (b = 0, l-1,
    if (a || b,
      my(c = canon(Mod([a, b]~, l)), w, k = 0);
      if (!mapisdefined(seen, c),
        w = c;
        until (w == c, mapput(seen, w, 1); k++; w = canon(M * Mod(w, l)));
        listput(sizes, k)))));
  vecsort(Vec(sizes));
}

\\ multiset of irreducible-factor degrees of f over F_p
ddf_pattern(f) =
{
  my(g = gcd(f, f'), degs = List());
  if (poldegree(g) > 0,
    my(F = factormod(f));
    for (i = 1, matsize(F)[1], for (k = 1, F[i,2], listput(degs, poldegree(F[i,1]))));
    return([vecsort(Vec(degs)), 0]));
  my(M = factormodDDF(f));
  for (i = 1, matsize(M)[1], for (k = 1, poldegree(M[i,1]) / M[i,2], listput(degs, M[i,2])));
  [vecsort(Vec(degs)), 1];
}

\\ ---------------------------------------------------------------- genus theory
pstar(q) = if (q % 4 == 1, q, -q);
\\ Redei: 4-rank of Cl(D) for odd fundamental D with prime divisors ps
redei4(ps) =
{
  my(t = #ps, R = matrix(t, t));
  for (i = 1, t, for (j = 1, t, if (i != j, R[i,j] = (kronecker(pstar(ps[j]), ps[i]) == -1))));
  for (i = 1, t, R[i,i] = sum(j = 1, t, if (j != i, R[i,j])) % 2);
  [t - 1 - matrank(Mod(R, 2)), R];
}

\\ ---------------------------------------------------------------- group structure check
\\ E(F) = Z/g x Z/(N/g)? exponent e = N/g kills random points, and for each prime q | e
\\ some sampled point is not killed by e/q.
struct_ok(E, N, g, primes, trials) =
{
  my(e = N / g, pts, killed, exact);
  setrand(20261203);
  pts = vector(trials, i, random(E));
  killed = prod(i = 1, trials, ellmul(E, pts[i], e) == [0]);
  exact = prod(k = 1, #primes, if (e % primes[k], 1, sum(i = 1, trials, ellmul(E, pts[i], e / primes[k]) != [0]) > 0));
  [killed, exact];
}

\\ value of key k in a JO(...) object
getk(L, k) = my(v = Vec(L)); for (i = 1, #v, if (v[i][1] == k, return(v[i][2]))); error("getk: no key ", k);
