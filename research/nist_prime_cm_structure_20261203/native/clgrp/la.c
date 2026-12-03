/* Class group Cl(D) from the relations written by sieve.c.
 *
 * Every relation line "b x | q_1..q_s | p_1 p_2 ... | L" is rebuilt from scratch: a = prod q_i,
 * c = (b^2 - D)/(4a) must be an integer, n = a x^2 + b x + c must equal prod p_i * L, every p_i
 * must be a factor-base prime, L must be 1 or a prime above the factor-base bound. With
 * B = 2 a x + b, the relation is [(a, b)] + [(n, B)] = 0, i.e.
 *     sum_i eps_i [P_{q_i}] + sum_p e_p s_p [P_p] (+ s_L [P_L]) = 0,
 * where P_p = (p, t_p) for the canonical root t_p = min(sqrt(D) mod p) (P_2 = (2, 1) when 2 splits),
 * eps_i = +1 iff b = t mod q_i, s_p = +1 iff B = t_p mod p (B = 1 mod 4 for p = 2).
 * A relation may carry one or two large primes L > B (B^2 = D mod L): each becomes an extra column
 * P_L = (L, t_L), t_L = min(B mod L, L - B mod L), with sign +1 iff B = t_L mod L. Large-prime columns
 * lie above the Bach bound, so the Tietze moves below remove them: weight-2 columns merge partial
 * relations, and repeated merging closes the cycles of the double-large-prime graph.
 *
 * The relation lattice is then reduced by Tietze moves that do not change Z^N / L:
 *   - a column (generator) eliminated with a row in which its coefficient is +-1;
 *   - a column of a prime above the Bach bound 6 log^2|D| dropped with every row that uses it
 *     (under GRH the primes below the bound generate Cl, so the quotient still maps onto Cl and
 *     its order stays a multiple of h).
 * The order h_L = [Z^n : L] of the reduced quotient is the gcd of the n x n minors of the dense
 * remainder (computed modulo primes, below). h_L is a multiple of h; it equals h when the GRH check
 * against the analytic class-number estimate gives h_L < 2 h_min. The group structure is
 * certified separately (element orders with PARI's form arithmetic, gp/clgrp_certify.gp).
 *
 *   la --D <dec> --fb <bound> [--target cols] [--excess r] [--maxavg w] [--lmax l] [--json out]
 *      [--dump file] [--check] [--missing file] relfile...
 * --missing: the factor-base primes left without a relation are written to file (one per line),
 * the input of sieve.c --force.
 * --lmax: primes l <= lmax dividing the minor gcd get their exact l-part (default 1000); a larger
 * prime that divides several random minors but not the index is caught by the order witnesses
 * (gp/clgrp_certify.gp), since h_L stays a multiple of the index either way.
 */
#define _GNU_SOURCE
#include <gmp.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int64_t i64;
typedef uint32_t u32;
typedef uint64_t u64;

static void die(const char *m) { fprintf(stderr, "la: %s\n", m); exit(2); }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* ---------- factor base (same rule as sieve.c, recomputed with GMP) ---------- */
static u32 *fbp, *fbt, nfb, ncolt;   /* ncolt = nfb + number of large-prime columns */
int u64cmp(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }
static int fbtwo;
static u32 col_of(u32 p) { u32 lo = 0, hi = nfb; while (lo < hi) { u32 m = (lo + hi) / 2; if (fbp[m] < p) lo = m + 1; else hi = m; } return (lo < nfb && fbp[lo] == p) ? lo : UINT32_MAX; }

static void build_fb(mpz_t D, u32 B)
{
  mpz_t r, P; mpz_inits(r, P, NULL);
  char *comp = calloc(B + 1, 1);
  u32 cap = 1024; fbp = malloc(cap * 4); fbt = malloc(cap * 4); nfb = 0;
  if (mpz_fdiv_ui(D, 8) == 1) { fbp[0] = 2; fbt[0] = 1; nfb = 1; fbtwo = 1; }
  for (u32 p = 3; p <= B; p += 2) {
    if (comp[p]) continue;
    for (u64 k = (u64)p * p; k <= B; k += 2 * p) comp[k] = 1;
    mpz_set_ui(P, p);
    int l = mpz_legendre(D, P);
    if (l == -1) continue;
    u32 t = 0;
    if (l == 1) {  /* sqrt by brute-force-free route: mpz powm for p = 3 mod 4, else Tonelli via GMP */
      mpz_fdiv_r_ui(r, D, p);
      if (p % 4 == 3) { mpz_powm_ui(r, r, (p + 1) / 4, P); t = mpz_get_ui(r); }
      else {
        u32 q = p - 1, s = 0, z = 2; mpz_t c, tt, R, b, Z; mpz_inits(c, tt, R, b, Z, NULL);
        while (!(q & 1)) { q >>= 1; s++; }
        for (;; z++) { mpz_set_ui(Z, z); if (mpz_legendre(Z, P) == -1) break; }
        mpz_powm_ui(c, Z, q, P); mpz_powm_ui(tt, r, q, P); mpz_powm_ui(R, r, (q + 1) / 2, P);
        u32 m = s;
        while (mpz_cmp_ui(tt, 1)) {
          u32 i = 0; mpz_set(b, tt);
          while (mpz_cmp_ui(b, 1)) { mpz_mul(b, b, b); mpz_mod(b, b, P); i++; }
          mpz_set(b, c); for (u32 j = 0; j + 1 < m - i; j++) { mpz_mul(b, b, b); mpz_mod(b, b, P); }
          m = i; mpz_mul(c, b, b); mpz_mod(c, c, P); mpz_mul(tt, tt, c); mpz_mod(tt, tt, P); mpz_mul(R, R, b); mpz_mod(R, R, P);
        }
        t = mpz_get_ui(R); mpz_clears(c, tt, R, b, Z, NULL);
      }
      mpz_set_ui(r, t); mpz_mul(r, r, r); mpz_sub(r, r, D);
      if (!mpz_divisible_ui_p(r, p)) die("sqrt mod p failed");
      if (t > p - t) t = p - t;
    }
    if (nfb == cap) { cap *= 2; fbp = realloc(fbp, cap * 4); fbt = realloc(fbt, cap * 4); }
    fbp[nfb] = p; fbt[nfb] = t; nfb++;
  }
  free(comp); mpz_clears(r, P, NULL);
}

/* ---------- sparse rows ---------- */
typedef struct { u32 c; i64 v; } ent;
typedef struct { ent *e; u32 n; int alive; } srow;
static srow *rows; static u32 nrows, caprows;

static int ent_cmp(const void *a, const void *b) { u32 x = ((const ent *)a)->c, y = ((const ent *)b)->c; return x < y ? -1 : x > y; }
/* normalise: sort, merge equal columns, drop zeros */
static void row_norm(ent *e, u32 *n)
{
  qsort(e, *n, sizeof(ent), ent_cmp);
  u32 k = 0;
  for (u32 i = 0; i < *n; i++) {
    if (k && e[k - 1].c == e[i].c) e[k - 1].v += e[i].v; else e[k++] = e[i];
    if (k && e[k - 1].v == 0) k--;
  }
  *n = k;
}
static void add_row(ent *e, u32 n)
{
  if (!n) return;  /* the zero relation */
  if (nrows == caprows) { caprows = caprows ? 2 * caprows : 4096; rows = realloc(rows, caprows * sizeof(srow)); }
  rows[nrows].e = malloc(n * sizeof(ent)); memcpy(rows[nrows].e, e, n * sizeof(ent));
  rows[nrows].n = n; rows[nrows].alive = 1; nrows++;
}


static u64 nlines, nbad, nfull_in, npart_in, npp_in, nramL;
/* large-prime references (row, L, sign), turned into columns nfb + k after parsing */
static u32 *lpr_row; static u64 *lpr_L; static signed char *lpr_s; static u64 nlpr, caplpr;
static void add_lpref(u32 r, u64 L, int sg)
{
  if (nlpr == caplpr) { caplpr = caplpr ? 2 * caplpr : 65536; lpr_row = realloc(lpr_row, caplpr * 4); lpr_L = realloc(lpr_L, caplpr * 8); lpr_s = realloc(lpr_s, caplpr); }
  lpr_row[nlpr] = r; lpr_L[nlpr] = L; lpr_s[nlpr] = (signed char)sg; nlpr++;
}

static void parse_file(const char *fn, mpz_t D, u32 B)
{
  FILE *f = fopen(fn, "r"); if (!f) die("cannot open relation file");
  char *line = NULL; size_t cap = 0;
  mpz_t a, b, c, n, prod, Bq, t;
  mpz_inits(a, b, c, n, prod, Bq, t, NULL);
  ent *e = malloc(8192 * sizeof(ent));
  while (getline(&line, &cap, f) > 0) {
    char *s1 = strchr(line, '|'), *s2 = s1 ? strchr(s1 + 1, '|') : NULL, *s3 = s2 ? strchr(s2 + 1, '|') : NULL;
    nlines++;
    if (!s3) { nbad++; continue; }
    *s1 = *s2 = *s3 = 0;
    char *bx = line, *tok, *sv;
    tok = strtok_r(bx, " ", &sv); if (!tok || mpz_set_str(b, tok, 10)) { nbad++; continue; }
    tok = strtok_r(NULL, " \n", &sv); if (!tok) { nbad++; continue; }
    i64 x = strtoll(tok, 0, 10);
    u32 ne = 0; int ok = 1;
    mpz_set_ui(a, 1);
    /* a-part: eps_i [P_{q_i}] */
    u32 qs[64], nq = 0;
    for (tok = strtok_r(s1 + 1, " \n", &sv); tok; tok = strtok_r(NULL, " \n", &sv)) {
      u32 q = strtoul(tok, 0, 10), cq = col_of(q);
      if (cq == UINT32_MAX || q == 2 || !fbt[cq] || nq == 64) { ok = 0; break; }
      for (u32 k = 0; k < nq; k++) if (qs[k] == q) ok = 0;
      qs[nq++] = q; mpz_mul_ui(a, a, q);
    }
    if (!ok || !nq) { nbad++; continue; }
    /* c = (b^2 - D) / (4a), n = (a x + b) x + c */
    mpz_mul(t, b, b); mpz_sub(t, t, D); mpz_mul_ui(c, a, 4);
    if (!mpz_divisible_p(t, c) || mpz_even_p(b)) { nbad++; continue; }
    mpz_divexact(c, t, c);
    mpz_mul_si(n, a, x); mpz_add(n, n, b); mpz_mul_si(n, n, x); mpz_add(n, n, c);
    mpz_mul_si(Bq, a, 2 * x); mpz_add(Bq, Bq, b);               /* B = 2 a x + b */
    for (u32 k = 0; k < nq; k++) {
      u32 q = qs[k], cq = col_of(q), bm = mpz_fdiv_ui(b, q);
      i64 eps = bm == fbt[cq] ? 1 : (bm == q - fbt[cq] ? -1 : 0);
      if (!eps) { ok = 0; break; }
      e[ne++] = (ent){cq, eps};
    }
    /* n-part: e_p s_p [P_p] */
    mpz_set_ui(prod, 1);
    for (tok = strtok_r(s2 + 1, " \n", &sv); tok && ok; tok = strtok_r(NULL, " \n", &sv)) {
      u32 p = strtoul(tok, 0, 10), cp = col_of(p);
      if (cp == UINT32_MAX || ne >= 8000) { ok = 0; break; }
      mpz_mul_ui(prod, prod, p);
      i64 sgn;
      if (p == 2) sgn = mpz_fdiv_ui(Bq, 4) == 1 ? 1 : -1;
      else if (!fbt[cp]) sgn = 1;                                 /* ramified: order 2 */
      else { u32 bm = mpz_fdiv_ui(Bq, p); sgn = bm == fbt[cp] ? 1 : (bm == p - fbt[cp] ? -1 : 0); }
      if (!sgn) { ok = 0; break; }
      e[ne++] = (ent){cp, sgn};
    }
    if (!ok) { nbad++; continue; }
    u64 Ls[2]; int nL = 0, extra = 0;
    for (tok = strtok_r(s3 + 1, " \n", &sv); tok; tok = strtok_r(NULL, " \n", &sv)) { if (nL == 2) { extra = 1; break; } Ls[nL++] = strtoull(tok, 0, 10); }
    if (!nL || extra) { nbad++; continue; }
    if (nL == 1 && Ls[0] == 1) nL = 0;
    for (int k = 0; k < nL; k++) mpz_mul_ui(prod, prod, Ls[k]);
    if (mpz_cmp(prod, n)) { nbad++; continue; }                    /* the integers must multiply to f(x) */
    int okL = 1, sL[2] = {0, 0};
    for (int k = 0; k < nL && okL == 1; k++) {
      mpz_set_ui(t, Ls[k]);
      if (Ls[k] <= B || !mpz_probab_prime_p(t, 30)) { okL = 0; break; }
      u64 bm = mpz_fdiv_ui(Bq, Ls[k]);                              /* B^2 = D mod L */
      if (!bm) { okL = -1; break; }
      sL[k] = bm == (bm < Ls[k] - bm ? bm : Ls[k] - bm) ? 1 : -1;
    }
    if (!okL) { nbad++; continue; }
    if (okL < 0) { nramL++; continue; }                              /* a large ramified prime: skipped */
    row_norm(e, &ne);
    if (!nL) { add_row(e, ne); nfull_in++; continue; }
    if (nrows == caprows) { caprows = caprows ? 2 * caprows : 4096; rows = realloc(rows, caprows * sizeof(srow)); }
    rows[nrows].e = malloc((ne + 2) * sizeof(ent)); memcpy(rows[nrows].e, e, ne * sizeof(ent));
    rows[nrows].n = ne; rows[nrows].alive = 1;
    for (int k = 0; k < nL; k++) add_lpref(nrows, Ls[k], sL[k]);
    nrows++;
    if (nL == 1) npart_in++; else npp_in++;
  }
  free(line); free(e); fclose(f);
  mpz_clears(a, b, c, n, prod, Bq, t, NULL);
}

/* ---------- structured Gaussian elimination (Tietze moves) ---------- */
static u32 *colw, **cl, *cln, *clcap, *clmark; static char *coldead;
static void cl_add(u32 c, u32 r) { if (cln[c] == clcap[c]) { clcap[c] = clcap[c] ? 2 * clcap[c] : 4; cl[c] = realloc(cl[c], clcap[c] * 4); } cl[c][cln[c]++] = r; }
static i64 row_get(srow *R, u32 c) { u32 lo = 0, hi = R->n; while (lo < hi) { u32 m = (lo + hi) / 2; if (R->e[m].c < c) lo = m + 1; else hi = m; } return (lo < R->n && R->e[lo].c == c) ? R->e[lo].v : 0; }
/* rows that currently hold column c (cleans the list; clmark[r] == c + 1 marks r as seen) */
static u32 cl_clean(u32 c)
{
  u32 k = 0;
  for (u32 i = 0; i < cln[c]; i++) {
    u32 r = cl[c][i];
    if (clmark[r] == c + 1 || !rows[r].alive || !row_get(&rows[r], c)) continue;
    clmark[r] = c + 1; cl[c][k++] = r;
  }
  for (u32 i = 0; i < k; i++) clmark[cl[c][i]] = 0;
  return cln[c] = k;
}
static i64 maxcoef;
/* R' <- R' - f * P */
static void row_axpy(srow *Rp, i64 f, srow *P, u32 rid)
{
  ent *o = malloc((Rp->n + P->n) * sizeof(ent)); u32 i = 0, j = 0, k = 0;
  while (i < Rp->n || j < P->n) {
    if (j >= P->n || (i < Rp->n && Rp->e[i].c < P->e[j].c)) o[k++] = Rp->e[i++];
    else if (i >= Rp->n || P->e[j].c < Rp->e[i].c) { o[k] = P->e[j++]; o[k].v *= -f; cl_add(o[k].c, rid); k++; }
    else { i64 v = Rp->e[i].v - f * P->e[j].v; if (v) o[k++] = (ent){Rp->e[i].c, v}; i++; j++; }
  }
  for (u32 t = 0; t < k; t++) { i64 a = o[t].v < 0 ? -o[t].v : o[t].v; if (a > maxcoef) maxcoef = a; }
  if (maxcoef > (1LL << 40)) die("coefficient growth beyond 2^40 in elimination");
  free(Rp->e); Rp->e = o; Rp->n = k;
}

/* ---------- exact determinant of a dense integer matrix (Dixon p-adic lifting) ----------
   LU mod p (p < 2^21, lazy reduction), then S x = b solved p-adically for a random b; the common
   denominator of x is the largest invariant factor s_n of S (with high probability), and
   det S = s_n * c with c = det(S) / s_n recovered from det S mod two primes. */
static u64 powmod64(u64 b, u64 e, u64 p) { u64 r = 1; b %= p; while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } return r; }
/* LU of S mod p: LU[i*n+j], perm; returns det mod p (0 if singular) */
static u64 lu_modp(const int32_t *S, u32 n, u32 p, u32 *LU, u32 *perm, u64 *W)
{
  u64 det = 1;
  #pragma omp parallel for schedule(static)
  for (u32 i = 0; i < n; i++) for (u32 j = 0; j < n; j++) { i64 v = S[(u64)i * n + j] % (i64)p; W[(u64)i * n + j] = (u64)(v < 0 ? v + p : v); }
  for (u32 i = 0; i < n; i++) perm[i] = i;
  u32 *rc32 = malloc(n * 4);
  for (u32 c = 0; c < n; c++) {
    u32 piv = n;
    for (u32 i = c; i < n; i++) { u64 *x = &W[(u64)i * n + c]; *x %= p; if (*x && piv == n) piv = i; }
    if (piv == n) { free(rc32); return 0; }
    if (piv != c) {
      for (u32 j = 0; j < n; j++) { u64 t = W[(u64)piv * n + j]; W[(u64)piv * n + j] = W[(u64)c * n + j]; W[(u64)c * n + j] = t; }
      u32 t = perm[piv]; perm[piv] = perm[c]; perm[c] = t; det = (p - det) % p;
    }
    u64 *rc = W + (u64)c * n;
    for (u32 j = c; j < n; j++) { rc[j] %= p; rc32[j] = (u32)rc[j]; }
    u64 pv = rc[c]; det = det * pv % p;
    u64 inv = powmod64(pv, p - 2, p);
    #pragma omp parallel for schedule(static)
    for (u32 i = c + 1; i < n; i++) {
      u64 *ri = W + (u64)i * n;
      if (!ri[c]) continue;
      u64 l = ri[c] * inv % p; u32 f = (u32)((p - l) % p);
      for (u32 j = c + 1; j < n; j++) ri[j] += (u64)f * rc32[j];
      ri[c] = l;   /* multiplier: row_i -= l * row_c */
    }
  }
  free(rc32);
  #pragma omp parallel for schedule(static)
  for (u32 i = 0; i < n; i++) for (u32 j = 0; j < n; j++) LU[(u64)i * n + j] = (u32)(W[(u64)i * n + j] % p);
  return det;
}
/* y = S^-1 r mod p from the LU of P S */
static void lu_solve(const u32 *LU, const u32 *perm, const u64 *dinv, u32 n, u32 p, const i64 *r, u64 *y, u64 *z)
{
  for (u32 i = 0; i < n; i++) { i64 v = r[perm[i]] % (i64)p; z[i] = (u64)(v < 0 ? v + p : v); }
  for (u32 i = 0; i < n; i++) {       /* L z = P r, unit lower */
    const u32 *li = LU + (u64)i * n; u64 acc = 0;
    for (u32 c = 0; c < i; c++) acc += (u64)li[c] * z[c];
    z[i] = (z[i] + p - acc % p) % p;
  }
  for (u32 i = n; i-- > 0;) {         /* U y = z */
    const u32 *ui = LU + (u64)i * n; u64 acc = 0;
    for (u32 j = i + 1; j < n; j++) acc += (u64)ui[j] * y[j];
    y[i] = (z[i] + p - acc % p) % p * dinv[i] % p;
  }
}
/* rational reconstruction of a mod m with |num| <= N, 0 < den <= N; returns 0 on failure */
static int ratrec(mpz_t num, mpz_t den, const mpz_t a, const mpz_t m, const mpz_t N)
{
  mpz_t r0, r1, t0, t1, q, t; int ok = 0;
  mpz_inits(r0, r1, t0, t1, q, t, NULL);
  mpz_set(r0, m); mpz_mod(r1, a, m); mpz_set_ui(t0, 0); mpz_set_ui(t1, 1);
  while (mpz_cmp(r1, N) > 0) {
    mpz_fdiv_qr(q, t, r0, r1); mpz_set(r0, r1); mpz_set(r1, t);
    mpz_submul(t0, q, t1); mpz_swap(t0, t1);
  }
  if (mpz_sgn(t1) < 0) { mpz_neg(t1, t1); mpz_neg(r1, r1); }
  if (mpz_sgn(t1) && mpz_cmp(t1, N) <= 0) { mpz_gcd(t, r1, t1); if (!mpz_cmp_ui(t, 1)) { mpz_set(num, r1); mpz_set(den, t1); ok = 1; } }
  mpz_clears(r0, r1, t0, t1, q, t, NULL);
  return ok;
}
/* exact det of the n x n integer matrix S (row-major int32) into det; returns 0 if S is singular */
static int exact_det(const int32_t *S, u32 n, mpz_t det, u64 seed)
{
  static const u32 P1 = 2097143, P2 = 2097133;   /* primes below 2^21 */
  u32 *LU = malloc((u64)n * n * 4), *perm = malloc(n * 4);
  u64 *W = malloc((u64)n * n * 8), *dinv = malloc(n * 8), *y = malloc(n * 8), *z = malloc(n * 8);
  i64 *r = malloc(n * 8), *b = malloc(n * 8);
  u64 d1 = lu_modp(S, n, P1, LU, perm, W);
  if (!d1) { free(LU); free(perm); free(W); free(dinv); free(y); free(z); free(r); free(b); return 0; }
  for (u32 i = 0; i < n; i++) dinv[i] = powmod64(LU[(u64)i * n + i], P1 - 2, P1);
  u64 st = seed * 0x9e3779b97f4a7c15ULL + 1;
  for (u32 i = 0; i < n; i++) { st = st * 6364136223846793005ULL + 1442695040888963407ULL; b[i] = (i64)((st >> 40) % 2001) - 1000; r[i] = b[i]; }
  mpz_t *X = malloc(n * sizeof(mpz_t)); for (u32 i = 0; i < n; i++) mpz_init(X[i]);
  mpz_t pk, N, num, den, t, d2, v; mpz_inits(pk, N, num, den, t, d2, v, NULL);
  mpz_set_ui(pk, 1);
  int done = 0; u32 step = 0, next_try = 32;
  while (!done) {
    /* three digits at a time: Y = y0 + p y1 + p^2 y2 < 2^63 */
    u64 *Yd = W;  /* reuse W's first n entries as scratch */
    for (u32 i = 0; i < n; i++) Yd[i] = 0;
    u64 pw = 1;
    for (int dgt = 0; dgt < 3; dgt++, step++) {
      lu_solve(LU, perm, dinv, n, P1, r, y, z);
      #pragma omp parallel for schedule(static)
      for (u32 i = 0; i < n; i++) {
        const int32_t *si = S + (u64)i * n; i64 acc = 0;
        for (u32 j = 0; j < n; j++) acc += (i64)si[j] * (i64)y[j];
        i64 rr = r[i] - acc;
        if (rr % (i64)P1) { fprintf(stderr, "la: lifting residue not divisible by p\n"); exit(2); }
        r[i] = rr / (i64)P1;
      }
      for (u32 i = 0; i < n; i++) Yd[i] += y[i] * pw;
      pw *= P1;
    }
    for (u32 i = 0; i < n; i++) mpz_addmul_ui(X[i], pk, Yd[i]);
    mpz_mul_ui(pk, pk, pw);
    if (step < next_try) continue;
    next_try = step + step / 4 + 3;
    /* try: common denominator by vector rational reconstruction, then check S x = b mod 2 primes */
    mpz_fdiv_q_2exp(N, pk, 1); mpz_sqrt(N, N);
    mpz_set_ui(den, 1); int ok = 1;
    for (u32 i = 0; i < n && ok; i++) {
      mpz_mul(v, X[i], den); mpz_mod(v, v, pk); mpz_fdiv_q_2exp(t, pk, 1); if (mpz_cmp(v, t) > 0) mpz_sub(v, v, pk);
      if (mpz_cmpabs(v, N) <= 0) continue;
      mpz_mul(t, X[i], den);
      if (!ratrec(num, d2, t, pk, N)) { ok = 0; break; }
      mpz_mul(den, den, d2);
      if (mpz_cmp(den, N) > 0) ok = 0;
    }
    if (!ok) continue;
    /* verify modulo two 61-bit primes: S (den x) = den b, numerators den*X mod pk (symmetric) */
    static const u64 Q[2] = {2305843009213693951ULL, 2305843009213693921ULL};
    int good = 1;
    for (int qq = 0; qq < 2 && good; qq++) {
      u64 q = Q[qq]; u64 *xn = y;
      mpz_fdiv_q_2exp(t, pk, 1);
      for (u32 i = 0; i < n; i++) { mpz_mul(v, X[i], den); mpz_mod(v, v, pk); if (mpz_cmp(v, t) > 0) mpz_sub(v, v, pk); xn[i] = mpz_fdiv_ui(v, q); }
      u64 dq = mpz_fdiv_ui(den, q);
      for (u32 i = 0; i < n && good; i++) {
        const int32_t *si = S + (u64)i * n; unsigned __int128 acc = 0;
        for (u32 j = 0; j < n; j++) { i64 sv = si[j]; u64 su = sv < 0 ? q - (u64)(-sv) : (u64)sv; acc += (unsigned __int128)su * xn[j]; if ((j & 63) == 63) acc %= q; }
        u64 lhs = (u64)(acc % q); i64 bv = b[i]; u64 bu = bv < 0 ? q - (u64)(-bv) : (u64)bv;
        u64 rhs = (u64)((unsigned __int128)dq * bu % q);
        good = lhs == rhs;
      }
    }
    if (good) done = 1;
  }
  /* c = det / den from det mod P1 and P2 (a second LU); c must agree and be small */
  u64 dm1 = mpz_fdiv_ui(den, P1), c1 = d1 * powmod64(dm1, P1 - 2, P1) % P1;
  u64 d2m = lu_modp(S, n, P2, LU, perm, W), dm2 = mpz_fdiv_ui(den, P2), c2 = d2m * powmod64(dm2, P2 - 2, P2) % P2;
  /* CRT of c over P1 P2 (symmetric) */
  u64 M12 = (u64)P1 * P2, inv1 = powmod64(P1 % P2, P2 - 2, P2);
  u64 tcr = (c2 + P2 - c1 % P2) % P2 * inv1 % P2, c = c1 + (u64)P1 * tcr;
  i64 cs = c > M12 / 2 ? (i64)c - (i64)M12 : (i64)c;
  if (cs == 0 || (cs < 0 ? -cs : cs) > (1LL << 20)) { fprintf(stderr, "la: cofactor det/s_n not small (%lld)\n", (long long)cs); exit(2); }
  mpz_mul_si(det, den, cs);
  fprintf(stderr, "la: exact det: %zu bits, s_n %zu bits, cofactor %lld, %u lifting digits\n", mpz_sizeinbase(det, 2), mpz_sizeinbase(den, 2), (long long)cs, step);
  for (u32 i = 0; i < n; i++) mpz_clear(X[i]);
  free(X); mpz_clears(pk, N, num, den, t, d2, v, NULL);
  free(LU); free(perm); free(W); free(dinv); free(y); free(z); free(r); free(b);
  return 1;
}

/* ---------- exact l-part of [Z^n : L] for a small prime l ----------
   L is spanned by the m rows of the dense m x n integer matrix A. Elimination over the chain ring
   Z / l^k (k = e + 1, where l^e is an upper bound for the l-part, e.g. from a minor): pivots of
   valuation 0 first (row operations only), then full pivoting by least valuation on what is left.
   The sum of the pivot valuations is v_l([Z^n : L]) exactly (Smith form over Z_l). Returns -1 if
   the bound is wrong (the remainder vanishes mod l^k before n pivots), or if l^k >= 2^32. */
/* row_s -= (W[s,c] / l^v) u^-1 row_r for every live row s != r, where W[r,c] = l^v u (u a unit) */
static void lelim(u32 *W, char *rd, u32 m, u32 n, u32 l, u64 M, u32 r, u32 c, u32 v)
{
  u64 lv = 1; for (u32 t = 0; t < v; t++) lv *= l;
  u64 b = (W[(u64)r * n + c] / lv) % M, ui = 1, e = M / l * (l - 1) - 1;   /* u^-1 = u^(phi(M) - 1) */
  while (e) { if (e & 1) ui = ui * b % M; b = b * b % M; e >>= 1; }
  const u32 *pr = W + (u64)r * n;
  #pragma omp parallel for schedule(dynamic, 64)
  for (u32 s = 0; s < m; s++) {
    if (rd[s] || s == r) continue;
    u32 *ps = W + (u64)s * n; if (!ps[c]) continue;
    u64 f = (u64)(ps[c] / lv) * ui % M, g = (M - f) % M;
    for (u32 j = 0; j < n; j++) if (pr[j]) ps[j] = (u32)((ps[j] + g * pr[j]) % M);
    if (ps[c]) { fprintf(stderr, "la: lval_det elimination left a residue\n"); exit(2); }
  }
  rd[r] = 1;
}
static int lval_det(const int32_t *A, u32 m, u32 n, u32 l, u32 e)
{
  u64 M = 1; for (u32 i = 0; i <= e; i++) { M *= l; if (M >= (1ULL << 32)) return -1; }
  u32 *W = malloc((u64)m * n * 4); char *rd = calloc(m, 1), *cd = calloc(n, 1);
  if (!W || !rd || !cd) die("out of memory in lval_det");
  #pragma omp parallel for schedule(static)
  for (u64 i = 0; i < (u64)m * n; i++) { i64 v = A[i] % (i64)M; W[i] = (u32)(v < 0 ? v + (i64)M : v); }
  u32 npiv = 0, val = 0;
  for (int progress = 1; progress;) {
    progress = 0;
    for (u32 c = 0; c < n; c++) {
      if (cd[c]) continue;
      u32 piv = m;
      for (u32 r = 0; r < m; r++) if (!rd[r] && W[(u64)r * n + c] % l) { piv = r; break; }
      if (piv == m) continue;
      lelim(W, rd, m, n, l, M, piv, c, 0); cd[c] = 1; npiv++; progress = 1;
    }
  }
  while (npiv < n) {
    u32 br = m, bc = n, bv = 64;
    for (u32 r = 0; r < m; r++) {
      if (rd[r]) continue;
      for (u32 c = 0; c < n; c++) {
        u32 x = W[(u64)r * n + c]; if (cd[c] || !x) continue;
        u32 v = 0; while (x % l == 0) { x /= l; v++; }
        if (v < bv) { bv = v; br = r; bc = c; }
      }
    }
    if (br == m) { free(W); free(rd); free(cd); return -1; }
    lelim(W, rd, m, n, l, M, br, bc, bv); cd[bc] = 1; npiv++; val += bv;
  }
  free(W); free(rd); free(cd);
  return (int)val;
}

int main(int argc, char **argv)
{
  mpz_t D; mpz_init(D);
  u32 B = 0, target = 1500, excess = 0, lmax = 1000; double maxavg = 150; const char *jsonf = NULL, *dumpf = NULL, *missf = NULL; int checkonly = 0;
  int nfiles = 0; char *files[4096];
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--D") && i + 1 < argc) { if (mpz_set_str(D, argv[++i], 10)) die("bad D"); }
    else if (!strcmp(argv[i], "--fb") && i + 1 < argc) B = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--target") && i + 1 < argc) target = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--json") && i + 1 < argc) jsonf = argv[++i];
    else if (!strcmp(argv[i], "--excess") && i + 1 < argc) excess = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--maxavg") && i + 1 < argc) maxavg = atof(argv[++i]);
    else if (!strcmp(argv[i], "--dump") && i + 1 < argc) dumpf = argv[++i];
    else if (!strcmp(argv[i], "--check")) checkonly = 1;
    else if (!strcmp(argv[i], "--missing") && i + 1 < argc) missf = argv[++i];
    else if (!strcmp(argv[i], "--lmax") && i + 1 < argc) lmax = strtoul(argv[++i], 0, 10);
    else if (nfiles < 4096) files[nfiles++] = argv[i];
  }
  if (mpz_sgn(D) >= 0 || mpz_fdiv_ui(D, 4) != 1 || !B || !nfiles) die("usage: la --D <D> --fb <bound> relfile...");
  double t0 = now();
  build_fb(D, B);
  if (!excess) excess = 64 + nfb / 20;
  double lnD = log(fabs(mpz_get_d(D)));
  u32 bach = (u32)ceil(6 * lnD * lnD);
  if (bach > B) die("factor-base bound below the Bach bound 6 log^2|D|");
  u32 nbach = 0; while (nbach < nfb && fbp[nbach] <= bach) nbach++;   /* columns [0, nbach) must stay */

  /* the ramified prime forms have order dividing 2: P_q^2 = (q) is principal */
  u64 nram = 0;
  for (u32 c = 0; c < nfb; c++) if (fbp[c] != 2 && !fbt[c]) { ent e2 = {c, 2}; add_row(&e2, 1); nram++; }
  for (int i = 0; i < nfiles; i++) parse_file(files[i], D, B);
  /* large primes -> columns nfb .. ncolt - 1 (sorted, distinct) */
  u64 *lpv = malloc((nlpr + 1) * 8), nlp = 0;
  for (u64 i = 0; i < nlpr; i++) lpv[i] = lpr_L[i];
  qsort(lpv, nlpr, 8, u64cmp);
  for (u64 i = 0; i < nlpr; i++) if (!nlp || lpv[nlp - 1] != lpv[i]) lpv[nlp++] = lpv[i];
  if (nfb + nlp >= (1u << 31)) die("too many large primes");
  ncolt = nfb + (u32)nlp;
  for (u64 i = 0; i < nlpr; i++) {
    u64 lo = 0, hi = nlp; while (lo < hi) { u64 m = (lo + hi) / 2; if (lpv[m] < lpr_L[i]) lo = m + 1; else hi = m; }
    srow *R = &rows[lpr_row[i]]; R->e[R->n++] = (ent){nfb + (u32)lo, lpr_s[i]};
  }
  for (u64 i = 0; i < nlpr; i++) { srow *R = &rows[lpr_row[i]]; u32 k = R->n; row_norm(R->e, &k); R->n = k; if (!k) R->alive = 0; }
  free(lpr_row); free(lpr_L); free(lpr_s);
  /* drop duplicate rows (equal up to sign) */
  u64 ndup = 0;
  {
    u64 *h = malloc(nrows * sizeof(u64)); u32 *ord = malloc(nrows * 4);
    for (u32 r = 0; r < nrows; r++) {
      i64 sg = rows[r].e[0].v < 0 ? -1 : 1; u64 x = 1469598103934665603ULL;
      for (u32 k = 0; k < rows[r].n; k++) { x = (x ^ rows[r].e[k].c) * 1099511628211ULL; x = (x ^ (u64)(sg * rows[r].e[k].v)) * 1099511628211ULL; }
      h[r] = x; ord[r] = r;
    }
    /* sort indices by hash, compare neighbours exactly */
    for (u32 gap = nrows / 2; gap; gap /= 2)
      for (u32 i = gap; i < nrows; i++) { u32 v = ord[i]; u32 j = i; while (j >= gap && h[ord[j - gap]] > h[v]) { ord[j] = ord[j - gap]; j -= gap; } ord[j] = v; }
    for (u32 i = 1; i < nrows; i++) {
      srow *x = &rows[ord[i - 1]], *y = &rows[ord[i]];
      if (h[ord[i - 1]] != h[ord[i]] || x->n != y->n) continue;
      i64 s = (x->e[0].v < 0) == (y->e[0].v < 0) ? 1 : -1; int same = 1;
      for (u32 k = 0; k < x->n && same; k++) same = x->e[k].c == y->e[k].c && x->e[k].v == s * y->e[k].v;
      if (same && x->alive) { y->alive = 0; ndup++; }
    }
    free(h); free(ord);
  }
  fprintf(stderr, "la: %llu lines, %llu rejected, %llu full, %llu partial, %llu pp, %llu large ramified skipped, %llu large-prime columns, %llu duplicates; fb %u primes, Bach bound %u (%u primes), %.1f s\n",
          (unsigned long long)nlines, (unsigned long long)nbad, (unsigned long long)nfull_in, (unsigned long long)npart_in,
          (unsigned long long)npp_in, (unsigned long long)nramL, (unsigned long long)nlp, (unsigned long long)ndup, nfb, bach, nbach, now() - t0);
  if (nbad) die("rejected relation lines (see above)");
  if (checkonly) return 0;

  /* ---- elimination ---- */
  colw = calloc(ncolt, 4); cl = calloc(ncolt, sizeof(u32 *)); cln = calloc(ncolt, 4); clcap = calloc(ncolt, 4); coldead = calloc(ncolt, 1);
  clmark = calloc(nrows, 4);
  for (u32 r = 0; r < nrows; r++) if (rows[r].alive) for (u32 k = 0; k < rows[r].n; k++) cl_add(rows[r].e[k].c, r);
  u32 ncols = ncolt, nalive = 0; for (u32 r = 0; r < nrows; r++) nalive += rows[r].alive;
  u64 ndrop_cols = 0, nelim = 0, ndrop_rows = 0, npruned = 0;
  double avgw = 0;
  /* phase 0 removes the large-prime columns only (singletons, merges of every weight, which also
     closes the cycles of the double-large-prime graph); phase 1 prunes the surplus and eliminates
     over all columns */
  for (int ph = 0; ph < 2; ph++)
  for (u32 wmax = 1; ; wmax++) {
    int changed = 1;
    while (changed) {
      changed = 0;
      for (u32 c = ph ? 0 : nfb; c < ncolt; c++) {
        if (coldead[c]) continue;
        u32 w = cl_clean(c);
        if (w == 0) {
          if (c >= nbach) { coldead[c] = 1; ncols--; ndrop_cols++; changed = 1; }
          continue;
        }
        if (w > wmax) continue;
        /* pivot: a row with coefficient +-1 in c, shortest first */
        u32 piv = UINT32_MAX;
        for (u32 i = 0; i < w; i++) { srow *R = &rows[cl[c][i]]; i64 v = row_get(R, c); if ((v == 1 || v == -1) && (piv == UINT32_MAX || R->n < rows[piv].n)) piv = cl[c][i]; }
        if (piv == UINT32_MAX) {
          if (c >= nbach && w == 1) {  /* drop a prime above the Bach bound with its only row */
            rows[cl[c][0]].alive = 0; nalive--; ndrop_rows++;
            coldead[c] = 1; ncols--; ndrop_cols++; changed = 1;
          }
          continue;
        }
        if (ph && wmax > 1 && (ncols <= target || avgw > maxavg)) continue;
        i64 pv = row_get(&rows[piv], c);
        for (u32 i = 0; i < w; i++) {
          u32 r = cl[c][i]; if (r == piv) continue;
          i64 f = row_get(&rows[r], c) * pv;   /* pv = +-1, so r - f * piv clears c */
          row_axpy(&rows[r], f, &rows[piv], r);
        }
        rows[piv].alive = 0; nalive--; coldead[c] = 1; ncols--; nelim++; changed = 1;
      }
      /* keep the surplus of rows over columns at `excess`: drop the heaviest rows, but never one
         that holds a column of weight <= 2 (it could leave a generator without a relation) */
      u32 want = ncols + excess;
      if (ph && nalive > want) {   /* after the large-prime columns are gone */
        u32 *wc = calloc(ncolt, 4), *ord = malloc(nalive * 4), na = 0;
        for (u32 r = 0; r < nrows; r++) if (rows[r].alive) { ord[na++] = r; for (u32 k = 0; k < rows[r].n; k++) wc[rows[r].e[k].c]++; }
        for (u32 gap = na / 2; gap; gap /= 2)   /* heaviest first */
          for (u32 i = gap; i < na; i++) { u32 v = ord[i], j = i; while (j >= gap && rows[ord[j - gap]].n < rows[v].n) { ord[j] = ord[j - gap]; j -= gap; } ord[j] = v; }
        for (u32 i = 0; i < na && nalive > want; i++) {
          srow *R = &rows[ord[i]]; int keep = 0;
          for (u32 k = 0; k < R->n && !keep; k++) keep = wc[R->e[k].c] <= 2;
          if (keep) continue;
          for (u32 k = 0; k < R->n; k++) wc[R->e[k].c]--;
          R->alive = 0; nalive--; npruned++; changed = 1;
        }
        free(wc); free(ord);
      }
      u64 tw = 0; for (u32 r = 0; r < nrows; r++) if (rows[r].alive) tw += rows[r].n;
      avgw = nalive ? (double)tw / nalive : 0;
      if (ph && wmax > 1 && (ncols <= target || avgw > maxavg)) break;
    }
    u32 nlive_lp = 0; for (u32 c = nfb; c < ncolt; c++) nlive_lp += !coldead[c];
    fprintf(stderr, "la: phase %d, weight <= %u: %u columns (%u large primes), %u rows, average row weight %.1f, max |coef| %lld, %.1f s\n",
            ph, wmax, ncols, nlive_lp, nalive, avgw, (long long)maxcoef, now() - t0);
    if (!ph && (!nlive_lp || wmax >= 64)) break;
    if (ph && (ncols <= target || avgw > maxavg || wmax >= 200)) break;
  }
  /* ---- dense phase: h_L = det(lattice) = gcd of the n x n minors of the n x m relation matrix ----
     Each minor is computed modulo 21-bit primes (Gaussian elimination, rows updated in parallel)
     and lifted by CRT until two more primes leave it unchanged; the gcd is taken over the minor
     of the lightest rows and random row subsets until it is stable for two more subsets. */
  u32 *cidx = malloc(ncolt * 4), nc = 0;
  for (u32 c = 0; c < ncolt; c++) cidx[c] = coldead[c] ? UINT32_MAX : nc++;
  if (nalive < nc) die("fewer relations than generators left: collect more relations");
  u32 m = nalive, *ridx = malloc(m * 4), k = 0;
  for (u32 r = 0; r < nrows; r++) if (rows[r].alive) ridx[k++] = r;
  for (u32 gap = m / 2; gap; gap /= 2)   /* lightest rows first */
    for (u32 i = gap; i < m; i++) { u32 v = ridx[i], j = i; while (j >= gap && rows[ridx[j - gap]].n > rows[v].n) { ridx[j] = ridx[j - gap]; j -= gap; } ridx[j] = v; }
  for (u32 i = 0; i < m; i++) for (u32 j = 0; j < rows[ridx[i]].n; j++) if (cidx[rows[ridx[i]].e[j].c] == UINT32_MAX) die("live row uses a removed column");
  fprintf(stderr, "la: dense %u x %u, max |coef| %lld, %.1f s\n", nc, m, (long long)maxcoef, now() - t0);
  {  /* a generator below the Bach bound that no live row touches makes every minor vanish */
    u32 *cw = calloc(nc, 4), nz = 0, first = UINT32_MAX;
    for (u32 i = 0; i < m; i++) for (u32 j = 0; j < rows[ridx[i]].n; j++) cw[cidx[rows[ridx[i]].e[j].c]]++;
    FILE *fm = missf ? fopen(missf, "w") : NULL;
    for (u32 c = 0; c < ncolt; c++) if (cidx[c] != UINT32_MAX && !cw[cidx[c]]) {
      nz++; if (first == UINT32_MAX) first = c < nfb ? fbp[c] : 0;
      if (fm && c < nfb) fprintf(fm, "%u\n", fbp[c]);
    }
    if (fm) fclose(fm);
    free(cw);
    if (nz) { fprintf(stderr, "la: %u generators have no relation (smallest p = %u): collect more relations\n", nz, first); exit(3); }
  }
  int32_t *Sm = malloc((u64)nc * nc * sizeof(int32_t));
  u32 *sub = malloc(nc * 4), *perm = malloc(m * 4);
  if (nc >= (1u << 20)) die("dense part too large for the lazy reduction bound");
  if (maxcoef > (1LL << 30)) die("coefficients too large for 32-bit dense storage");
  mpz_t Xs, g, tq; mpz_inits(Xs, g, tq, NULL);
  u64 rs = 20261203ULL;
  int stable = 0; u32 nsub = 0, nprimes_used = 0; double t1 = now();
  for (u32 trial = 0; trial < 40 && (stable < 2 || nsub < 3); trial++) {
    if (trial == 0) for (u32 i = 0; i < nc; i++) sub[i] = ridx[i];
    else {
      for (u32 i = 0; i < m; i++) perm[i] = ridx[i];
      for (u32 i = 0; i < nc; i++) { rs = rs * 6364136223846793005ULL + 1442695040888963407ULL; u32 j = i + (u32)((rs >> 33) % (m - i)); u32 t = perm[i]; perm[i] = perm[j]; perm[j] = t; sub[i] = perm[i]; }
    }
    memset(Sm, 0, (u64)nc * nc * sizeof(int32_t));
    for (u32 i = 0; i < nc; i++) { srow *R = &rows[sub[i]]; for (u32 j = 0; j < R->n; j++) Sm[(u64)i * nc + cidx[R->e[j].c]] = (int32_t)R->e[j].v; }
    nprimes_used += 2;
    if (!exact_det(Sm, nc, Xs, 20261203ULL + trial)) { fprintf(stderr, "la: minor %u singular mod p\n", trial); continue; }
    mpz_abs(Xs, Xs);
    mpz_set(tq, g);
    if (nsub == 0) mpz_set(g, Xs); else mpz_gcd(g, g, Xs);
    nsub++;
    if (nsub > 1 && !mpz_cmp(tq, g)) stable++; else if (nsub > 1) stable = 0;
    gmp_fprintf(stderr, "la: minor %u: %zu bits, gcd now %Zd (%zu bits), %.1f s\n", trial, mpz_sizeinbase(Xs, 2), g, mpz_sizeinbase(g, 2), now() - t0);
  }
  if (dumpf) {  /* the first minor's rows, as a gp matrix, for an independent determinant */
    FILE *fd = fopen(dumpf, "w"); if (!fd) die("cannot write --dump");
    fprintf(fd, "[");
    for (u32 i = 0; i < nc; i++) {
      i64 *v = calloc(nc, sizeof(i64)); srow *R = &rows[ridx[i]];
      for (u32 j = 0; j < R->n; j++) v[cidx[R->e[j].c]] = R->e[j].v;
      for (u32 j = 0; j < nc; j++) fprintf(fd, "%lld%s", (long long)v[j], j + 1 < nc ? "," : (i + 1 < nc ? ";\n" : "]\n"));
      free(v);
    }
    fclose(fd);
  }
  if (!nsub || stable < 2) die("no stable lattice determinant: collect more relations");
  /* the gcd g of the minors is a multiple of [Z^n : L]; a small prime l can divide every minor
     without dividing the index (a random square minor is even about 70% of the time), so the
     l-part of g is replaced by the exact l-part of the index, from all m live rows. */
  char lparts[4096]; size_t lpos = 0; lparts[0] = 0;
  {
    int32_t *Aall = malloc((u64)m * nc * sizeof(int32_t)); if (!Aall) die("out of memory for the l-adic check");
    memset(Aall, 0, (u64)m * nc * sizeof(int32_t));
    for (u32 i = 0; i < m; i++) { srow *R = &rows[ridx[i]]; for (u32 j = 0; j < R->n; j++) Aall[(u64)i * nc + cidx[R->e[j].c]] = (int32_t)R->e[j].v; }
    mpz_t gl; mpz_init(gl);
    for (u32 l = 2; l <= lmax; l++) {
      int isp = 1; for (u32 d = 2; d * d <= l; d++) if (l % d == 0) { isp = 0; break; }
      if (!isp || !mpz_divisible_ui_p(g, l)) continue;
      u32 e = 0; mpz_set(gl, g); while (mpz_divisible_ui_p(gl, l)) { mpz_divexact_ui(gl, gl, l); e++; }
      int v = lval_det(Aall, m, nc, l, e);
      if (v < 0) die("l-adic index computation failed (bound or modulus)");
      if ((u32)v > e) die("l-adic index exceeds the minor gcd");
      for (u32 t = v; t < e; t++) mpz_divexact_ui(g, g, l);
      lpos += snprintf(lparts + lpos, sizeof lparts - lpos, "%s[%u,%u,%d]", lpos ? "," : "", l, e, v);
      fprintf(stderr, "la: prime %u: v_l(minor gcd) = %u, v_l(index) = %d, %.1f s\n", l, e, v, now() - t0);
    }
    gmp_fprintf(stderr, "la: h_L = %Zd\n", g);
    mpz_clear(gl); free(Aall);
  }
  double t3 = now();
  char *dstr = mpz_get_str(NULL, 10, D), *hstr = mpz_get_str(NULL, 10, g);
  char js[8192];
  snprintf(js, sizeof js, "{\"D\":%s,\"fb_bound\":%u,\"fb_size\":%u,\"bach_bound\":%u,\"bach_primes\":%u,\"relation_lines\":%llu,\"full\":%llu,"
           "\"partial\":%llu,\"pp\":%llu,\"large_ramified_skipped\":%llu,\"large_prime_columns\":%llu,\"ramified_relations\":%llu,\"duplicates\":%llu,\"eliminated_cols\":%llu,\"dropped_cols\":%llu,"
           "\"dropped_rows\":%llu,\"pruned_rows\":%llu,\"dense_cols\":%u,\"dense_rows\":%u,\"max_coef\":%lld,\"minors\":%u,"
           "\"primes_used\":%u,\"small_prime_parts\":[%s],\"h_L\":%s,\"seconds_total\":%.1f,\"seconds_dense\":%.1f}\n",
           dstr, B, nfb, bach, nbach, (unsigned long long)nlines, (unsigned long long)nfull_in,
           (unsigned long long)npart_in, (unsigned long long)npp_in, (unsigned long long)nramL, (unsigned long long)nlp, (unsigned long long)nram, (unsigned long long)ndup,
           (unsigned long long)nelim, (unsigned long long)ndrop_cols, (unsigned long long)ndrop_rows, (unsigned long long)npruned, nc, m,
           (long long)maxcoef, nsub, nprimes_used, lparts, hstr, t3 - t0, t3 - t1);
  fputs(js, stdout);
  if (jsonf) { FILE *fj = fopen(jsonf, "w"); if (!fj) die("cannot write --json"); fputs(js, fj); fclose(fj); }
  return 0;
}
