/* Class group Cl(D) from the relations written by sieve.c.
 *
 * Every relation line "b x | q_1..q_s | p_1 p_2 ... | L" is rebuilt from scratch: a = prod q_i,
 * c = (b^2 - D)/(4a) must be an integer, n = a x^2 + b x + c must equal prod p_i * L, every p_i
 * must be a factor-base prime, L must be 1 or a prime above the factor-base bound. With
 * B = 2 a x + b, the relation is [(a, b)] + [(n, B)] = 0, i.e.
 *     sum_i eps_i [P_{q_i}] + sum_p e_p s_p [P_p] (+ s_L [P_L]) = 0,
 * where P_p = (p, t_p) for the canonical root t_p = min(sqrt(D) mod p) (P_2 = (2, 1) when 2 splits),
 * eps_i = +1 iff b = t mod q_i, s_p = +1 iff B = t_p mod p (B = 1 mod 4 for p = 2).
 * Two relations with the same large prime L combine to remove it (B_1 = +-B_2 mod L).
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
 *   la --D <dec> --fb <bound> [--target cols] [--json out] relfile...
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
static u32 *fbp, *fbt, nfb;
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

/* partial relations, grouped by large prime */
typedef struct { u64 L, Bm; ent *e; u32 n; } part;
static int part_cmp(const void *a, const void *b) { u64 x = ((const part *)a)->L, y = ((const part *)b)->L; return x < y ? -1 : x > y; }

static u64 nlines, nbad, nfull_in, npart_in, ncombined;

static void parse_file(const char *fn, mpz_t D, u32 B, part **parts, u64 *np, u64 *capp)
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
    tok = strtok_r(s3 + 1, " \n", &sv); if (!tok) { nbad++; continue; }
    u64 L = strtoull(tok, 0, 10);
    mpz_mul_ui(prod, prod, L);
    if (mpz_cmp(prod, n)) { nbad++; continue; }                    /* the integers must multiply to f(x) */
    row_norm(e, &ne);
    if (L == 1) { add_row(e, ne); nfull_in++; continue; }
    mpz_set_ui(t, L);
    if (L <= B || !mpz_probab_prime_p(t, 30)) { nbad++; continue; }
    if (*np == *capp) { *capp = *capp ? 2 * *capp : 4096; *parts = realloc(*parts, *capp * sizeof(part)); }
    part *P = &(*parts)[(*np)++];
    P->L = L; P->Bm = mpz_fdiv_ui(Bq, L); P->n = ne; P->e = malloc(ne * sizeof(ent)); memcpy(P->e, e, ne * sizeof(ent));
    npart_in++;
  }
  free(line); free(e); fclose(f);
  mpz_clears(a, b, c, n, prod, Bq, t, NULL);
}

/* ---------- structured Gaussian elimination (Tietze moves) ---------- */
static u32 *colw, **cl, *cln, *clcap; static char *coldead;
static void cl_add(u32 c, u32 r) { if (cln[c] == clcap[c]) { clcap[c] = clcap[c] ? 2 * clcap[c] : 4; cl[c] = realloc(cl[c], clcap[c] * 4); } cl[c][cln[c]++] = r; }
static i64 row_get(srow *R, u32 c) { u32 lo = 0, hi = R->n; while (lo < hi) { u32 m = (lo + hi) / 2; if (R->e[m].c < c) lo = m + 1; else hi = m; } return (lo < R->n && R->e[lo].c == c) ? R->e[lo].v : 0; }
/* rows that currently hold column c (cleans the list) */
static u32 cl_clean(u32 c)
{
  u32 k = 0;
  for (u32 i = 0; i < cln[c]; i++) {
    u32 r = cl[c][i]; int dup = 0;
    if (!rows[r].alive || !row_get(&rows[r], c)) continue;
    for (u32 j = 0; j < k; j++) if (cl[c][j] == r) { dup = 1; break; }
    if (!dup) cl[c][k++] = r;
  }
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

int main(int argc, char **argv)
{
  mpz_t D; mpz_init(D);
  u32 B = 0, target = 1500, excess = 0; double maxavg = 150; const char *jsonf = NULL, *dumpf = NULL; int checkonly = 0;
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
  part *parts = NULL; u64 np = 0, capp = 0;
  for (int i = 0; i < nfiles; i++) parse_file(files[i], D, B, &parts, &np, &capp);
  /* combine partials with the same large prime against the first one of each group */
  qsort(parts, np, sizeof(part), part_cmp);
  ent *tmp = malloc(16384 * sizeof(ent));
  for (u64 i = 0; i < np;) {
    u64 j = i + 1;
    while (j < np && parts[j].L == parts[i].L) {
      u64 L = parts[i].L; i64 f;
      if (parts[j].Bm == parts[i].Bm) f = -1;              /* same sign: v_i - v_j */
      else if (parts[j].Bm == (L - parts[i].Bm) % L) f = 1;  /* opposite sign: v_i + v_j */
      else die("partials with the same large prime and unrelated roots");
      u32 k = 0;
      for (u32 t = 0; t < parts[i].n; t++) tmp[k++] = parts[i].e[t];
      for (u32 t = 0; t < parts[j].n; t++) { tmp[k] = parts[j].e[t]; tmp[k].v *= f; k++; }
      row_norm(tmp, &k);
      add_row(tmp, k); ncombined++;
      j++;
    }
    i = j;
  }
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
  fprintf(stderr, "la: %llu lines, %llu rejected, %llu full, %llu partial -> %llu combined, %llu duplicates; fb %u primes, Bach bound %u (%u primes), %.1f s\n",
          (unsigned long long)nlines, (unsigned long long)nbad, (unsigned long long)nfull_in, (unsigned long long)npart_in,
          (unsigned long long)ncombined, (unsigned long long)ndup, nfb, bach, nbach, now() - t0);
  if (nbad) die("rejected relation lines (see above)");
  if (checkonly) return 0;

  /* ---- elimination ---- */
  colw = calloc(nfb, 4); cl = calloc(nfb, sizeof(u32 *)); cln = calloc(nfb, 4); clcap = calloc(nfb, 4); coldead = calloc(nfb, 1);
  for (u32 r = 0; r < nrows; r++) if (rows[r].alive) for (u32 k = 0; k < rows[r].n; k++) cl_add(rows[r].e[k].c, r);
  u32 ncols = nfb, nalive = 0; for (u32 r = 0; r < nrows; r++) nalive += rows[r].alive;
  u64 ndrop_cols = 0, nelim = 0, ndrop_rows = 0, npruned = 0;
  double avgw = 0;
  for (u32 wmax = 1; ; wmax++) {
    int changed = 1;
    while (changed) {
      changed = 0;
      for (u32 c = 0; c < nfb; c++) {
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
        if (wmax > 1 && (ncols <= target || avgw > maxavg)) continue;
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
      if (nalive > want) {
        u32 *wc = calloc(nfb, 4), *ord = malloc(nalive * 4), na = 0;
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
      if (wmax > 1 && (ncols <= target || avgw > maxavg)) break;
    }
    fprintf(stderr, "la: weight <= %u: %u columns, %u rows, average row weight %.1f, max |coef| %lld, %.1f s\n",
            wmax, ncols, nalive, avgw, (long long)maxcoef, now() - t0);
    if (ncols <= target || avgw > maxavg || wmax >= 200) break;
  }
  /* ---- dense phase: h_L = det(lattice) = gcd of the n x n minors of the n x m relation matrix ----
     Each minor is computed modulo 21-bit primes (Gaussian elimination, rows updated in parallel)
     and lifted by CRT until two more primes leave it unchanged; the gcd is taken over the minor
     of the lightest rows and random row subsets until it is stable for two more subsets. */
  u32 *cidx = malloc(nfb * 4), nc = 0;
  for (u32 c = 0; c < nfb; c++) cidx[c] = coldead[c] ? UINT32_MAX : nc++;
  if (nalive < nc) die("fewer relations than generators left: collect more relations");
  u32 m = nalive, *ridx = malloc(m * 4), k = 0;
  for (u32 r = 0; r < nrows; r++) if (rows[r].alive) ridx[k++] = r;
  for (u32 gap = m / 2; gap; gap /= 2)   /* lightest rows first */
    for (u32 i = gap; i < m; i++) { u32 v = ridx[i], j = i; while (j >= gap && rows[ridx[j - gap]].n > rows[v].n) { ridx[j] = ridx[j - gap]; j -= gap; } ridx[j] = v; }
  for (u32 i = 0; i < m; i++) for (u32 j = 0; j < rows[ridx[i]].n; j++) if (cidx[rows[ridx[i]].e[j].c] == UINT32_MAX) die("live row uses a removed column");
  fprintf(stderr, "la: dense %u x %u, max |coef| %lld, %.1f s\n", nc, m, (long long)maxcoef, now() - t0);
  u32 *pr = NULL, npr = 0;
  { u32 cap = 0; for (u32 p = (1u << 21) - 1; npr < 4000; p -= 2) { int isp = 1; for (u32 d = 3; (u64)d * d <= p && isp; d += 2) isp = p % d != 0; if (isp) { if (npr == cap) { cap = cap ? 2 * cap : 256; pr = realloc(pr, cap * 4); } pr[npr++] = p; } } }
  u64 *A = malloc((u64)nc * nc * sizeof(u64));
  u32 *sub = malloc(nc * 4), *perm = malloc(m * 4), *rc32 = malloc(nc * 4);
  if (nc >= (1u << 20)) die("dense part too large for the lazy reduction bound");
  mpz_t X, Q, Xs, prevX, g, tq; mpz_inits(X, Q, Xs, prevX, g, tq, NULL);
  u64 rs = 20261203ULL;
  int stable = 0; u32 nsub = 0, nprimes_used = 0; double t1 = now();
  for (u32 trial = 0; trial < 40 && stable < 2; trial++) {
    if (trial == 0) for (u32 i = 0; i < nc; i++) sub[i] = ridx[i];
    else {
      for (u32 i = 0; i < m; i++) perm[i] = ridx[i];
      for (u32 i = 0; i < nc; i++) { rs = rs * 6364136223846793005ULL + 1442695040888963407ULL; u32 j = i + (u32)((rs >> 33) % (m - i)); u32 t = perm[i]; perm[i] = perm[j]; perm[j] = t; sub[i] = perm[i]; }
    }
    mpz_set_ui(X, 0); mpz_set_ui(Q, 1); mpz_set_ui(prevX, 0);
    int same = 0, zero = 0;
    for (u32 pi = 0; pi < npr && same < 2; pi++) {
      /* p < 2^21: entries stay unreduced (each step adds < 2^42, n < 2^20 steps), only the pivot
         row and the pivot column are reduced, so the inner loop is a plain multiply-add */
      u32 p = pr[pi]; u64 det = 1; double tp = now();
      for (u32 i = 0; i < nc; i++) {
        u64 *a = A + (u64)i * nc; memset(a, 0, nc * sizeof(u64));
        srow *R = &rows[sub[i]];
        for (u32 j = 0; j < R->n; j++) { i64 v = R->e[j].v % (i64)p; a[cidx[R->e[j].c]] = (u64)(v < 0 ? v + p : v); }
      }
      for (u32 c = 0; c < nc; c++) {
        u32 piv = nc;
        for (u32 i = c; i < nc; i++) { u64 *x = &A[(u64)i * nc + c]; *x %= p; if (*x && piv == nc) piv = i; }
        if (piv == nc) { det = 0; break; }
        if (piv != c) { for (u32 j = c; j < nc; j++) { u64 t = A[(u64)piv * nc + j]; A[(u64)piv * nc + j] = A[(u64)c * nc + j]; A[(u64)c * nc + j] = t; } det = (p - det) % p; }
        u64 *rc = A + (u64)c * nc;
        for (u32 j = c; j < nc; j++) { rc[j] %= p; rc32[j] = (u32)rc[j]; }
        u64 pv = rc[c]; det = det * pv % p;
        u64 inv = 1, bb = pv, ee = p - 2; while (ee) { if (ee & 1) inv = inv * bb % p; bb = bb * bb % p; ee >>= 1; }
        #pragma omp parallel for schedule(static)
        for (u32 i = c + 1; i < nc; i++) {
          u64 *ri = A + (u64)i * nc;
          if (!ri[c]) continue;
          u32 f = (u32)(p - ri[c] * inv % p);
          for (u32 j = c + 1; j < nc; j++) ri[j] += (u64)f * rc32[j];
          ri[c] = 0;
        }
      }
      if (trial == 0 && pi == 0) fprintf(stderr, "la: one determinant mod p in %.2f s\n", now() - tp);
      nprimes_used++;
      if (!det) { zero++; if (zero >= 3) break; continue; }   /* singular mod p (or over Z) */
      /* CRT: X <- X + Q * ((det - X) / Q mod p) */
      u64 xm = mpz_fdiv_ui(X, p), qm = mpz_fdiv_ui(Q, p), qi = 1, bb = qm, ee = p - 2;
      while (ee) { if (ee & 1) qi = qi * bb % p; bb = bb * bb % p; ee >>= 1; }
      u64 tt = (det + p - xm) % p * qi % p;
      mpz_addmul_ui(X, Q, tt); mpz_mul_ui(Q, Q, p);
      mpz_fdiv_q_2exp(tq, Q, 1);
      mpz_set(Xs, X); if (mpz_cmp(Xs, tq) > 0) mpz_sub(Xs, Xs, Q);
      if (!mpz_cmp(Xs, prevX)) same++; else same = 0;
      mpz_set(prevX, Xs);
    }
    if (same < 2) { fprintf(stderr, "la: minor %u singular\n", trial); continue; }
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
  double t3 = now();
  char *dstr = mpz_get_str(NULL, 10, D), *hstr = mpz_get_str(NULL, 10, g);
  char js[8192];
  snprintf(js, sizeof js, "{\"D\":%s,\"fb_bound\":%u,\"fb_size\":%u,\"bach_bound\":%u,\"bach_primes\":%u,\"relation_lines\":%llu,\"full\":%llu,"
           "\"partial\":%llu,\"ramified_relations\":%llu,\"combined\":%llu,\"duplicates\":%llu,\"eliminated_cols\":%llu,\"dropped_cols\":%llu,"
           "\"dropped_rows\":%llu,\"pruned_rows\":%llu,\"dense_cols\":%u,\"dense_rows\":%u,\"max_coef\":%lld,\"minors\":%u,"
           "\"primes_used\":%u,\"h_L\":%s,\"seconds_total\":%.1f,\"seconds_dense\":%.1f}\n",
           dstr, B, nfb, bach, nbach, (unsigned long long)nlines, (unsigned long long)nfull_in,
           (unsigned long long)npart_in, (unsigned long long)nram, (unsigned long long)ncombined, (unsigned long long)ndup,
           (unsigned long long)nelim, (unsigned long long)ndrop_cols, (unsigned long long)ndrop_rows, (unsigned long long)npruned, nc, m,
           (long long)maxcoef, nsub, nprimes_used, hstr, t3 - t0, t3 - t1);
  fputs(js, stdout);
  if (jsonf) { FILE *fj = fopen(jsonf, "w"); if (!fj) die("cannot write --json"); fputs(js, fj); fclose(fj); }
  return 0;
}
