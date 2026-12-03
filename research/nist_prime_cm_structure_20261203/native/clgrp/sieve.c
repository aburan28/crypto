/* Relation collection for the class group Cl(D) of an imaginary quadratic order, D < 0,
 * D = 1 mod 4, by the self-initialising multiple-polynomial quadratic sieve for binary
 * quadratic forms (Jacobson, Math. Comp. 68 (1999); the SIQS polynomial schedule).
 *
 * A polynomial is a form (a, b, c), b^2 - 4ac = D, a = q_1 ... q_s (split factor-base primes),
 * f(x) = a x^2 + b x + c > 0. If n = f(x) then (a, b, c) ~ (n, -B, a) with B = 2 a x + b, so
 *     [ (a, b) ] + [ (n, B) ] = 0 in Cl(D),
 * and both sides split into prime forms (q_i, +-t), (p, +-t). This program only finds x with
 * f(x) smooth over the factor base, up to one or (with --dlp) two large primes below lpmax; it
 * writes the integers it found:
 *     b x | q_1 ... q_s | p_1 p_2 ... (with multiplicity) | L [L']   (L = 1 for a full relation)
 * The exponent vectors, signs and all checks are rebuilt from these integers by la.c, which
 * recomputes n = f(x) and rejects a line whose primes do not multiply to n.
 *
 *   sieve --D <dec> --fb <bound> --M <half interval> [--lp <mult>] [--seed n] [--worker w]
 *         [--out file] [--seconds t] [--rels r] [--polys n] [--tslack bits] [--stats file]
 *         [--dlp bits]   (two large primes: the threshold drops by `bits` more and composite
 *                         cofactors below lpmax^2 are split by Pollard-Brent rho)
 *         [--force file] (targeted: every a contains one prime of the file, in turn, starting at
 *                         position worker mod #file; each of its relations involves that prime)
 */
#define _GNU_SOURCE
#include <gmp.h>
#include <math.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;
typedef int64_t i64;

#define LOGBLK 15
#define BLK (1u << LOGBLK)
#define PMIN 256 /* primes below this are not sieved (their share is added to the threshold) */

static void die(const char *m) { fprintf(stderr, "sieve: %s\n", m); exit(2); }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* ---------- 32-bit modular arithmetic ---------- */
static u32 mulm(u32 a, u32 b, u32 p) { return (u32)((u64)a * b % p); }
static u32 powm(u32 b, u64 e, u32 p) { u32 r = 1 % p; b %= p; while (e) { if (e & 1) r = mulm(r, b, p); b = mulm(b, b, p); e >>= 1; } return r; }
static u32 invm(u32 a, u32 p)
{
  i64 t = 0, nt = 1, r = p, nr = a % p;
  while (nr) { i64 q = r / nr, x; x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; }
  if (r != 1) die("invm: not invertible");
  return (u32)(t < 0 ? t + p : t);
}
/* ---------- 64-bit: Pollard-Brent rho for the double-large-prime cofactor ---------- */
static u64 mulm64(u64 a, u64 b, u64 n) { return (u64)((unsigned __int128)a * b % n); }
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static int isprime64(u64 n)  /* deterministic Miller-Rabin for n < 2^64 */
{
  if (n < 2) return 0;
  static const u64 W[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (int i = 0; i < 12; i++) { if (n == W[i]) return 1; if (n % W[i] == 0) return 0; }
  u64 d = n - 1; int r = 0; while (!(d & 1)) { d >>= 1; r++; }
  for (int i = 0; i < 12; i++) {
    u64 x = 1, b = W[i], e = d; while (e) { if (e & 1) x = mulm64(x, b, n); b = mulm64(b, b, n); e >>= 1; }
    if (x == 1 || x == n - 1) continue;
    int ok = 0; for (int k = 1; k < r && !ok; k++) { x = mulm64(x, x, n); ok = x == n - 1; }
    if (!ok) return 0;
  }
  return 1;
}
static u64 rho64(u64 n)  /* a nontrivial factor of the odd composite n, or 0 */
{
  for (u64 c = 1; c < 20; c++) {
    u64 y = 2, x = 2, q = 1, g = 1, ys = 2, m = 128;
    for (u64 r = 1; g == 1 && r < (1ULL << 22); r <<= 1) {
      x = y; for (u64 i = 0; i < r; i++) y = (mulm64(y, y, n) + c) % n;
      for (u64 k = 0; k < r && g == 1; k += m) {
        ys = y;
        for (u64 i = 0; i < m && i < r - k; i++) { y = (mulm64(y, y, n) + c) % n; q = mulm64(q, x > y ? x - y : y - x, n); }
        g = gcd64(q, n);
      }
    }
    if (g == n) { do { ys = (mulm64(ys, ys, n) + c) % n; g = gcd64(x > ys ? x - ys : ys - x, n); } while (g == 1); }
    if (g != 1 && g != n) return g;
  }
  return 0;
}
static int legendre(u32 a, u32 p) { a %= p; if (!a) return 0; return powm(a, (p - 1) / 2, p) == 1 ? 1 : -1; }
static u32 sqrtm(u32 n, u32 p) /* Tonelli-Shanks, n a nonzero square mod odd prime p */
{
  u32 q = p - 1, s = 0, z = 2, m, c, t, r;
  n %= p;
  if (p % 4 == 3) return powm(n, (p + 1) / 4, p);
  while (!(q & 1)) { q >>= 1; s++; }
  while (legendre(z, p) != -1) z++;
  m = s; c = powm(z, q, p); t = powm(n, q, p); r = powm(n, (q + 1) / 2, p);
  while (t != 1) {
    u32 i = 0, tt = t, b;
    while (tt != 1) { tt = mulm(tt, tt, p); i++; }
    b = c; for (u32 j = 0; j + 1 < m - i; j++) b = mulm(b, b, p);
    m = i; c = mulm(b, b, p); t = mulm(t, c, p); r = mulm(r, b, p);
  }
  return r;
}

/* ---------- RNG (splitmix64), seeds derived from (seed, worker) ---------- */
static u64 rng_state;
static u64 rnd(void) { u64 z = (rng_state += 0x9e3779b97f4a7c15ULL); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }

/* ---------- factor base ---------- */
typedef struct { u32 p, t; u8 lg, ram; } fbent;
static fbent *fb;
static u32 nfb, fb_two;        /* fb_two = 1 if 2 splits (then fb[0].p == 2) */
static u32 i_sieve, i_large;   /* first sieved index (p >= PMIN), first index with p >= BLK */

static void build_fb(mpz_t D, u32 B)
{
  u8 *comp = calloc(B + 1, 1);
  u32 cap = 1024; fb = malloc(cap * sizeof *fb); nfb = 0;
  if (mpz_fdiv_ui(D, 8) == 1) { fb[nfb++] = (fbent){2, 1, 1, 0}; fb_two = 1; }
  for (u32 p = 3; p <= B; p += 2) {
    if (comp[p]) continue;
    for (u64 k = (u64)p * p; k <= B; k += 2 * p) comp[k] = 1;
    u32 dp = mpz_fdiv_ui(D, p); /* D mod p in [0, p) */
    int l = legendre(dp, p);
    if (l == -1) continue;
    if (nfb == cap) { cap *= 2; fb = realloc(fb, cap * sizeof *fb); }
    u32 t = l ? sqrtm(dp, p) : 0;
    if (t > p - t) t = p - t;   /* canonical root: the smaller one (la.c uses the same rule) */
    fb[nfb++] = (fbent){p, t, (u8)lrint(log2((double)p)), (u8)(l == 0)};
  }
  free(comp);
  for (i_sieve = 0; i_sieve < nfb && fb[i_sieve].p < PMIN; i_sieve++);
  for (i_large = i_sieve; i_large < nfb && fb[i_large].p < BLK; i_large++);
}

/* ---------- bucket sieve storage ---------- */
/* bucket entry: offset in the block (bits 0-15) and log p (bits 16-23); the prime itself is found
   again by a root test for the rare candidates */
typedef struct { u32 *e; u32 n; } bucket;

static volatile sig_atomic_t stop_flag = 0;
static void on_sig(int s) { (void)s; stop_flag = 1; }

int main(int argc, char **argv)
{
  mpz_t D, A, b, c, n, t1, t2, *Bv;
  u32 B = 0, M = 0, lpmult = 100, s, *q, *qi, nblk;
  u64 seed = 20261203, worker = 0, maxpolys = 0, maxrels = 0;
  double seconds = 0, tslack = 0, dlpbits = 0; const char *forcef = NULL;
  const char *out = NULL, *statsf = NULL;
  FILE *fo = stdout;
  mpz_inits(D, A, b, c, n, t1, t2, NULL);
  for (int i = 1; i < argc; i++) {
    if (i + 1 >= argc) die("missing argument value");
    if (!strcmp(argv[i], "--D")) { if (mpz_set_str(D, argv[++i], 10)) die("bad D"); }
    else if (!strcmp(argv[i], "--fb")) B = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--M")) M = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--lp")) lpmult = strtoul(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--seed")) seed = strtoull(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--worker")) worker = strtoull(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--out")) out = argv[++i];
    else if (!strcmp(argv[i], "--stats")) statsf = argv[++i];
    else if (!strcmp(argv[i], "--seconds")) seconds = atof(argv[++i]);
    else if (!strcmp(argv[i], "--rels")) maxrels = strtoull(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--polys")) maxpolys = strtoull(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "--tslack")) tslack = atof(argv[++i]);
    else if (!strcmp(argv[i], "--dlp")) dlpbits = atof(argv[++i]);
    else if (!strcmp(argv[i], "--force")) forcef = argv[++i];
    else die("unknown option");
  }
  if (mpz_sgn(D) >= 0 || mpz_fdiv_ui(D, 4) != 1) die("D must be negative and 1 mod 4");
  if (!B || !M || M % BLK) die("--fb and --M (a multiple of 32768) are required");
  if ((u64)lpmult >= B) die("--lp must be below the factor-base bound");
  if (out && !(fo = fopen(out, "a"))) die("cannot open --out");
  signal(SIGTERM, on_sig); signal(SIGINT, on_sig);
  rng_state = seed ^ (0xd1b54a32d192ed03ULL * (worker + 1));
  for (int k = 0; k < 8; k++) rnd();

  double t0 = now();
  build_fb(D, B);
  u32 L2 = 2 * M; nblk = L2 >> LOGBLK;
  u64 lpmax = (u64)lpmult * B;

  /* a ~ sqrt(|D|) / (2 M): then M sqrt|D| / 2 <= f(x) <= M sqrt|D| on [-M, M) */
  mpz_neg(t1, D); mpz_sqrt(t1, t1);
  double logA = mpz_sizeinbase(t1, 2) - 1 + log2(mpz_get_d(t1) / ldexp(1.0, mpz_sizeinbase(t1, 2) - 1)) - 1 - log2(M);
  double logf = logA + 1 + 2 * log2(M) + log2(0.75);  /* typical log2 f(x) */
  s = (u32)lrint(logA / log2(2000.0)); if (s < 3) s = 3;
  double qtarget = exp2(logA / s);
  u32 qlo = 0, qhi = 0;
  for (u32 i = i_sieve; i < nfb; i++) { if (!qlo && fb[i].p >= qtarget / 1.5 && !fb[i].ram) qlo = i; if (fb[i].p <= qtarget * 1.5) qhi = i; }
  if (!qlo || qhi < qlo + 3 * s) die("factor base too small for the a-factors");
  /* threshold: typical log f minus the large-prime allowance minus the expected share of
     the unsieved primes (2 and p < PMIN, two roots each, prime powers included) */
  double small = 0;
  for (u32 i = 0; i < i_sieve; i++) small += (fb[i].p == 2 ? 2.0 : (fb[i].ram ? 1.0 : 2.0) * log2(fb[i].p) / (fb[i].p - 1.0));
  int thr = (int)lrint(logf - log2((double)lpmax) - small - tslack - dlpbits);
  if (dlpbits > 0 && 2 * log2((double)lpmax) > 62) die("--dlp needs lpmax^2 < 2^62");
  fprintf(stderr, "sieve: |D| %zu bits, fb %u primes <= %u (sieved from index %u, large from %u), M %u, s %u, q ~ %.0f [%u..%u], "
          "log2 f ~ %.1f, lp < %llu, threshold %d, worker %llu seed %llu, %.2f s setup\n",
          mpz_sizeinbase(D, 2), nfb, B, i_sieve, i_large, M, s, qtarget, fb[qlo].p, fb[qhi].p, logf,
          (unsigned long long)lpmax, thr, (unsigned long long)worker, (unsigned long long)seed, now() - t0);

  /* targeted primes: factor-base indices of split primes from --force */
  u32 *forced = NULL, nforced = 0, fpos = 0;
  if (forcef) {
    FILE *ff = fopen(forcef, "r"); if (!ff) die("cannot open --force file");
    u32 cap = 1024, pv; forced = malloc(cap * 4);
    while (fscanf(ff, "%u", &pv) == 1) {
      u32 lo = 0, hi = nfb; while (lo < hi) { u32 mid = (lo + hi) / 2; if (fb[mid].p < pv) lo = mid + 1; else hi = mid; }
      if (lo >= nfb || fb[lo].p != pv || fb[lo].ram || lo < i_sieve) die("--force: not a split, sieved factor-base prime");
      if (nforced == cap) { cap *= 2; forced = realloc(forced, cap * 4); }
      forced[nforced++] = lo;
    }
    fclose(ff);
    if (!nforced) die("--force file is empty");
    fpos = (u32)(worker % nforced);
    fprintf(stderr, "sieve: %u targeted primes, first %u\n", nforced, fb[forced[fpos]].p);
  }
  u64 nforced_a = 0;
  u32 *R1 = malloc(nfb * sizeof(u32)), *R2 = malloc(nfb * sizeof(u32)), *a2inv = malloc(nfb * sizeof(u32));
  u32 **Bai = malloc(s * sizeof(u32 *));
  for (u32 i = 0; i < s; i++) Bai[i] = malloc(nfb * sizeof(u32));
  u8 *inA = calloc(nfb, 1);
  u32 *PR = malloc(nfb * sizeof(u32)); for (u32 j = 0; j < nfb; j++) PR[j] = fb[j].p;
  int *sg = malloc(s * sizeof(int));
  q = malloc(s * sizeof(u32)); qi = malloc(s * sizeof(u32));
  Bv = malloc(s * sizeof(mpz_t)); for (u32 i = 0; i < s; i++) mpz_init(Bv[i]);
  u8 *S = aligned_alloc(64, BLK);
  bucket *bk = calloc(nblk, sizeof(bucket));
  /* each root of a prime p >= BLK falls at most once in a block: 2 (nfb - i_large) entries bound a bucket */
  for (u32 k = 0; k < nblk; k++) bk[k].e = malloc((2 * (size_t)(nfb - i_large) + 16) * sizeof(u32));
  u32 *nx1 = malloc(nfb * sizeof(u32)), *nx2 = malloc(nfb * sizeof(u32));
  u32 *fac = malloc(4096 * sizeof(u32));

  u64 npolys = 0, nfull = 0, npart = 0, npp = 0, ncand = 0, nfalse = 0, napoly = 0;
  u64 B2 = (u64)B * B;
  double tlast = now();
  while (!stop_flag) {
    /* ---- choose a = q_1 ... q_s ---- */
    for (;;) {
      mpz_set_ui(A, 1);
      u32 i0 = 0, rlo = qlo, rhi = qhi;
      if (nforced) {  /* the other s - 1 factors share what is left of a */
        qi[0] = forced[fpos]; mpz_mul_ui(A, A, fb[qi[0]].p); i0 = 1;
        double qt = exp2((logA - log2((double)fb[qi[0]].p)) / (s - 1));
        rlo = 0; rhi = 0;
        for (u32 i = i_sieve; i < nfb; i++) { if (!rlo && fb[i].p >= qt / 1.5 && !fb[i].ram) rlo = i; if (fb[i].p <= qt * 1.5) rhi = i; }
        if (!rlo || rhi < rlo + 3 * s) die("--force: prime too large for the a-factors");
      }
      for (u32 i = i0; i + 1 < s; i++) {
        u32 j; int dup;
        do { j = rlo + rnd() % (rhi - rlo + 1); dup = 0; for (u32 k = 0; k < i; k++) dup |= qi[k] == j; } while (dup);
        qi[i] = j; mpz_mul_ui(A, A, fb[j].p);
      }
      double rem = exp2(logA - log2(mpz_get_d(A)));
      /* last factor: the unused split prime closest to rem */
      u32 lo = i_sieve, hi = nfb - 1, best = 0;
      if (rem < fb[i_sieve].p || rem > fb[nfb - 1].p) continue;
      while (lo < hi) { u32 mid = (lo + hi) / 2; if (fb[mid].p < rem) lo = mid + 1; else hi = mid; }
      for (u32 d = 0; d < 64 && !best; d++)
        for (int sgn = -1; sgn <= 1 && !best; sgn += 2) {
          i64 j = (i64)lo + sgn * (i64)d;
          if (j < (i64)i_sieve || j >= (i64)nfb || fb[j].ram) continue;
          int dup = 0; for (u32 k = 0; k + 1 < s; k++) dup |= qi[k] == (u32)j;
          if (!dup) best = (u32)j;
        }
      if (!best) continue;
      qi[s - 1] = best; mpz_mul_ui(A, A, fb[best].p);
      break;
    }
    if (nforced) { fpos = (fpos + 1) % nforced; nforced_a++; }
    for (u32 i = 0; i < s; i++) { q[i] = fb[qi[i]].p; inA[qi[i]] = 1; }
    /* ---- B_i = (A/q_i) * (t_i * (A/q_i)^-1 mod q_i), b = sum B_i, b odd ---- */
    mpz_set_ui(b, 0);
    for (u32 i = 0; i < s; i++) {
      mpz_divexact_ui(t1, A, q[i]);
      u32 g = mulm(fb[qi[i]].t, invm(mpz_fdiv_ui(t1, q[i]), q[i]), q[i]);
      if (g > q[i] / 2) g = q[i] - g;
      mpz_mul_ui(Bv[i], t1, g);
      mpz_add(b, b, Bv[i]);
      sg[i] = 1;
    }
    if (mpz_even_p(b)) { mpz_add(Bv[0], Bv[0], A); mpz_add(b, b, A); }
    for (u32 j = 0; j < nfb; j++) {
      u32 p = fb[j].p;
      if (p == 2 || inA[j]) continue;
      u32 ai = invm(mpz_fdiv_ui(A, p) * 2 % p, p), bm = mpz_fdiv_ui(b, p), Mm = M % p;
      a2inv[j] = ai;
      R1[j] = (mulm((fb[j].t + p - bm) % p, ai, p) + Mm) % p;
      R2[j] = (mulm((2 * p - fb[j].t - bm) % p, ai, p) + Mm) % p;
      for (u32 i = 0; i < s; i++) Bai[i][j] = mulm(2 * mpz_fdiv_ui(Bv[i], p) % p, ai, p);
    }
    for (u32 j = 0; j < nfb; j++) if (inA[j]) { R1[j] = R2[j] = 0; for (u32 i = 0; i < s; i++) Bai[i][j] = 0; }
    napoly++;
    u32 npb = 1u << (s - 1);
    for (u32 pi = 0; pi < npb && !stop_flag; pi++) {
      /* c = (b^2 - D) / (4 A) */
      mpz_mul(t1, b, b); mpz_sub(t1, t1, D); mpz_mul_ui(t2, A, 4);
      if (!mpz_divisible_p(t1, t2)) die("b^2 != D mod 4a");
      mpz_divexact(c, t1, t2);
      /* ---- bucket fill for p >= BLK ---- */
      for (u32 k = 0; k < nblk; k++) bk[k].n = 0;
      for (u32 j = i_large; j < nfb; j++) {
        if (inA[j]) continue;
        u32 p = fb[j].p, lgw = (u32)fb[j].lg << 16;
        if (p >= L2) {   /* at most one hit per root */
          u32 x = R1[j]; if (x < L2) { bucket *bb = &bk[x >> LOGBLK]; bb->e[bb->n++] = (x & (BLK - 1)) | lgw; }
          x = R2[j]; if (x < L2 && !fb[j].ram) { bucket *bb = &bk[x >> LOGBLK]; bb->e[bb->n++] = (x & (BLK - 1)) | lgw; }
          continue;
        }
        u32 r[2] = {R1[j], R2[j]}, nr = fb[j].ram ? 1 : 2;
        for (u32 h = 0; h < nr; h++)
          for (u32 x = r[h]; x < L2; x += p) { bucket *bb = &bk[x >> LOGBLK]; bb->e[bb->n++] = (x & (BLK - 1)) | lgw; }
      }
      for (u32 j = i_sieve; j < i_large; j++) { nx1[j] = R1[j]; nx2[j] = R2[j]; }
      for (u32 k = 0; k < nblk; k++) {
        u32 base = k << LOGBLK, end = base + BLK;
        memset(S, 0, BLK);
        for (u32 j = i_sieve; j < i_large; j++) {
          if (inA[j]) continue;
          u32 p = fb[j].p; u8 lg = fb[j].lg;
          u32 x = nx1[j];
          for (; x < end; x += p) S[x - base] += lg;
          nx1[j] = x;
          if (!fb[j].ram) { x = nx2[j]; for (; x < end; x += p) S[x - base] += lg; nx2[j] = x; }
        }
        u32 *e = bk[k].e;
        for (u32 h = 0; h < bk[k].n; h++) S[e[h] & 0xffff] += (u8)(e[h] >> 16);
        /* ---- scan ---- */
        for (u32 o = 0; o < BLK; o += 8) {
          u64 w; memcpy(&w, S + o, 8);
          if (!(w & 0x8080808080808080ULL) && thr >= 128) continue;
          for (u32 oo = o; oo < o + 8; oo++) {
            if (S[oo] < thr) continue;
            ncand++;
            u32 gx = base + oo; i64 x = (i64)gx - M;
            /* n = (a x + b) x + c */
            mpz_mul_si(n, A, x); mpz_add(n, n, b); mpz_mul_si(n, n, x); mpz_add(n, n, c);
            u32 nf = 0;
            for (u32 j = 0; j < i_sieve; j++) {          /* 2 and unsieved small primes */
              u32 p = fb[j].p;
              while (mpz_divisible_ui_p(n, p)) { mpz_divexact_ui(n, n, p); fac[nf++] = p; }
            }
            for (u32 i = 0; i < s; i++) {               /* primes of a */
              if (q[i] < PMIN) continue;
              while (mpz_divisible_ui_p(n, q[i])) { mpz_divexact_ui(n, n, q[i]); fac[nf++] = q[i]; }
            }
            for (u32 j = i_sieve; j < i_large; j++) {   /* medium primes: root test */
              if (inA[j]) continue;
              u32 p = fb[j].p, rr = gx % p;
              if (rr == R1[j] || rr == R2[j]) {
                if (!mpz_divisible_ui_p(n, p)) die("root test passed but p does not divide f(x)");
                do { mpz_divexact_ui(n, n, p); fac[nf++] = p; } while (mpz_divisible_ui_p(n, p));
              }
            }
            for (u32 j = i_large; j < nfb; j++) {        /* large primes: root test */
              if (inA[j]) continue;
              u32 p = fb[j].p, rr = gx % p;
              if (rr == R1[j] || rr == R2[j]) {
                if (!mpz_divisible_ui_p(n, p)) die("root test passed but p does not divide f(x)");
                do { mpz_divexact_ui(n, n, p); fac[nf++] = p; } while (mpz_divisible_ui_p(n, p));
              }
            }
            u64 L, L2 = 0;  /* every prime factor of n left is above B (inert primes cannot divide f(x)) */
            if (!mpz_cmp_ui(n, 1)) L = 1;
            else if (mpz_cmp_ui(n, lpmax) < 0) L = mpz_get_ui(n);
            else if (dlpbits > 0 && mpz_sizeinbase(n, 2) <= 62 && mpz_get_ui(n) < lpmax * lpmax && mpz_get_ui(n) >= B2) {
              u64 nn = mpz_get_ui(n), f;
              if (isprime64(nn) || !(f = rho64(nn))) { nfalse++; continue; }
              L = f < nn / f ? f : nn / f; L2 = nn / L;
              if (L2 >= lpmax || !isprime64(L) || !isprime64(L2)) { nfalse++; continue; }
            }
            else { nfalse++; continue; }
            if (L == 1) nfull++; else if (!L2) npart++; else npp++;
            gmp_fprintf(fo, "%Zd %lld |", b, (long long)x);
            for (u32 i = 0; i < s; i++) fprintf(fo, " %u", q[i]);
            fprintf(fo, " |");
            for (u32 i = 0; i < nf; i++) fprintf(fo, " %u", fac[i]);
            if (L2) fprintf(fo, " | %llu %llu\n", (unsigned long long)L, (unsigned long long)L2);
            else fprintf(fo, " | %llu\n", (unsigned long long)L);
            fflush(fo);
          }
        }
      }
      npolys++;
      double tn = now();
      if (tn - tlast > 30 || stop_flag) {
        fprintf(stderr, "sieve: %.0f s, %llu polys (%llu a), %llu full, %llu partial, %llu pp, %llu cand (%llu false), %.3g full/s, %.3g partial/s\n",
                tn - t0, (unsigned long long)npolys, (unsigned long long)napoly, (unsigned long long)nfull,
                (unsigned long long)npart, (unsigned long long)npp, (unsigned long long)ncand, (unsigned long long)nfalse,
                nfull / (tn - t0), npart / (tn - t0));
        tlast = tn;
      }
      if ((seconds && tn - t0 >= seconds) || (maxrels && nfull + npart + npp >= maxrels) || (maxpolys && npolys >= maxpolys)) stop_flag = 1;
      /* ---- next b by Gray code: toggle the sign of B_v, v = ctz(pi + 1) ---- */
      if (pi + 1 < npb) {
        u32 v = __builtin_ctz(pi + 1);
        if (sg[v] > 0) { mpz_submul_ui(b, Bv[v], 2); } else { mpz_addmul_ui(b, Bv[v], 2); }
        /* branch-free (vectorisable) update; the roots of the primes of a are never read */
        u32 *bv = Bai[v];
        if (sg[v] > 0) {
          for (u32 j = i_sieve; j < nfb; j++) {
            u32 p = PR[j], x = R1[j] + bv[j], y = x - p; R1[j] = x < y ? x : y;
            x = R2[j] + bv[j]; y = x - p; R2[j] = x < y ? x : y;
          }
        } else {
          for (u32 j = i_sieve; j < nfb; j++) {
            u32 p = PR[j], x = R1[j] + (p - bv[j]), y = x - p; R1[j] = x < y ? x : y;
            x = R2[j] + (p - bv[j]); y = x - p; R2[j] = x < y ? x : y;
          }
        }
        sg[v] = -sg[v];
      }
    }
    for (u32 i = 0; i < s; i++) inA[qi[i]] = 0;
  }
  double tt = now() - t0;
  char buf[1024];
  snprintf(buf, sizeof buf, "{\"worker\":%llu,\"seed\":%llu,\"fb_bound\":%u,\"fb_size\":%u,\"M\":%u,\"s\":%u,\"lp_max\":%llu,"
           "\"threshold\":%d,\"dlp_bits\":%.1f,\"seconds\":%.1f,\"polys\":%llu,\"a_values\":%llu,\"full\":%llu,\"partial\":%llu,"
           "\"pp\":%llu,\"candidates\":%llu,\"false_candidates\":%llu,\"targeted_a\":%llu}\n",
           (unsigned long long)worker, (unsigned long long)seed, B, nfb, M, s, (unsigned long long)lpmax, thr, dlpbits, tt,
           (unsigned long long)npolys, (unsigned long long)napoly, (unsigned long long)nfull, (unsigned long long)npart,
           (unsigned long long)npp, (unsigned long long)ncand, (unsigned long long)nfalse, (unsigned long long)nforced_a);
  fputs(buf, stderr);
  if (statsf) { FILE *fs = fopen(statsf, "a"); if (fs) { fputs(buf, fs); fclose(fs); } }
  if (out) fclose(fo);
  return 0;
}
