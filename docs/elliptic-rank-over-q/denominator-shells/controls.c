#include <assert.h>
#include <stdint.h>
#include <stdio.h>

/* Test the small-shift conclusion by searching all allowed differences.
   For each residue a*d mark the interval [a*d, a*d+W] on the circle. */
static int cover(int n, int j, int a) {
    int diff[2049] = {0};
    int w = n/j;
    for (int d = -w; d <= w; d++) {
        int x = (a*d%n+n)%n;
        diff[x]++;
        if (x+w >= n) diff[0]++;
        if (x+w+1 != n) diff[(x+w+1)%n]--;
    }
    int active = 0;
    for (int t = 0; t < n; t++) {
        active += diff[t];
        if (active == 0) return 0;
    }
    return 1;
}

static void shifts(void) {
    int cases = 0, targets = 0, bad = 0;
    for (int j = 4; j <= 8; j *= 2)
    for (int n = 128; n <= 2048; n *= 2) {
        assert(!cover(n,j,1)); /* the two local directions coincide */
        bad++;
        for (int a = 0; a < n; a++) {
            int ok = 1;
            for (int i = 0; i <= j; i++)
            for (int k = 0; k <= j; k++) {
                int delta = a*i%n - a*k%n;
                if (i!=k && delta >= 0 && delta < j*j) ok = 0;
            }
            if (!ok) continue;
            assert(cover(n,j,a));
            cases++;
            targets += n;
        }
    }
    assert(cases > 0);
    printf("%d separated slopes, %d target residues, %d collapsed controls\n",
           cases,targets,bad);
}

/* Coherent 2-adic square roots, chosen 1 modulo 4.
   Synthetic directions only, with no identification as elliptic logarithms. */
static int slope(int d, int n) {
    int a = 1;
    for (int k = 8; k <= n; k *= 2) {
        if ((a*a-d)%(2*k)) a += k/2;
        assert((a*a-d)%(2*k) == 0);
    }
    return a;
}

struct counts { int64_t points, halves, missed; };

/* Enumerate a diagonal ellipsoid and a single residue cell. Given all
   nonpivot coordinates, the pivot lies in [-n/2,n/2] modulo n. */
static void enumerate(int n, int r, int k, int sq, int label, int odd, struct counts *c) {
    if (k == r) {
        int x = (n/2 - label%n + n)%n;
        for (int i = x-n; i <= x; i += n) {
            if (sq + 4*i*i > n*n) continue;
            c->points++;
            if (!(i%2) && !odd) c->halves++;
            if (!(odd >> 2)) c->missed++; /* ignores parity of first free coordinate */
        }
        return;
    }
    int d = (8 << k)+1, a = slope(d,n);
    int w = k+2;
    for (int i = -n/w; i <= n/w; i++) {
        int total = sq + w*w*i*i;
        if (total <= n*n)
            enumerate(n,r,k+1,total,label+a*i,odd | ((i%2 != 0)<<k),c);
    }
}

static int passes(int b, int64_t all, int64_t half) {
    return 4*all <= 3*(1<<b)*half;
}

int main(void) {
    shifts();
    for (int r = 2; r <= 4; r++) {
        int n = r==2 ? 2048 : 512;
        struct counts c = {0};
        enumerate(n,r,1,0,0,0,&c);
        printf("r=%d modulus=%d points=%lld halves=%lld parity omitted=%lld\n",
            r,n,(long long)c.points,(long long)c.halves,(long long)c.missed);
        assert(c.halves > 0);
        assert(passes(r,c.points,c.halves));
        assert(!passes(r-1,c.points,c.halves));
        assert(passes(r-1,c.points,c.missed));
    }
    return 0;
}
