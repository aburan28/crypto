#include <assert.h>
#include <stdint.h>
#include <stdio.h>

/* At depth n enumerate the possible obstructions in one summand.
   e=-1 denotes the subgroup of order 2^(n+1) in Q2/Z2.
   For e>=0 use the full cyclic group Z/2^e, including e=0. */
static int scan(int e, int n, int *killed, int *wrong) {
    int mod = 1 << (e < 0 ? n+1 : e);
    int mask = 0;
    *wrong = *killed = 0;
    for (int a = 0; a < mod; a++) {
        int b = (a << n) % mod;
        if (2*b % mod) continue;
        if (!b) (*killed)++;
        mask |= 1 << (b != 0);
        *wrong |= 1 << ((2*b % mod) != 0);
    }
    return mask;
}

/* Enumerate low classes, including every rational adjustment.
   Change basis to mix obstruction and rational coordinates. */
static uint64_t classes(int rank, int a, int b, int c) {
    uint64_t bits = 0;
    for (int u = 0; u < 8; u++) {
        if (!(a >> (u&1) & 1) || !(b >> ((u>>1)&1) & 1) || !(c >> (u>>2) & 1)) continue;
        for (int v = 0; v < (1 << rank); v++) {
            int z = 8*v + u;
            bits |= UINT64_C(1) << (z ^ (z>>1));
        }
    }
    return bits;
}

static int count(uint64_t x) {
    int n = 0;
    for (; x; x &= x-1) n++;
    return n;
}

static int parity(int x, int p) {
    assert(x != 0);
    int bit = 0;
    while (x%p == 0) {
        bit ^= 1;
        x /= p;
    }
    return bit;
}

static int label(int x, int y) {
    assert((long long)y*y == (long long)x*(x-41)*(x+41));
    int u = x ? x : -41*41;
    int v = x != 41 ? x-41 : 41*82;
    return (u<0) + 2*parity(u,41) + 4*parity(v,41) + 8*parity(v,2);
}

static int spans(const int *images) {
    unsigned seen = 0;
    int size = 0;
    for (int t = 0; t < 16; t++) {
        int x = 0;
        for (int j = 0; j < 4; j++) if (t >> j & 1) x ^= images[j];
        if (!(seen >> x & 1u)) size++;
        seen |= 1u << x;
    }
    return size;
}

static int ternary(int d, int c) {
    int total = 0;
    for (int x = -d; x <= d; x++)
    for (int y = -d; y <= d; y++)
    for (int z = -d; z <= d; z++)
        if (x*x + 2*y*y + c*z*z == d) total++;
    return total;
}

static void curves(void) {
    int a[] = {label(0,0),label(41,0),label(-9,120),label(841,24360)};
    assert(spans(a) == 16);
    a[2] ^= 1; /* drop the sign of the first non-torsion candidate */
    assert(spans(a) == 8);
    int p = ternary(113,8), q = ternary(113,32);
    assert(p == 32 && q == 24 && p != 2*q);
    assert(ternary(41,8) == 2*ternary(41,32));
    printf("41 gives 16 tags, 8 with sign dropped. 113 gives %d versus 2*%d.\n",p,q);
}

int main(void) {
    curves();
    int cases = 0, tests = 0, late = 0, shift = 0, lost = 0, persistent = 0;
    for (int r = 0; r <= 3; r++)
    for (int e = 0; e <= 6; e++)
    for (int f = 0; f <= 6; f++)
    for (int d = 0; d <= 1; d++) {
        int depth = e > f ? e : f;
        uint64_t previous = UINT64_MAX, product = 1;
        uint64_t limit = classes(r,1,1,d ? 3 : 1);
        int first = -1;
        for (int n = 0; n <= 7; n++) {
            int ka,kb,kc,wa,wb,wc;
            int a = scan(e,n,&ka,&wa);
            int b = scan(f,n,&kb,&wb);
            int c = scan(-d,n,&kc,&wc);
            uint64_t cur = classes(r,a,b,c);
            assert((cur & previous) == cur);
            assert(product == (UINT64_C(1) << (n*r)) * ka*kb*kc);
            assert((cur == limit) == (n >= depth));
            if (cur == limit && first < 0) first = n;
            if (cur == previous && cur != limit) late++;
            if (cur != classes(r,wa,wb,wc)) shift++;
            if (cur != classes(0,a,b,c)) lost++;
            product *= count(cur);
            previous = cur;
            tests++;
        }
        assert(first == depth && count(limit) == (1 << (r+d)));
        if (count(limit) != (1 << r)) persistent++;
        cases++;
    }
    assert(shift && late && lost && persistent == cases/2);
    printf("%d models, %d depth checks, %d persistent corrections\n",cases,tests,persistent);
    printf("%d premature plateaus, %d wrong reductions, %d missed rational adjustments\n",
           late,shift,lost);
    return 0;
}
