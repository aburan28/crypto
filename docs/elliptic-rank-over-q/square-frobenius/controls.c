#include <assert.h>
#include <stdio.h>

/* Matrix entries are the four bits, in row order. */
static int unit(int a) { return ((a & 1) & (a >> 3)) ^ ((a >> 1) & (a >> 2) & 1); }
static void actions(void) {
    int good = 0, bad = 0;
    for (unsigned h = 3; h < 65536; h += 4) {
        int sub = 1, found = 0, mask = 0;
        for (int a = 0; a < 16; a++) if (h >> a & 1) {
            mask |= a;
            found |= unit(a) && unit(a ^ 9);
            for (int b = 0; b < 16; b++) if (h >> b & 1)
                sub &= h >> (a ^ b) & 1;
        }
        if (!sub) continue;
        if ((mask & 6) == 6) { assert(found); good++; }
        else { assert(!found); bad++; }
    }
    assert(good && bad);
    printf("%d admissible images, %d triangular controls\n",good,bad);
}

/* Test the kernel on every vector, given the row masks of a bilinear form. */
static unsigned kernel(int n, const int *row) {
    unsigned k = 0;
    for (int x = 0; x < (1 << n); x++) {
        int z = 0;
        for (int i = 0; i < n; i++) if (x >> i & 1) z ^= row[i];
        k += !z;
    }
    return k;
}

static void forms(void) {
    int tests = 0, controls = 0;
    for (int n = 2; n <= 6; n++) {
        int m = (n-2)*(n-3)/2;
        for (int a = 0; a < (1 << m); a++) {
            int b[6] = {0}, p = 0;
            for (int i = 2; i < n; i++) for (int j = i+1; j < n; j++)
                if (a >> p++ & 1) { b[i] |= 1 << j; b[j] |= 1 << i; }
            unsigned old = kernel(n,b);
            for (int e = 0; e < (1 << (2*n)); e++) {
                if (!unit(e & 15) && e != 0 && e != 1) continue;
                int c[6] = {0};
                for (int i = 0; i < n; i++) {
                    c[i] = b[i];
                    int x = e >> (2*i);
                    for (int j = 0; j < n; j++) {
                        int y = e >> (2*j);
                        if (((x & (y >> 1)) ^ (y & (x >> 1))) & 1) c[i] ^= 1 << j;
                    }
                }
                unsigned now = kernel(n,c);
                if (e <= 1) { assert(old == now); controls++; }
                else { assert(old == 4*now); tests++; }
            }
        }
    }
    printf("%d radical drops, %d zero or singular controls\n",tests,controls);
}

static int bit(int x, int q) {
    x = (x%q+q)%q;
    assert(x);
    for (int i = 1; i < q; i++) if (i*i%q == x) return 0;
    return 1;
}

static int root(int a, int q) {
    for (int i = 1; i < q; i++) if ((i*i-a)%q == 0) return i;
    assert(0);
    return 0;
}

static void symbols(int q, int p, unsigned want) {
    for (int i = 2; i*i <= q; i++) assert(q%i);
    assert(q%8 == 1);
    for (int h = 0; h < 8; h++) {
        int i = (h&1 ? -1 : 1)*root(-1,q);
        int s = (h&2 ? -1 : 1)*root(2,q);
        int t = (h&4 ? -1 : 1)*root(p,q);
        unsigned mask = bit(1+i,q) | bit(2+s,q)<<1;
        if (p == 3) mask |= bit(t,q)<<2 | bit(1+i*s,q)<<3;
        if (p == 73) mask |= bit(3+8*i,q)<<2 | bit(9+2*s,q)<<3 | bit(t,q)<<4;
        assert(mask == want);
    }
    printf("q=%d auxiliary radicand %d symbol mask %u, all root choices passed\n",q,p,want);
}

int main(void) {
    actions();
    forms();
    symbols(937,3,3);
    symbols(1321,3,2); /* same splitting, one different sign */
    symbols(577,3,8);
    symbols(2593,3,0);
    symbols(73,2,3);
    symbols(1097,73,3);
    return 0;
}
