#include <assert.h>
#include <stdint.h>
#include <stdio.h>

typedef uint64_t U;
static const U prime[] = {17, 1361, 3617, 3707633};

/* PARI qfsolve witnesses, checked below with no PARI dependency. */
struct column { unsigned mask, i; U a,b,c; };
static const struct column rows[] = {
    {1, 0, 4, 67, 69},
    {2, 1, 4, 5443, 5445},
    {3, 0, 32, 1, 137},
    {3, 1, 1, 32, 137},
    {4, 2, 4, 14467, 14469},
    {5, 0, 104, 1, 433},
    {5, 2, 1, 104, 433},
    {6, 1, 4, 17, 1033},
    {6, 2, 17, 4, 1033},
    {7, 0, 392, 1, 2745},
    {7, 1, 93, 32, 8645},
    {7, 2, 64, 11, 4197},
    {8, 3, 4, 14830531, 14830533},
    {9, 0, 608, 1, 3161},
    {9, 3, 1, 608, 3161},
    {10, 1, 139, 4, 9253},
    {10, 3, 4, 139, 9253},
    {11, 0, 23688, 1, 120769},
    {11, 1, 3537, 16, 182105},
    {11, 3, 36, 419, 94165},
    {12, 2, 724, 1, 43585},
    {12, 3, 1, 724, 43585},
    {13, 0, 12992, 1, 127593},
    {13, 2, 3493, 16, 245493},
    {13, 3, 89, 148, 175257},
    {14, 1, 36820, 1, 1363281},
    {14, 2, 32572, 13, 2165685},
    {14, 3, 196, 641, 1471425},
    {15, 0, 2908072, 1, 12728657},
    {15, 1, 159503, 4, 6186529},
    {15, 2, 249188, 11, 15328933},
    {15, 3, 7972, 631, 16399729},
};

static U gcd(U a, U b) { return b ? gcd(b,a%b) : a; }

static U mul(U a, U b) {
    assert(!a || b <= UINT64_MAX/a);
    return a*b;
}

static U power(U a, U n, U p) {
    U r = 1;
    a %= p;
    for (; n; n >>= 1) {
        if (n & 1) r = mul(r,a)%p;
        a = mul(a,a)%p;
    }
    return r;
}

static int sq(U c, U p) { return power(c,(p-1)/2,p)==1; }

static void check_prime(U p) {
    assert(p > 2 && p%16 == 1);
    for (U d=2; d <= p/d; d++) assert(p%d);
    assert(power(2,(p-1)/4,p)==p-1);
}

static int conic(U p, U m, U a, U b, U c) {
    U lhs = mul(c,c), part = mul(p,mul(a,a));
    return a && b && c && gcd(gcd(a,b),c)==1 && lhs >= part &&
        lhs-part == mul(m,mul(b,b));
}

int main(void) {
    unsigned seen[16] = {0}, tests=0;
    for (unsigned i=0; i<4; i++) {
        check_prime(prime[i]);
        for (unsigned j=0; j<4; j++)
            if (i!=j) assert(sq(prime[i],prime[j]));
    }
    for (unsigned k=0; k<sizeof rows/sizeof *rows; k++) {
        struct column w=rows[k];
        assert(w.i<4 && w.mask<16 && (w.mask & (1u<<w.i)));
        assert(!(seen[w.mask] & (1u<<w.i)));
        seen[w.mask] |= 1u<<w.i;
        U m=1;
        for (unsigned j=0; j<4; j++) if (w.mask & (1u<<j)) {
            if (j!=w.i) m=mul(m,prime[j]);
            assert(sq(w.c,prime[j]));
            tests++;
        }
        assert(conic(prime[w.i],m,w.a,w.b,w.c));
        assert(!conic(prime[w.i],m,w.a,w.b,w.c+1));
        assert(!conic(prime[w.i],m,2*w.a,2*w.b,2*w.c));
    }
    for (unsigned mask=1; mask<16; mask++) assert(seen[mask]==mask);
    printf("15 subproducts, 32 columns, %u residues, 64 mutations rejected\n",tests);
    /* Same elementary conditions but a negative higher symbol. */
    check_prime(433);
    assert(sq(433,17) && sq(17,433) && conic(17,433,48,1,199));
    assert(!sq(199,17) && sq(199,433));
    puts("17*433 passes the pair test but the column c=199 fails at 17");
    /* One direct transport from the singleton 17, checking both roots. */
    const U x=681, y=68, q=385153, p=17;
    check_prime(q);
    assert(x*x==q+p*y*y && x%p==1 && y%p==0 && sq(x,q));
    U z=mul(x,power(y,q-2,q))%q;
    assert(z*z%q==p && sq(69+4*z,q) && sq(69+4*(q-z),q));
    U a=4*x+69*y, c=69*x+p*4*y;
    assert(conic(p,q,a,67,c) && sq(c,p) && sq(c,q));
    assert(conic(q,p,67,a,c));
    assert(!conic(p,q,a,67,69*x-p*4*y));
    puts("17 -> 17*385153 transport and swapped column passed, mixed sign rejected");
}
