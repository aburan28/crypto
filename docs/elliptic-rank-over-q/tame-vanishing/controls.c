#include <assert.h>
#include <stdio.h>

/* Group presentation S^6 = T^m = 1, ST = T^3 S.
   m=4 on four binary planes and m=2 on (Z/8)^2. */
static unsigned binary, broken;
static unsigned pack(unsigned x, unsigned y) {
    return (x&7u) | ((y&7u)<<3);
}
static unsigned plus(unsigned x, unsigned y) {
    return binary ? x^y : pack(x+y,(x>>3)+(y>>3));
}
static unsigned neg(unsigned x) {
    return binary ? x : pack(-x,-(x>>3));
}
static unsigned S(unsigned x) {
    if (!binary) return broken ? x : pack(-(x>>3), (x&7u)-(x>>3));
    unsigned out=0;
    for (unsigned i=0;i<4;i++) {
        unsigned a=(x>>(2*i))&3u;
        unsigned b=(a>>1) | (((a^(a>>1))&1u)<<1);
        out |= (broken ? a : b) << (2*((4-i)%4));
    }
    return out;
}
static unsigned T(unsigned x) {
    return binary ? ((x<<2)&255u)|(x>>6) : neg(x);
}
static unsigned sum(unsigned (*op)(unsigned), unsigned x, unsigned n) {
    unsigned a=0;
    for (unsigned i=0;i<n;i++) a=plus(op(a),x);
    return a;
}
static unsigned char table[256][256];
static void run(void) {
    unsigned n=binary?256:64, m=binary?4:2;
    unsigned principal=0, cocycles=0, noncommuting=0;
    for (unsigned u=0;u<n;u++)
        for (unsigned v=0;v<n;v++) table[u][v]=0;
    for (unsigned x=0;x<n;x++) {
        assert(S(T(x))==T(T(T(S(x)))));
        noncommuting+=S(T(x))!=T(S(x));
        unsigned u=plus(S(x),neg(x)),v=plus(T(x),neg(x));
        principal+=!table[u][v];
        table[u][v]=1;
    }
    for (unsigned u=0;u<n;u++)
        for (unsigned v=0;v<n;v++) {
            int ok=!sum(S,u,6) && !sum(T,v,m) &&
                plus(u,S(v))==plus(sum(T,v,3),T(T(T(u))));
            assert(!table[u][v] || ok);
            if (!broken) assert(ok==table[u][v]);
            cocycles+=ok;
        }
    assert(binary ? noncommuting>0 : noncommuting==0);
    if (broken) assert(principal<n && cocycles>principal);
    else assert(principal==n && cocycles==n);
    printf("size %u, inertia order %u, remove cubic action %u, ST != TS on %u, cocycles %u, principal %u\n",
        n,m,broken,noncommuting,cocycles,principal);
}
int main(void) {
    for (binary=0;binary<2;binary++)
        for (broken=0;broken<2;broken++) run();
}
