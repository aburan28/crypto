#include <assert.h>
#include <stdio.h>

/* Two base-four digits or two base-two digits, least significant first. */
static unsigned red(unsigned a) { return (a & 1) | ((a >> 1) & 2); }
static unsigned inc(unsigned x) { return 2*(x & 1) + 4*(x & 2); }
static unsigned add(unsigned a, unsigned b) {
    return ((a+b) & 3) | (((a & 12)+(b & 12)) & 12);
}
static unsigned alt(unsigned x, unsigned y) {
    return ((x & (y >> 1)) ^ (y & (x >> 1))) & 1;
}

typedef struct { unsigned u, v; } Up;
static unsigned back(Up b) { return inc(red(b.u) ^ b.v); }
static unsigned ct(unsigned e, Up b, unsigned norm) {
    return alt((e ? red(b.u) : 0) ^ b.v, norm);
}

int main(void) {
    unsigned checks=0, wrong=0, drop=0, cross=0, mismatch=0;
    for (unsigned a=0; a<16; ++a) {
        assert(inc(red(a)) == add(a,a));
        Up f={a,0}, g={a,red(a)};
        assert(back(f)==add(a,a) && back(g)==0);
        cross += inc(red(g.u)) != 0;
        for (unsigned b=0; b<16; ++b) {
            Up z={add(a,b),red(b)};
            if (red(a)!=red(b)) {
                assert(red(z.u)!=0);
                ++mismatch;
                continue;
            }
            unsigned x=red(a);
            assert(red(z.u)==0 && inc(red(z.u >> 1))==z.u);
            assert(back(z)==inc(x) && z.v==x);
            wrong += inc(red(z.u))!=inc(x);
            for (unsigned c=0; c<16; ++c)
                for (unsigned d=0; d<16; ++d) {
                    if (red(c)!=red(d)) continue;
                    Up w={add(c,d),red(d)};
                    assert(red(w.u)==0 && back(w)==inc(red(c)));
                    for (unsigned e=0; e<2; ++e) {
                        unsigned s=e*alt(red(a),red(c));
                        unsigned t=(1-e)*alt(red(b),red(d));
                        assert(ct(e,f,w.v)==s && ct(e,g,w.v)==(1-e)*alt(x,w.v));
                        assert(ct(e,z,w.v)==(s^t));
                        drop += ct(e,z,w.v)!=s;
                        ++checks;
                    }
                }
        }
    }
    assert(checks==8192 && mismatch==192 && cross==12 && wrong==48 && drop==1536);
    printf("transport %u, unequal reductions rejected %u\n",checks,mismatch);
    printf("corrupt projection: cross failures %u, norm errors %u; omitted summand errors %u\n",
           cross,wrong,drop);
}
