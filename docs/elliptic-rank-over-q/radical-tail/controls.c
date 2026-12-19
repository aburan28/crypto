#include <assert.h>
#include <stdio.h>

enum { N=6, MASKS=32768 };
static unsigned previous[MASKS][N+1];
static unsigned counts[MASKS][N+1], strata[MASKS][N+1][N+1];
static unsigned defects[MASKS], failures;

static unsigned dim(unsigned size) {
    assert(size && !(size & (size-1)));
    unsigned k=0;
    while (size>1) { size>>=1; ++k; }
    return k;
}

static unsigned omega(unsigned x) {
    unsigned lo=x&21, hi=(x>>1)&21;
    return hi | ((lo^hi)<<1);
}

static unsigned parity(unsigned x) {
    x ^= x>>4; x ^= x>>2; x ^= x>>1;
    return x&1;
}

static unsigned apply(const unsigned *rows, unsigned x) {
    unsigned y=0;
    for (unsigned i=0; x; x>>=1,++i) if (x&1) y^=rows[i];
    return y;
}

static void check(unsigned a, unsigned n) {
    unsigned core=2*a, end=1u<<core, cap=1u<<n;
    unsigned total=1u<<(n*(n-1)/2), fibers=0;
    unsigned max_tail=0;
    for (unsigned m=0; m<total; ++m) {
        unsigned rows[N]={0}, d[N]={0}, key=0, flag=1;
        for (unsigned j=1; j<n; ++j)
            for (unsigned i=0; i<j; ++i,flag<<=1)
                if (m&flag) { rows[i]|=1u<<j; rows[j]|=1u<<i; }
        for (unsigned i=0; i<core; ++i)
            for (unsigned j=0; j<core; ++j) {
                unsigned v=parity((rows[i]^apply(rows,omega(1u<<i))) & (1u<<j))
                         ^ parity(rows[i]&omega(1u<<j));
                d[i]|=v<<j;
                if (j<i) key=2*key+v;
            }
        unsigned rad=0, sub=0, both=0, dz=0;
        for (unsigned x=0; x<cap; ++x) {
            unsigned y=apply(rows,x);
            rad+=!y;
            if (x>=end || n!=core) continue;
            unsigned z=apply(d,x);
            dz+=!z;
            if (y) continue;
            sub++;
            both+=!z;
            assert((!z)==(!apply(rows,omega(x))));
        }
        counts[key][dim(rad)]++;
        if (n==core) {
            unsigned c=dim(both)/2, t=dim(sub)-2*c;
            defects[key]=a-dim(dz)/2;
            assert(!(dim(both)%2) && !(t%2) && !(dim(dz)%2));
            assert(t<=defects[key]);
            strata[key][c][t]++;
            if (t) failures++;
        }
    }
    for (unsigned key=0; key<MASKS; ++key) {
        unsigned size=0;
        for (unsigned k=0; k<=n; ++k) size+=counts[key][k];
        if (!size) continue;
        ++fibers;
        assert(size==(total>>(a*(a ? a-1 : 0))));
        if (n==core) {
            for (unsigned c=0; c<=a; ++c)
                for (unsigned t=0; t<=core; t+=2) {
                    unsigned cost=c*c+2*c*defects[key]+t*(t ? t-1 : 0)/2;
                    if (strata[key][c][t])
                        assert(((unsigned long long)strata[key][c][t]<<cost)<=8ull*size);
                }
            if (!key) assert(counts[key][n]==1 && size==(1u<<(a*a)));
        } else {
            for (unsigned k=0; k<=n; ++k) {
                unsigned expected=0;
                if (k) expected+=previous[key][k-1]<<(n-k);
                if (k+1<n) expected+=previous[key][k+1]*((1u<<(n-1))-(1u<<(n-k-2)));
                assert(expected==counts[key][k]);
            }
        }
        unsigned tail=0;
        for (unsigned i=n+1; i; --i) {
            unsigned k=i-1;
            tail+=counts[key][k];
            unsigned scaled=tail<<(k*k/4);
            assert(scaled<=8*size);
            if (!a) assert((tail << (k*(k ? k-1 : 0)/2)) <= 4*size);
            if (scaled*1024/size>max_tail) max_tail=scaled*1024/size;
        }
    }
    assert(fibers==(1u<<(a*(a-1))));
    printf("F4 dimension %u, binary dimension %u, offsets %u, scaled max /1024 %u\n",
           a,n,fibers,max_tail);
    for (unsigned i=0;i<MASKS;++i) for (unsigned j=0;j<=n;++j) {previous[i][j]=counts[i][j]; counts[i][j]=0;}
}

int main(void) {
    for (unsigned a=0; a<=3; ++a) {
        for (unsigned i=0;i<MASKS;++i) for (unsigned j=0;j<=N;++j)
            for (unsigned k=0;k<=N;++k) strata[i][j][k]=0;
        for (unsigned n=2*a;n<=N;++n) check(a,n);
    }
    assert(failures);
    printf("%u kernels missed by requiring F4 closure\n",failures);
    return 0;
}
