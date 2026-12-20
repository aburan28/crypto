#include <assert.h>
#include <stdio.h>

// Two coordinates over F4 = F2[w]/(w^2+w+1).
static unsigned mul(unsigned x, unsigned y) {
    unsigned t = ((y & 1) ? x : 0) ^ ((y & 2) ? (x << 1) : 0);
    return (t & 4) ? (t ^ 7) : t;
}

static unsigned eval(unsigned h, unsigned x) {
    return mul(h & 3,x & 3) ^ mul(h >> 2,x >> 2);
}

static unsigned pullback(unsigned h) {
    unsigned m = 0, bit = 1;
    for (unsigned i=1; i<16; i*=2)
        for (unsigned j=2*i; j<16; j*=2, bit*=2) {
            unsigned v=eval(h,i), w=eval(h,j);
            if (v && w && v != w) m |= bit;
        }
    return m;
}

static unsigned form(unsigned m, unsigned x, unsigned y) {
    unsigned a = 0;
    for (unsigned i=1; i<16; i*=2)
        for (unsigned j=2*i; j<16; j*=2, m>>=1)
            if (m&1) a ^= ((x&i) && (y&j)) ^ ((x&j) && (y&i));
    return a;
}

static unsigned radical(unsigned m) {
    unsigned c=0;
    for (unsigned x=0; x<16; ++x) {
        unsigned row=0;
        for (unsigned y=1; y<16; y*=2) row |= form(m,x,y);
        c += !row;
    }
    return c;
}

static unsigned audit(int omit_second) {
    unsigned span[64]={1}, count=0, failed=0, wrong=0;
    for (unsigned h=1; h<(omit_second?4u:16u); ++h)
        for (unsigned m=0; m<64; ++m) if (span[m]) span[m^pullback(h)]=1;
    for (unsigned m=0; m<64; ++m) count+=span[m];
    for (unsigned x=1; x<16; ++x)
        for (unsigned y=1; y<16; ++y) if (x!=y) {
            unsigned ones=0;
            for (unsigned m=0; m<64; ++m) if (span[m]) ones+=form(m,x,y);
            failed+=2*ones!=count;
        }
    for (unsigned offset=0; offset<64; ++offset) {
        unsigned total=0;
        for (unsigned m=0; m<64; ++m) if (span[m]) total+=radical(m^offset);
        wrong+=16*total != 46*count;
    }
    printf("%u of 64 forms, %u unbalanced pairs, %u incorrect means\n",count,failed,wrong);
    if (!omit_second) assert(count==16 && !failed && !wrong);
    else assert(failed && wrong);
    return count;
}

int main(void) {
    audit(0);
    audit(1);
    return 0;
}
