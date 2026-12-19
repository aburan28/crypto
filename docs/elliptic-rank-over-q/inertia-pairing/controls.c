#include <assert.h>
#include <stdio.h>

static unsigned pair(unsigned v, unsigned w) {
    return ((v & (w >> 1)) ^ ((v >> 1) & w)) & 1;
}

// The central component of a product of two lifts with zero central bits.
static unsigned product(unsigned x, unsigned y, unsigned n) {
    unsigned z = 0, bit = 1;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = i+1; j < n; ++j, bit <<= 1)
            if (pair(x >> (2*i), y >> (2*j))) z |= bit;
    return z;
}

static unsigned rank(unsigned mask, unsigned n) {
    unsigned a[6] = {0}, r = 0;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = i+1; j < n; ++j, mask >>= 1)
            if (mask & 1) {
                a[i] |= 1u << j;
                a[j] |= 1u << i;
            }
    for (unsigned i = 0; i < n; ++i) {
        unsigned k = r;
        while (k < n && !(a[k] & (1u << i))) ++k;
        if (k == n) continue;
        unsigned t = a[k];
        a[k] = a[r];
        a[r++] = t;
        for (k = r; k < n; ++k) if (a[k] & (1u << i)) a[k] ^= t;
    }
    return r;
}

int main(void) {
    const unsigned expected[] = {0,1,1,7,28,868,13888};
    for (unsigned n = 1; n <= 6; ++n) {
        unsigned bit = 1, count = 0;
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = i+1; j < n; ++j, bit <<= 1)
                for (unsigned v = 1; v < 4; ++v)
                    for (unsigned w = 1; w < 4; ++w) {
                        unsigned x = v << (2*i), y = w << (2*j);
                        unsigned delta = product(x,y,n) ^ product(y,x,n);
                        assert(delta == (v == w ? 0 : bit));
                    }
        for (unsigned mask = 0; mask < bit; ++mask) {
            unsigned r = rank(mask,n);
            assert(r % 2 == 0);
            count += r == n - n%2;
        }
        assert(count == expected[n]);
        printf("dimension %u maximal %u of %u\n",n,count,bit);
    }
    return 0;
}
