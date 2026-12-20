#include <assert.h>
#include <stdio.h>

/* Bit x stores the value on the binary expansion of x. */
static unsigned table(unsigned mask) {
    unsigned word = 0;
    for (unsigned x = 0; x < 16; ++x) {
        unsigned bit = 0, k = 0;
        for (unsigned i = 0; i < 4; ++i)
            for (unsigned j = i; j < 4; ++j)
                bit ^= (mask >> k++) & (x >> i) & (x >> j) & 1u;
        word |= bit << x;
    }
    return word;
}

/* Norm is the high nibble, diagonal is the low nibble. */
static unsigned form(unsigned a, unsigned b) {
    return ((a & (b >> 1)) ^ (b & (a >> 1))) & 1u;
}

static unsigned lifted(unsigned v, unsigned b, unsigned c, unsigned corrupt) {
    unsigned u = b >> 4, w = c >> 4;
    unsigned error = ((b & (w >> 2)) ^ (c & (u >> 2))) & 1u;
    return form(b,w) ^ form(c,u) ^ (v & form(u >> 2,w >> 2))
           ^ (corrupt & error);
}

int main(void) {
    unsigned differences = 0;
    for (unsigned v = 0; v < 2; ++v)
        for (unsigned b = 64; b < 80; ++b)
            for (unsigned c = 128; c < 144; ++c) {
                assert(lifted(v,b,c,0) == v);
                differences += lifted(v,b,c,1) != v;
            }
    assert(differences == 256);
    printf("lift pairs 512, changed adjoint violations %u\n",differences);
    unsigned t[1024], sharp = 0;
    for (unsigned i = 0; i < 1024; ++i) t[i] = table(i);
    for (unsigned i = 0; i < 1024; ++i)
        for (unsigned j = 0; j < 1024; ++j) {
            unsigned both = 65535u ^ (t[i] | t[j]);
            assert(both & 1u);
            sharp += both == 1u;
        }
    assert(sharp > 0);
    printf("four variables, 1048576 ordered pairs, origin alone %u\n",sharp);
    /* All five-variable first entries with the other entry fixed to x3 OR x4. */
    unsigned exact = 0, bad = 0;
    for (unsigned mask = 0; mask < 32768; ++mask) {
        unsigned count = 0, changed = 0;
        for (unsigned x = 0; x < 32; ++x) {
            unsigned bit = 0, k = 0;
            for (unsigned i = 0; i < 5; ++i)
                for (unsigned j = 0; j <= i; ++j)
                    bit ^= (mask >> k++) & (x >> i) & (x >> j) & 1u;
            if ((x >> 3) == 0) {
                count += !bit;
                changed += !(bit ^ ((x & 7u) == 7u));
            }
        }
        assert(count >= 2);
        exact += count == 2;
        bad += changed < 2;
    }
    assert(exact && bad);
    printf("five variables, 32768 pairs, exactly two %u, cubic violations %u\n",exact,bad);
}
