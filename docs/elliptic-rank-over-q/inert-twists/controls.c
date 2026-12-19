#include <assert.h>
#include <stdint.h>
#include <stdio.h>

enum { N = 3, B = 1 << N };

static unsigned weight(unsigned u) {
    unsigned count = 0;
    for (; u; u >>= 1) count += u & 1u;
    return count;
}

static unsigned pairing(unsigned x, unsigned y) {
    return weight(((x >> N) & y) ^ ((y >> N) & x)) % 2;
}

// A row encodes (t,z) in its low and high halves. A subspace is a bitmap.
static uint64_t entry(unsigned r) { return UINT64_C(1) << r; }
static unsigned tables;

static uint64_t intersect(uint64_t space, unsigned d) {
    uint64_t result = 0;
    for (unsigned t = 0; t < B; ++t)
        result |= space & entry(t | ((d & t) << N));
    return result;
}

static void visit(uint64_t space, unsigned depth) {
    uint64_t fit[B];
    ++tables;
    for (unsigned d = 0; d < B; ++d) fit[d] = intersect(space, d);
    for (unsigned d = 0; d < B; ++d) {
        unsigned distance = N + 1, size = 0;
        for (unsigned e = 0; e < B; ++e)
            if (fit[e] == 1 && weight(d ^ e) < distance) distance = weight(d ^ e);
        for (unsigned x = 0; x < B*B; ++x) {
            if (!(fit[d] & entry(x))) continue;
            ++size;
            for (unsigned i = 1; i < B; i <<= 1)
                if (x & i) assert(!(fit[d ^ i] & ~fit[d]) && !(fit[d ^ i] & entry(x)));
        }
        assert(size == (1u << distance));
    }
    if (depth == N) return;
    // Adjoin the least row outside the current span in each extension.
    // Increasing pivot rows are chosen greedily from the final subspace.
    unsigned last = 0;
    for (unsigned j = 1; j < B*B; ++j)
        if (space & entry(j)) last = j;
    for (unsigned x = last + 1; x < B*B; ++x) {
        uint64_t next = space;
        for (unsigned y = 0; y <= last; ++y) {
            if (!(space & entry(y))) continue;
            if (pairing(x,y) || (x ^ y) < x) { next = 0; break; }
            next |= entry(x ^ y);
        }
        if (next) visit(next, depth + 1);
    }
}

static int nonsquare(int64_t x, int p) {
    x = (x%p + p)%p;
    assert(x);
    for (int j = 1; j < p; ++j) if (j*j%p == x) return 0;
    return 1;
}

static int valuation(int64_t *x, int p) {
    int v = 0;
    assert(*x);
    while (*x%p == 0) { *x /= p; ++v; }
    return v;
}

static void local(void) {
    unsigned count = 0, reversed = 0, dropped = 0;
    for (int p = 5; p <= 7; p += 2) {
        int h = 2;
        while (!nonsquare(h,p)) ++h;
        for (int split = 0; split <= 1; ++split) {
            int64_t u = 1;
            for (int n = 1; n <= 4; ++n) {
                u *= p;
                for (int c = 1; c < p; ++c) {
                    int delta = nonsquare(-c,p);
                    unsigned seen = 0;
                    for (int64_t x = 0; x < p*p*u; ++x) {
                        int64_t unit = x-c, pair = x*x-(split ? 1 : h)*u*u;
                        if (!unit || !pair) continue;
                        int64_t rhs = unit*pair;
                        if (valuation(&rhs,p)%2 || nonsquare(rhs,p)) continue;
                        assert(valuation(&unit,p)%2 == 0);
                        int z = nonsquare(unit,p);
                        // In the unramified quadratic case take the norm valuation / 2.
                        int64_t first = x-u;
                        int t = (split ? valuation(&first,p) : valuation(&pair,p)/2)%2;
                        seen |= 1u << (2*t+z);
                    }
                    unsigned expected = !delta ? 5u : (n%2 ? 9u : 3u);
                    assert(seen == expected);
                    ++count;
                    if (seen != (delta ? 5u : (n%2 ? 9u : 3u))) ++reversed;
                    if (seen != (delta ? 9u : 5u)) ++dropped;
                }
            }
        }
    }
    assert(count == reversed && dropped > 0);
    printf("%u local tables, %u changed signs, %u failures ignoring multiplicity\n",
           count, reversed, dropped);
}

int main(void) {
    visit(1, 0);
    assert(tables == 1+63+315+135);
    uint64_t bad = entry(0)|entry(1)|entry(B)|entry(B+1);
    assert(pairing(1,B));
    for (unsigned d = 0; d < B; ++d) assert(intersect(bad,d) != 1);
    printf("%u isotropic spaces, asymmetric control has no correcting signs\n", tables);
    local();
    return 0;
}
