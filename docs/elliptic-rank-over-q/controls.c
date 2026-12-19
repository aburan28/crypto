#include <assert.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

enum { max_primes = 4, max_width = 2 * max_primes };

static bool prime(int p)
{
    if (p < 2)
        return false;
    for (int d = 2; d <= p / d; ++d)
        if (p % d == 0)
            return false;
    return true;
}

/* Enumerate nonzero squares directly without using reciprocity. */
static unsigned nonsquare_bit(int value, int p)
{
    int a = (value % p + p) % p;
    assert(a != 0);
    for (int x = 1; x < p; ++x)
        if (x * x % p == a)
            return 0;
    return 1;
}

static void matrix(const int *p, size_t k, bool flip, unsigned rows[max_width])
{
    for (size_t i = 0; i < k; ++i) {
        assert(prime(p[i]) && p[i] % 2 != 0);
        unsigned a_row = 0;
        unsigned diagonal = 0;
        for (size_t j = 0; j < k; ++j) {
            if (i == j)
                continue;
            assert(p[i] != p[j]);
            unsigned bit = nonsquare_bit(p[j], p[i]);
            if (flip && ((i == 0 && j == 1) || (i == 1 && j == 0)))
                bit ^= 1;
            a_row |= bit << j;
            diagonal ^= bit;
        }
        a_row |= diagonal << i;
        unsigned d_plus = nonsquare_bit(2, p[i]);
        unsigned d_minus = nonsquare_bit(-2, p[i]);
        rows[i] = (a_row ^ (d_minus << i)) | (d_plus << (i + k));
        rows[i + k] = d_plus << i | ((a_row ^ (d_plus << i)) << k);
    }
}

static unsigned parity(unsigned value)
{
    unsigned result = 0;
    while (value != 0) {
        result ^= value & 1;
        value >>= 1;
    }
    return result;
}

static unsigned kernel_cardinality(const unsigned *rows, size_t width)
{
    unsigned count = 0;
    for (unsigned vector = 0; vector < (1u << width); ++vector) {
        bool in_kernel = true;
        for (size_t i = 0; i < width; ++i)
            in_kernel = in_kernel && parity(rows[i] & vector) == 0;
        count += in_kernel;
    }
    return count;
}

int main(void)
{
    const int family[max_primes] = {17, 137, 257, 433};
    unsigned rows[max_width];
    for (size_t k = 1; k <= max_primes; ++k) {
        matrix(family, k, false, rows);
        unsigned size = kernel_cardinality(rows, 2 * k);
        assert(size == (1u << (2 * k)));
        printf("k=%zu: pure kernel cardinality %u\n", k, size);
    }

    matrix(family, max_primes, true, rows);
    unsigned flipped = kernel_cardinality(rows, max_width);
    assert(flipped == (1u << (max_width - 2)));

    const int arithmetic_control[] = {17, 41};
    matrix(arithmetic_control, 2, false, rows);
    unsigned changed_pair = kernel_cardinality(rows, 4);
    assert(changed_pair == 4);
    printf("Flipped reciprocal entries: kernel cardinality %u instead of 256\n", flipped);
    printf("Prime-pair control (17, 41): kernel cardinality %u instead of 16\n", changed_pair);

    // Model the linear-algebra refinement with three alternating blocks.
    unsigned pairing[max_width] = {0};
    for (size_t i = 0; i < max_width - 2; i += 2) {
        pairing[i] = 1u << (i + 1);
        pairing[i + 1] = 1u << i;
    }
    const unsigned radical = kernel_cardinality(pairing, max_width);
    assert(radical == 4);
    pairing[max_width - 2] = 1u << (max_width - 1);
    pairing[max_width - 1] = 1u << (max_width - 2);
    const unsigned no_radical = kernel_cardinality(pairing, max_width);
    assert(no_radical == 1);
    printf("Alternating pairing model: radical cardinality %u, full-rank control %u\n",
           radical, no_radical);
}
