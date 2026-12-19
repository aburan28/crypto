#include <assert.h>
#include <stdio.h>

enum { max_dimension = 6 };

/* Read one bit for each unordered pair. Enumerate all kernel vectors
   directly, independently of the closed probability formulas. */
static unsigned nullity(unsigned n, unsigned long mask, int corrupt)
{
    unsigned rows[max_dimension] = {0};
    for (unsigned i = 0; i < n; ++i) {
        for (unsigned j = i + 1; j < n; ++j) {
            unsigned bit = mask & 1UL;
            mask >>= 1;
            rows[i] |= bit << j;
            rows[j] |= bit << i;
        }
    }
    if (corrupt)
        rows[0] ^= 1;
    unsigned size = 0;
    for (unsigned v = 0; v < (1U << n); ++v) {
        unsigned image = 0;
        for (unsigned i = 0; i < n; ++i)
            if ((v >> i) & 1U)
                image ^= rows[i];
        size += image == 0;
    }
    unsigned dim = 0;
    while ((1U << dim) < size)
        ++dim;
    assert((1U << dim) == size);
    return dim;
}

int main(void)
{
    for (unsigned n = 1; n <= max_dimension; ++n) {
        unsigned long total = 1UL << (n * (n - 1) / 2);
        unsigned long counts[max_dimension + 1] = {0};
        unsigned long parity_errors = 0;
        for (unsigned long mask = 0; mask < total; ++mask) {
            unsigned j = nullity(n, mask, 0);
            assert(j % 2 == n % 2);
            counts[j]++;
            parity_errors += nullity(n, mask, 1) % 2 != n % 2;
        }
        assert(counts[n] == 1 && parity_errors > 0);
        if (n % 2 == 0) {
            unsigned long expected = total;
            for (unsigned k = 1; k < n; k += 2) {
                assert(expected % (1UL << k) == 0);
                expected -= expected >> k;
            }
            assert(counts[0] == expected && counts[0] * 3 >= total);
            /* Substitute even exponents for the required odd ones. */
            unsigned long num = 1, den = 1;
            for (unsigned k = 2; k <= n; k += 2) {
                num *= (1UL << k) - 1;
                den <<= k;
            }
            assert(counts[0] * den != total * num);
        } else {
            assert(counts[0] == 0);
        }
        printf("n=%u total=%lu stay=%lu drop_to_zero=%lu parity_violations_after_flip=%lu\n",
               n, total, counts[n], counts[0], parity_errors);
    }
}
