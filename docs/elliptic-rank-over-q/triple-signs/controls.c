/* Independent signed enumeration of x^2 + 2y^2 + 8z^2.
   Even z simultaneously counts the coefficient-32 equation. */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
typedef int64_t I;
enum { M = 3*5*7*11*13 };
static unsigned char residue[M];

static void check(I n, int positive) {
    I a = 0, b = 0;
    assert(n % 8 == 1);
    for (I z = 0; 8*z*z <= n; ++z) {
        I rem = n - 8*z*z;
        /* An odd y would force x^2 = 7 mod 8. */
        for (I y = 0; 2*y*y <= rem; y += 2) {
            I s = rem - 2*y*y;
            if (!residue[s % M]) continue;
            I x = (I)sqrt((double)s);
            while (x*x > s) --x;
            while ((x+1)*(x+1) <= s) ++x;
            if (x*x != s) continue;
            I w = (x ? 2 : 1)*(y ? 2 : 1)*(z ? 2 : 1);
            a += w;
            if (z % 2 == 0) b += w;
        }
    }
    assert((a == 2*b) == positive);
    printf("%" PRId64 " %" PRId64 " %" PRId64 "\n", n, a, b);
}

int main(void) {
    for (I i = 0; i < M; ++i) residue[i*i % M] = 1;
    for (int j = 0; j < 2; ++j) {
        I primes[3] = {433, 1033, j ? 25841 : 1609};
        for (int mask = 1; mask < 8; ++mask) {
            I n = 1;
            for (int i = 0; i < 3; ++i)
                if ((mask >> i) & 1) n *= primes[i];
            check(n, !j && mask == 7);
        }
    }
    return 0;
}
