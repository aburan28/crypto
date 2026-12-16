// Ordered words on signed integers with at most one sign per absolute
// label. Keep only words whose first two absolute labels are distinct.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
using U = unsigned long;
constexpr int limit = 7;
using Table = std::array<std::array<U, limit+1>, limit+1>;

static void check(bool ok) {
    if (!ok) throw std::logic_error("word accounting invariant");
}

static U factorial(int n) {
    U z = 1;
    for (int i = 2; i <= n; ++i) z *= i;
    return z;
}

struct Totals {
    Z F, G, C, B, E;
};

// Enumerate partitions of m by their counts of parts of size a.
// Equal parts can be permuted without changing the signed vector.
static void partitions(int h, int m, int a, int left, int length, int g,
                       U orderDiv, U labelDiv, Totals& out) {
    if (left == 0) {
        Z vectors = 1;
        for (int i = 0; i < length; ++i) vectors *= 2*(h-i);
        check(vectors % labelDiv == 0);
        vectors /= labelDiv;
        U num = factorial(m)*(m*m-g), den = orderDiv*m*(m-1);
        check(num % den == 0);
        U A = num/den;
        out.F += vectors*A;
        out.G += vectors*A*g;
        out.C += vectors*A*A;
        return;
    }
    if (a > left || length == h) return;
    for (int k = 0; k*a <= left && length+k <= h; ++k) {
        partitions(h, m, a+1, left-k*a, length+k, g+k*a*a,
                   orderDiv, labelDiv*factorial(k), out);
        orderDiv *= factorial(a);
    }
}

struct Count {
    U all = 0;
    U kept = 0;
};

static void compute(int h, int m) {
    check(2 <= m && m <= limit && 2 <= h && h <= 420);
    Totals s;
    partitions(h, m, 1, m, 0, 0, 1, 1, s);
    Table choose{};
    for (int j = 0; j <= m; ++j) {
        choose[j][0] = 1;
        for (int a = 1; a <= j; ++a)
            choose[j][a] = choose[j-1][a-1] + choose[j-1][a];
    }
    // In each fixed signed-sum bin the last letter is determined by
    // its predecessors. Check the bound and the interleaving products.
    Z cap;
    mpz_ui_pow_ui(cap.get_mpz_t(), 2*h, m-1);
    check(35*cap <= std::numeric_limits<U>::max());
    const U maxBin = cap.get_ui();
    const int radius = h*m, stride = 2*radius+1;
    std::vector<Count> bins((m+1)*(m+1)*stride);
    // j letters, i positive letters (so k = 2i-j), signed sum d.
    auto bin = [&](int j, int i, int d) -> Count& {
        return bins[((m+1)*j+i)*stride+radius+d];
    };
    bin(0,0,0).all = 1;
    for (int t = 1; t <= h; ++t) {
        // Descending length prevents inserting both +t and -t.
        for (int j = m; j >= 1; --j) {
            for (int a = 1; a <= j; ++a) {
                int old = j-a;
                // Either both initial letters are old and already valid,
                // or just one is new. Two new letters are forbidden.
                U bothOld = j >= 2 ? choose[j-2][a] : 0;
                U oneNew = j >= 2 ? 2*choose[j-2][a-1] : 0;
                check(choose[j][a] <= 35 && bothOld+oneNew <= choose[j][a]);
                for (int i = 0; i <= old; ++i) {
                    int negatives = old-i;
                    for (int d = i-negatives*(t-1); d <= i*(t-1)-negatives; ++d) {
                        const Count prev = bin(old,i,d);
                        if (!prev.all) continue;
                        U all = choose[j][a]*prev.all;
                        U kept = bothOld*prev.kept + oneNew*prev.all;
                        auto update = [&](Count& dst) {
                            check(all <= maxBin && dst.all <= maxBin-all && kept <= all);
                            dst.all += all;
                            dst.kept += kept;
                        };
                        update(bin(j,i+a,d+a*t));
                        update(bin(j,i,d-a*t));
                    }
                }
            }
        }
    }
    Z checkF = 0;
    for (int i = 0; i <= m; ++i) {
        Z kTotal = 0;
        for (int d = -radius; d <= radius; ++d) {
            Z count = bin(m,i,d).kept;
            check(count == bin(m,m-i,-d).kept);
            kTotal += count;
            s.E += count*count;
        }
        checkF += kTotal;
        s.B += kTotal*kTotal;
    }
    check(s.F == checkF && s.C <= s.E && s.E <= s.B && s.B <= s.F*s.F);
    const Z raw = s.F*s.G, twiceInf = s.F*s.F-s.C;
    check(twiceInf % 2 == 0);
    const Z inf = twiceInf/2, zero = s.B-s.C, tangent = s.E-s.C;
    const Z remaining = raw-inf-zero-tangent;
    check(remaining >= 0);
    std::cout << h << ',' << m << ',' << s.F << ',' << s.G << ',' << s.C << ','
              << s.B << ',' << s.E << ',' << raw << ',' << inf << ',' << zero
              << ',' << tangent << ',' << remaining << '\n';
}

int main() {
    std::cout << "h,m,F,G,C,B,E,raw,inf,zero,tangent,remaining\n";
    for (int h = 2; h <= 5; ++h) {
        for (int m = 2; m <= 4; ++m) compute(h,m);
        if (h >= 3) compute(h,7);
    }
    compute(420,7);
    std::cout.flush();
    check(std::cout.good());
}
