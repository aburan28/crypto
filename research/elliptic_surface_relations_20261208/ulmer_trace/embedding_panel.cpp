#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <tuple>
#include <vector>

struct Fiber {
    int p, u, t, r, order, gx, gy;
};

int power_prime(int base, int exponent, int p) {
    int value = 1;
    for (; exponent != 0; exponent >>= 1) {
        if (exponent & 1) value = 1LL*value*base%p;
        base = 1LL*base*base%p;
    }
    return value;
}

int ordinate(int x, int t, int p) {
    return 1LL*x*(x+1)%p*(x+t)%p;
}

int j_invariant(int t, int p) {
    const int numerator = (1LL*t*t-t+1)%p;
    const int denominator = 1LL*t*t%p*(t-1)%p*(t-1)%p;
    return 256LL*power_prime(numerator,3,p)%p*power_prime(denominator,p-2,p)%p;
}

bool prime_order(int r) {
    if (r < 2) return false;
    for (int i = 2; i*i <= r; ++i)
        if (r%i == 0) return false;
    return true;
}

int embedding_order(int p, int r) {
    int power = 1;
    for (int k = 1; k < r; ++k) {
        power = 1LL*power*p%r;
        if (power == 1) return k;
    }
    return 0;
}

int main() {
    std::map<int,std::vector<Fiber>> references;
    Fiber input{};
    while (std::cin >> input.p >> input.u >> input.t >> input.r
                    >> input.order >> input.gx >> input.gy) {
        if (input.r >= 2000 && input.order == 8*input.r)
            references[input.p].push_back(input);
    }
    assert(references.size() == 2);
    std::mt19937_64 rng(20261224);
    int pair = 0;
    for (const auto& [p,low] : references) {
        assert(low.size() == 2);
        std::vector<int> roots(p,-1);
        for (int y = 0; y <= p/2; ++y) roots[y*y%p] = y;
        auto point_count = [&](int t) {
            int order = 1;
            for (int x = 0; x < p; ++x) {
                const int value = ordinate(x,t,p);
                order += value == 0 ? 1 : 2*(roots[value] >= 0);
            }
            return order;
        };
        std::vector<int> offsets((p-1)/2-1);
        std::iota(offsets.begin(),offsets.end(),2);
        std::shuffle(offsets.begin(),offsets.end(),rng);
        std::set<int> used;
        for (const auto& fiber : low) used.insert(j_invariant(fiber.t,p));
        std::vector<Fiber> candidates;
        for (int i = 0; i < 96; ++i) {
            const int u = offsets[i], t = u*u%p;
            const int order = point_count(t), r = order/8;
            if (order%8 == 0 && prime_order(r) && embedding_order(p,r) >= 64)
                candidates.push_back({p,u,t,r,order,0,0});
        }

        const Field f = make_field(p);
        for (const auto& base : low) {
            assert(point_count(base.t) == base.order && prime_order(base.r));

            std::sort(candidates.begin(),candidates.end(),[&](const Fiber& a, const Fiber& b) {
                return std::tuple{std::abs(a.r-base.r),a.t} < std::tuple{std::abs(b.r-base.r),b.t};
            });
            const auto choice = std::find_if(candidates.begin(),candidates.end(),[&](const Fiber& fiber) {
                return !used.count(j_invariant(fiber.t,p));
            });
            assert(choice != candidates.end());
            Fiber matched = *choice;
            used.insert(j_invariant(matched.t,p));
            const Curve curve{f,f.of(1+matched.t),f.of(matched.t)};
            Point generator;
            for (int x = 0; x < p && generator.infinity; ++x) {
                const int y = roots[ordinate(x,matched.t,p)];
                if (y >= 0) generator = curve.mul(Point{f.of(x),f.of(y),false},8);
            }
            assert(!generator.infinity && curve.mul(generator,matched.r).infinity);
            matched.gx = generator.x[0];
            matched.gy = generator.y[0];
            int arm = 0;
            for (const auto& fiber : {base,matched}) {
                const Curve paired{f,f.of(1+fiber.t),f.of(fiber.t)};
                const Point G{f.of(fiber.gx),f.of(fiber.gy),false};
                assert(paired.on(G) && paired.mul(G,fiber.r).infinity);
                const int degree = embedding_order(p,fiber.r);
                assert(arm == 0 ? degree == 4 : degree >= 64);
                std::cout << p << ' ' << fiber.u << ' ' << fiber.t << ' ' << fiber.r
                          << ' ' << fiber.order << ' ' << fiber.gx << ' ' << fiber.gy
                          << ' ' << degree << ' ' << pair << ' ' << arm << '\n';
                ++arm;
            }
            ++pair;
        }
    }
}
