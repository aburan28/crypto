#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>

struct Choices {
    std::array<int,2> labels{};
    int count = 0;
};

struct Agreement {
    int first_sheet = 0, either_sheet = 0;
};

Agreement max_agreement(const std::vector<Choices>& choices) {
    const int r = choices.size();
    Agreement best;
    std::vector<int> fixed(r), adaptive(r);
    for (int slope = 1; slope < r; ++slope) {
        std::fill(fixed.begin(),fixed.end(),0);
        std::fill(adaptive.begin(),adaptive.end(),0);
        int shift = 0;
        for (const auto& option : choices) {
            if (option.count != 0) {
                const int phase0 = (option.labels[0]-shift+r)%r;
                best.first_sheet = std::max(best.first_sheet,++fixed[phase0]);
                best.either_sheet = std::max(best.either_sheet,++adaptive[phase0]);
                if (option.count == 2 && option.labels[1] != option.labels[0]) {
                    const int phase1 = (option.labels[1]-shift+r)%r;
                    best.either_sheet = std::max(best.either_sheet,++adaptive[phase1]);
                }
            }
            shift += slope;
            if (shift >= r) shift -= r;
        }
    }
    return best;
}

bool within_cover_bound(int matching, int lifts, int conductor, int p, int r) {
    const std::int64_t residual = 1LL*r*matching-lifts;
    return residual <= 0 || residual*residual <= 1LL*(r-1)*(r-1)*conductor*conductor*p;
}

void replay_cover(const Curve& curve, const Point& G, int r, const std::array<F,4>& alpha,
        const std::map<F,int>& logs, int c, int genus) {
    const Field& f = curve.f;
    const int exponent = (f.p*f.p+1)/r;
    const F denominator_constant = f.mul(alpha[0],alpha[0]);
    const F numerator_constant = f.mul(alpha[2],alpha[2]);

    std::set<F> conjugates;
    for (const F& value : alpha) {
        assert(conjugates.insert(value).second);
        const F x = f.add(f.mul(value,value),f.of(c));
        const F cubic = f.mul(x,f.add(f.mul(x,f.add(x,curve.a2)),curve.a4));
        assert(cubic != f.of(0));
    }
    // Each of the four conjugate w-values has two unramified branches
    // of the hyperelliptic w-map, with nonzero Kummer coefficient.
    const int branch_count = 2*conjugates.size();
    assert(branch_count == 8);
    const int conductor = 2*genus-2+branch_count;

    auto marking = [&](int w) {
        return f.mul(f.add(f.of(w),alpha[2]),f.inv(f.add(f.of(w),alpha[0])));
    };
    std::vector<Choices> choices;
    int targets = 0, lifts = 0, distinct_labels = 0, norm_checks = 0;
    Point target;
    for (int k = 0; k < r; ++k) {
        Choices option;
        if (target.infinity) {
            // Both points above infinity have limiting value one.
            option.count = 2;
        } else {
            const int difference = f.m(target.x[0]-c);
            if (difference == 0 || f.pow(f.of(difference),(f.p-1)/2) == f.of(1)) {
                const int square_root_x = difference == 0 ? 0
                    : square_root(f,f.of(difference),f.of(f.ns),f.p)[0];
                const int opposite = f.m(-square_root_x);
                const int first = std::min(square_root_x,opposite);
                const int second = std::max(square_root_x,opposite);
                assert(f.m(1LL*first*first) == difference);
                const F a = marking(first), b = marking(second);
                const F norm = f.mul(f.sub(numerator_constant,f.of(difference)),
                    f.inv(f.sub(denominator_constant,f.of(difference))));
                assert(f.mul(a,b) == norm);
                ++norm_checks;
                option.labels = {logs.at(f.pow(a,exponent)),logs.at(f.pow(b,exponent))};
                assert(logs.at(f.pow(norm,exponent)) == (option.labels[0]+option.labels[1])%r);
                option.count = difference == 0 ? 1 : 2;
            }
        }
        targets += option.count != 0;
        lifts += option.count;
        distinct_labels += option.count == 2 && option.labels[0] != option.labels[1];
        choices.push_back(option);
        target = curve.add(target,G);
    }
    assert(target.infinity);
    if (genus == 1) assert(targets == r && lifts == 2*r);
    const auto best = max_agreement(choices);
    assert(best.first_sheet <= best.either_sheet && best.either_sheet <= targets);
    assert(within_cover_bound(best.either_sheet,lifts,conductor,f.p,r));

    std::cout << ' ' << genus << ' ' << c << ' ' << branch_count << ' ' << targets
              << ' ' << lifts << ' ' << distinct_labels << ' ' << norm_checks
              << ' ' << best.first_sheet << ' ' << best.either_sheet
              << ' ' << !within_cover_bound(r,lifts,conductor,f.p,r) << '\n';
}

int main() {
    std::mt19937_64 calibration_rng(20261208), label_rng(20261223);
    int p,u,t,r,n,gx,gy;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point G{f.of(gx),f.of(gy),false},T{f.of(0),f.of(0),false};
        const int d = p*p+1;
        assert(t == u*u%p && n%r == 0 && std::gcd(n/r,r) == 1 && d%r == 0);
        assert(curve.on(G) && curve.mul(G,r).infinity && G.y != f.of(0));
        std::uniform_int_distribution<U> sample(1,f.q-1);
        F root;
        do {
            root = f.pow(f.idx(sample(label_rng)),(f.q-1)/r);
        } while (root == f.of(1));
        std::map<F,int> logs;
        F power = f.of(1);
        for (int i = 0; i < r; ++i) {
            assert(logs.emplace(power,i).second);
            power = f.mul(power,root);
        }
        assert(power == f.of(1));

        for (int sample_index = 0; sample_index < 2; ++sample_index) {
            Point A;
            std::array<F,4> alpha;
            int draws = 0;
            do {
                ++draws;
                A = ulmer(f,u,d,f.pow(f.idx(sample(calibration_rng)),p*p-1));
                alpha[0] = A.x;
                for (std::size_t j = 1; j < alpha.size(); ++j) alpha[j] = f.pow(alpha[j-1],p);
            } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)) || alpha[2] == alpha[0]);
            for (const int genus : {1,2}) {
                std::cout << p << ' ' << t << ' ' << r << ' ' << sample_index << ' ' << draws;
                replay_cover(curve,G,r,alpha,logs,genus == 1 ? 0 : G.x[0],genus);
            }
        }
    }
}
