#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>

int residue(std::int64_t value, int order) {
    value %= order;
    return value < 0 ? value+order : value;
}

using BranchPoints = std::array<Point,4>;

int support_size(const Field& f, const std::vector<BranchPoints>& branches,
        const std::vector<int>& exponents, int order) {
    std::map<Point,std::int64_t> coefficients;
    for (int i = 0; i < order; ++i) {
        const int weight = residue(exponents[i],order);
        if (weight == 0) continue;
        coefficients[branches[i][0]] += 2LL*weight;
        coefficients[branches[i][1]] -= 2LL*weight;
        coefficients[branches[i][2]] -= 2LL*f.p*weight;
        coefficients[branches[i][3]] += 2LL*f.p*weight;
    }
    int support = 0;
    for (const auto& [point,coefficient] : coefficients) {
        assert(!point.infinity);
        support += residue(coefficient,order) != 0;
    }
    return support;
}

std::vector<int> shifted_labels(const std::vector<int>& marks, const std::vector<int>& exponents) {
    const int r = marks.size();
    std::vector<std::int64_t> sums(r,0);
    for (int i = 0; i < r; ++i) {
        if (exponents[i] == 0) continue;
        int shifted = i;
        for (int k = 0; k < r; ++k) {
            sums[k] += std::int64_t(exponents[i])*marks[shifted];
            if (++shifted == r) shifted = 0;
        }
    }
    std::vector<int> labels(r);
    for (int i = 0; i < r; ++i) labels[i] = residue(sums[i]-sums[0],r);
    return labels;
}

int multiplicity_at_one(std::vector<int> coefficients, int r) {
    while (!coefficients.empty() && coefficients.back() == 0) coefficients.pop_back();
    if (coefficients.empty()) return r;
    int multiplicity = 0;
    while (residue(std::accumulate(coefficients.begin(),coefficients.end(),0LL),r) == 0) {
        for (std::size_t j = coefficients.size()-1; j > 0; --j)
            coefficients[j-1] = residue(coefficients[j-1]+coefficients[j],r);
        assert(coefficients.front() == 0);
        coefficients.erase(coefficients.begin());
        ++multiplicity;
    }
    return multiplicity;
}

std::vector<int> augmentation_power(int degree, int r) {
    std::vector<int> coefficients{1};
    for (int k = 1; k <= degree; ++k) {
        coefficients.push_back(0);
        for (int j = k; j > 0; --j)
            coefficients[j] = residue(coefficients[j-1]-coefficients[j],r);
        coefficients[0] = residue(-coefficients[0],r);
    }
    coefficients.resize(r);
    return coefficients;
}

std::vector<int> minimal_exponents(int multiplicity, int r) {
    auto exponents = augmentation_power(r-2-multiplicity,r);
    std::reverse(exponents.begin()+1,exponents.end());
    return exponents;
}

bool linear_labels(const std::vector<int>& labels) {
    const int r = labels.size();
    assert(labels.front() == 0);
    for (int i = 0; i < r; ++i)
        if (labels[i] != residue(std::int64_t(i)*labels[1],r)) return false;
    return true;
}

long double max_correlation(const std::vector<int>& labels,
        const std::vector<std::array<long double,2>>& roots) {
    const int r = labels.size();
    long double maximum = 0;
    for (int slope = 0; slope < r; ++slope) {
        long double re = 0, im = 0;
        int expected = 0;
        for (int label : labels) {
            int index = label-expected;
            if (index < 0) index += r;
            re += roots[index][0];
            im += roots[index][1];
            expected += slope;
            if (expected >= r) expected -= r;
        }
        maximum = std::max(maximum,std::hypot(re,im));
    }
    return maximum;
}

void check_multiplicity_controls() {
    const int r = 17;
    assert(multiplicity_at_one(std::vector<int>(r),r) == r);
    for (int v = 0; v < r; ++v) {
        const auto marks = augmentation_power(v,r);
        assert(multiplicity_at_one(marks,r) == v);
        if (v > r-2) continue;
        const auto exponents = minimal_exponents(v,r);
        assert(std::count_if(exponents.begin(),exponents.end(),[](int x) { return x != 0; }) == r-1-v);
        const auto labels = shifted_labels(marks,exponents);
        assert(linear_labels(labels) && labels[1] != 0);
    }
}

int main() {
    check_multiplicity_controls();
    std::mt19937_64 calibration_rng(20261208), label_rng(20261223);
    int p,u,t,r,n,gx,gy;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point G{f.of(gx),f.of(gy),false}, T{f.of(0),f.of(0),false};
        const int d = p*p+1;
        assert(t == u*u%p && n%r == 0 && std::gcd(n/r,r) == 1 && d%r == 0);
        assert(curve.on(G) && curve.mul(G,r).infinity && r > 5);
        std::uniform_int_distribution<U> sample(1,f.q-1);
        F root;
        do {
            root = f.pow(f.idx(sample(label_rng)),(f.q-1)/r);
        } while (root == f.of(1));

        std::map<F,int> logs;
        F power = f.of(1);
        for (int k = 0; k < r; ++k) {
            assert(logs.emplace(power,k).second);
            power = f.mul(power,root);
        }
        assert(power == f.of(1));
        std::vector<std::array<long double,2>> roots;
        const long double turn = 2*std::acos(-1.0L);
        for (int k = 0; k < r; ++k)
            roots.push_back({std::cos(turn*k/r),std::sin(turn*k/r)});

        for (int calibration = 0; calibration < 2; ++calibration) {
            Point A;
            do {
                A = ulmer(f,u,d,f.pow(f.idx(sample(calibration_rng)),p*p-1));
            } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));
            const Point conjugate = curve.fr(A);
            const F inverse = f.inv(A.x);
            const F inverse_conjugate = f.inv(conjugate.x);
            std::vector<int> marks;
            std::vector<BranchPoints> branches;
            std::set<Point> distinct;
            Point translated = A, translated_conjugate = conjugate;
            for (int k = 0; k < r; ++k) {
                const Point pole0 = curve.neg(translated);
                const Point pole1 = curve.neg(translated_conjugate);
                const BranchPoints points{pole0,curve.add(pole0,T),pole1,curve.add(pole1,T)};
                for (const Point& point : points) assert(distinct.insert(point).second);
                branches.push_back(points);
                const F normalized = f.mul(translated.x,inverse);
                assert(f.pow(normalized,d) == f.of(1));
                const F mark = f.pow(normalized,d/r);
                const F conjugate_mark = f.pow(f.mul(translated_conjugate.x,inverse_conjugate),d/r);
                assert(conjugate_mark == f.pow(mark,f.p));
                marks.push_back(logs.at(mark));
                translated = curve.add(translated,G);
                translated_conjugate = curve.add(translated_conjugate,G);
            }
            assert(translated == A && translated_conjugate == conjugate);

            const int multiplicity = multiplicity_at_one(marks,r);
            const int minimum = multiplicity <= r-2 ? r-1-multiplicity : 0;
            auto report = [&](int kind, int m, int support, long long correlation, bool linear, int step) {
                std::cout << p << ' ' << t << ' ' << r << ' ' << calibration << ' ' << kind
                          << ' ' << m << ' ' << support << ' ' << correlation << ' ' << linear
                          << ' ' << step << ' ' << multiplicity << ' ' << minimum << '\n';
            };
            std::vector<int> exponents(r);
            const std::array<int,4> weights{1,-2,3,-4};
            for (int m = 1; m <= int(weights.size()); ++m) {
                exponents[(m-1)*(r/5)] = weights[m-1];
                const int support = support_size(f,branches,exponents,r);
                assert(support == 4*m);
                const auto labels = shifted_labels(marks,exponents);
                const auto max_sum = max_correlation(labels,roots);
                const bool linear = linear_labels(labels);
                assert(max_sum <= support*std::sqrt((long double)p)+1e-6L);
                assert(!linear || 1LL*r*r <= 1LL*support*support*p);
                assert(!linear || labels[1] == 0 || m >= minimum);
                report(0,m,support,std::llround(1000*max_sum),linear,labels[1]);
            }

            std::iota(exponents.begin(),exponents.end(),0);
            const int support = support_size(f,branches,exponents,r);
            const auto labels = shifted_labels(marks,exponents);
            assert(support == 4*(r-1));
            assert(linear_labels(labels));
            assert(labels[1] == residue(-std::accumulate(marks.begin(),marks.end(),0LL),r));
            assert((multiplicity == 0) == (labels[1] != 0));
            report(1,r-1,support,1000LL*r,true,labels[1]);

            if (minimum == 0) continue;
            const auto minimal = minimal_exponents(multiplicity,r);
            const auto minimal_labels = shifted_labels(marks,minimal);
            const int minimum_branches = support_size(f,branches,minimal,r);
            assert(minimum_branches == 4*minimum);
            assert(linear_labels(minimal_labels) && minimal_labels[1] != 0);
            assert(1LL*r*r <= 1LL*minimum_branches*minimum_branches*p);
            report(2,minimum,minimum_branches,1000LL*r,true,minimal_labels[1]);
        }
    }
}
